import argparse
import csv
import hashlib
import json
import math
import random
from pathlib import Path

from preprocessing import preprocess_file


CLASSES = ['early_peak', 'late_peak', 'oscillatory', 'transient_induction',
           'transient_repression', 'flat_noise']
ANCHORS = {'early_peak': 25/120, 'late_peak': 95/120, 'oscillatory': 0.5,
           'transient_induction': 0.5, 'transient_repression': 0.5, 'flat_noise': 0.5}
BASE = {'noise_sd': 0.10, 'max_shift': 0.04, 'amplitude_sd': 0.25,
        'missing_rate': 0.0, 'stretch_strength': 0.15}
LEVELS = {'noise_sd': [0.0, 0.15, 0.30, 0.45],
          'max_shift': [0.0, 0.04, 0.08, 0.12],
          'amplitude_sd': [0.0, 0.25, 0.50, 0.80],
          'missing_rate': [0.0, 0.10, 0.25, 0.40],
          'stretch_strength': [0.0, 0.15, 0.30, 0.45]}
TUNING_SEED = 63000
BENCHMARK_SEEDS = [94000, 94001, 94002, 94003, 94004]
PREFIX = {'tuning': 'T', 'benchmark': 'B'}
MODEL = 'v4-stronger-perturbations'
GENES_PER_CLASS = 25
TIMEPOINTS = 13
DURATION = 120


def random_stream(seed, gene_index, name):
    # Keep the same random draws when only one perturbation level changes.
    text = f'simulation-v4|{seed}|{gene_index}|{name}'
    number = int.from_bytes(hashlib.sha256(text.encode('ascii')).digest()[:16], 'big')
    return random.Random(number)


def template(kind, time, width):
    if kind in ['early_peak', 'late_peak']:
        return math.exp(-0.5 * ((time - ANCHORS[kind]) / width) ** 2)
    if kind == 'oscillatory':
        return math.sin(4 * math.pi * time)
    if kind in ['transient_induction', 'transient_repression']:
        rise = 1 / (1 + math.exp(-(time - 30/120) / (3/120)))
        fall = 1 / (1 + math.exp(-(90/120 - time) / (3/120)))
        pulse = rise * fall
        if kind == 'transient_repression':
            pulse = -pulse
        return pulse
    if kind == 'flat_noise':
        return 0.0
    raise ValueError('Unknown curve type: ' + kind)


def write_csv(path, rows):
    with open(path, 'w', encoding='utf-8', newline='') as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def write_json(path, value):
    with open(path, 'w', encoding='utf-8') as file:
        json.dump(value, file, indent=2)
        file.write('\n')


def file_hash(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def generate(split, seed, config):
    if split not in PREFIX or GENES_PER_CLASS < 1 or TIMEPOINTS < 3:
        raise ValueError('Invalid split, class size or number of time points')
    for value in config.values():
        if not math.isfinite(value) or value < 0:
            raise ValueError('Perturbation strengths must be finite and nonnegative')
    if config['missing_rate'] >= 1 or config['stretch_strength'] >= 1:
        raise ValueError('Missing rate and stretch strength must be below 1')
    if config['max_shift'] > 0.12:
        raise ValueError('The v4 design limits maximum shift to 0.12')
    kinds = []
    for kind in CLASSES:
        kinds.extend([kind] * GENES_PER_CLASS)
    random_stream(seed, 0, 'class_assignment').shuffle(kinds)
    times = []
    for j in range(TIMEPOINTS):
        times.append(DURATION * j / (TIMEPOINTS - 1))
    expression, truth, clean_curves = [], [], []
    for index, kind in enumerate(kinds, 1):
        gene = f'{PREFIX[split]}{seed:05d}_G{index:04d}'
        shape_rng = random_stream(seed, index, 'morphology')
        width = shape_rng.uniform(8/120, 10/120)
        baseline = shape_rng.uniform(-0.1, 0.1)
        amplitude_z = random_stream(seed, index, 'amplitude').gauss(0, 1)
        shift_z = random_stream(seed, index, 'shift').uniform(-1, 1)
        stretch_z = random_stream(seed, index, 'stretch').uniform(-1, 1)
        amplitude = math.exp(config['amplitude_sd'] * amplitude_z)
        shift = config['max_shift'] * shift_z
        stretch = 1 + config['stretch_strength'] * stretch_z
        anchor = ANCHORS[kind]
        errors = random_stream(seed, index, 'measurement')
        masks = random_stream(seed, index, 'missingness')
        observed = {'gene_id': gene}
        clean = {'gene_id': gene}
        for minute in times:
            column = f't{minute:g}'
            u = minute / DURATION
            warped = anchor + (u - anchor) / stretch - shift
            latent = baseline + amplitude * template(kind, warped, width)
            value = latent + config['noise_sd'] * errors.gauss(0, 1)
            if masks.random() < config['missing_rate']:
                observed[column] = ''
            else:
                observed[column] = format(value, '.12g')
            clean[column] = format(latent, '.12g')
        expression.append(observed)
        clean_curves.append(clean)
        truth.append({'gene_id': gene, 'true_cluster': kind})
        peak_min = DURATION * (anchor + stretch * shift)
        if kind == 'early_peak' and not 5 <= peak_min <= 45:
            raise ValueError('Early peak is outside its time window')
        if kind == 'late_peak' and not 75 <= peak_min <= 115:
            raise ValueError('Late peak is outside its time window')
    return expression, truth, clean_curves


def write_dataset(folder, split, seed, config):
    folder.mkdir(parents=True, exist_ok=False)
    expression, truth, clean = generate(split, seed, config)
    write_csv(folder / 'expression.csv', expression)
    write_csv(folder / 'ground_truth.csv', truth)
    # Clean curves and labels are not input features or imputation sources.
    write_csv(folder / 'latent_clean.csv', clean)
    settings = config.copy()
    settings.update({'seed': seed, 'genes_per_class': GENES_PER_CLASS,
                     'timepoints': TIMEPOINTS, 'duration': DURATION})
    write_json(folder / 'metadata.json', {'model_version': MODEL, 'split': split,
               'config': settings, 'rows': len(expression), 'classes': CLASSES,
               'pulse_transition_midpoints_min': [30, 90], 'pulse_transition_scale_min': 3,
               'warp': 'tau = anchor + (u-anchor)/stretch_factor - shift_fraction',
               'expression_units': 'arbitrary', 'random_stream_family': 'simulation-v4'})
    report = preprocess_file(folder / 'expression.csv', folder / 'processed', max_missing=0.4)
    return {'seed': seed, 'genes_input': len(expression), 'genes_kept': report['rows_kept'],
            'missing_cells': report['missing_cells_input'], 'imputed_cells': report['imputed_cells'],
            'expression_sha256': file_hash(folder / 'expression.csv'),
            'centered_sha256': file_hash(folder / 'processed' / 'centered.csv')}


def build(output):
    output.mkdir(parents=True, exist_ok=False)
    # Only one baseline is used for parameter tuning.
    write_dataset(output / 'tuning' / 'baseline', 'tuning', TUNING_SEED, BASE)
    print('tuning: baseline only, seed', TUNING_SEED, flush=True)

    root = output / 'benchmark'
    write_dataset(root / 'baseline', 'benchmark', BENCHMARK_SEEDS[0], BASE)
    sweep = root / 'sweep'
    entries = []
    for factor, levels in LEVELS.items():
        for level_index, level in enumerate(levels):
            config = BASE.copy()
            config[factor] = level
            for seed in BENCHMARK_SEEDS:
                relative = Path(factor) / f'level{level_index}_{level:g}' / f'seed{seed}'
                info = write_dataset(sweep / relative, 'benchmark', seed, config)
                record = {'factor': factor, 'level_index': level_index, 'level': level,
                          'relative_dir': relative.as_posix()}
                record.update(info)
                entries.append(record)
    write_csv(sweep / 'sweep_index.csv', entries)
    write_json(sweep / 'sweep_design.json', {
        'split': 'benchmark', 'model_version': MODEL, 'factors': LEVELS, 'fixed_others': BASE,
        'seeds': BENCHMARK_SEEDS, 'datasets': len(entries), 'genes_per_class': GENES_PER_CLASS,
        'timepoints': TIMEPOINTS, 'duration_min': DURATION, 'max_missing': 0.4,
        'pulse_transition_midpoints_min': [30, 90], 'pulse_transition_scale_min': 3,
        'phase_peak_windows_min': {'early_peak': [5, 45], 'late_peak': [75, 115]},
        'paired_rule': 'Same latent draws and masks within one seed across factor levels.',
        'baseline_note': 'Baseline repeats first-seed base conditions; not an extra replicate.'})
    print(f'benchmark: {len(entries)} sweep datasets plus baseline', flush=True)


def main():
    parser = argparse.ArgumentParser(description='Generate the v4 simulation design')
    parser.add_argument('--output', type=Path, required=True, help='new output folder')
    args = parser.parse_args()
    if args.output.exists():
        parser.error('output exists; choose a new folder')
    build(args.output)
    print('done:', args.output)


if __name__ == '__main__':
    main()
