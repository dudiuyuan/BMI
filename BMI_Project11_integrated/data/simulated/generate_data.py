import argparse
import csv
import hashlib
import math
import random
from pathlib import Path

from data.preprocessing import preprocess_file


CLASSES = ['early_peak', 'late_peak', 'oscillatory', 'transient_induction',
           'transient_repression', 'flat_noise']
ANCHORS = {'early_peak': 25/120, 'late_peak': 95/120, 'oscillatory': 0.5,
           'transient_induction': 0.5, 'transient_repression': 0.5, 'flat_noise': 0.5}
BASE = {'noise_sd': 0.10, 'max_shift': 0.04, 'amplitude_sd': 0.25,
        'missing_rate': 0.05, 'stretch_strength': 0.15}
LEVELS = {'noise_sd': [0.0, 0.15, 0.30, 0.45],
          'max_shift': [0.0, 0.04, 0.08, 0.12],
          'amplitude_sd': [0.0, 0.25, 0.50, 0.80],
          'missing_rate': [0.0, 0.10, 0.25, 0.40],
          'stretch_strength': [0.0, 0.15, 0.30, 0.45]}
TUNING_SEEDS = [63000, 63001, 63002, 63003, 63004]
BENCHMARK_SEEDS = [94000, 94001, 94002, 94003, 94004]
PREFIX = {'tuning': 'T', 'benchmark': 'B'}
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
    return 0.0  # Flat profile


def write_csv(path, rows):
    with open(path, 'w', encoding='utf-8', newline='') as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def file_hash(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def generate(split, seed, config):
    kinds = []
    for kind in CLASSES:
        kinds.extend([kind] * GENES_PER_CLASS)
    random_stream(seed, 0, 'class_assignment').shuffle(kinds)
    times = []
    for j in range(TIMEPOINTS):
        times.append(DURATION * j / (TIMEPOINTS - 1))
    expression, truth = [], []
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
        expression.append(observed)
        truth.append({'gene_id': gene, 'true_cluster': kind})
    return expression, truth


# Save raw expression and labels, then preprocess the expression matrix.
def write_dataset(folder, split, seed, config):
    raw = folder / 'generated_raw'
    processed = folder / 'generated_preprocessed'
    raw.mkdir(parents=True)

    expression, truth = generate(split, seed, config)
    expression_file = raw / 'expression.csv'
    write_csv(expression_file, expression)
    write_csv(raw / 'ground_truth.csv', truth)

    report = preprocess_file(expression_file, processed, max_missing=0.4)
    return {'seed': seed, 'genes_input': len(expression), 'genes_kept': report['rows_kept'],
            'missing_cells': report['missing_cells_input'], 'imputed_cells': report['imputed_cells'],
            'expression_sha256': file_hash(expression_file),
            'centered_sha256': file_hash(processed / 'centered.csv')}


# Generate one baseline per seed and add sweeps when requested.
def build_split(output, split, seeds, include_sweep):
    root = output / split
    for seed in seeds:
        folder = root / 'baseline' / f'seed{seed}'
        write_dataset(folder, split, seed, BASE)

    if not include_sweep:
        print(f'{split}: {len(seeds)} baselines')
        return

    sweep = root / 'sweep'
    entries = []
    for factor, levels in LEVELS.items():
        for level_index, level in enumerate(levels):
            config = BASE.copy()
            config[factor] = level
            for seed in seeds:
                relative = Path(factor) / f'level{level_index}_{level:g}' / f'seed{seed}'
                info = write_dataset(sweep / relative, split, seed, config)
                record = {'factor': factor, 'level_index': level_index, 'level': level,
                          'relative_dir': relative.as_posix()}
                record.update(info)
                entries.append(record)
    write_csv(sweep / 'sweep_index.csv', entries)
    print(f'{split}: {len(seeds)} baselines and {len(entries)} sweep cases')


def build(output):
    output.mkdir(parents=True)
    build_split(output, 'tuning', TUNING_SEEDS, include_sweep=False)
    build_split(output, 'benchmark', BENCHMARK_SEEDS, include_sweep=True)


def main():
    parser = argparse.ArgumentParser(description='Generate the v4 simulation design')
    parser.add_argument('--output', type=Path, required=True, help='new output folder')
    args = parser.parse_args()
    build(args.output)
    print('done:', args.output)


if __name__ == '__main__':
    main()
