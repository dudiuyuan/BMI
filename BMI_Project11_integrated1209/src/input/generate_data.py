import hashlib
import math
import random
from pathlib import Path

from src.input.csv_io import write_csv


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
VALIDATION_SEEDS = [63000, 63001, 63002, 63003, 63004]
TEST_SEEDS = [94000, 94001, 94002, 94003, 94004]
PREFIX = {'validation dataset': 'T', 'test dataset': 'B'}
SIMULATED_DATA = Path(__file__).resolve().parents[2] / 'data' / 'simulated_data'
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


def generate(split, seed, config):
    kinds = [kind for kind in CLASSES for _ in range(GENES_PER_CLASS)]
    random_stream(seed, 0, 'class_assignment').shuffle(kinds)

    times = [DURATION * j / (TIMEPOINTS - 1) for j in range(TIMEPOINTS)]
    expression, truth = [], []

    for index, kind in enumerate(kinds, 1):
        gene = f'{PREFIX[split]}{seed:05d}_G{index:04d}'

        # Basic variation between genes
        rng = random_stream(seed, index, 'morphology')
        width = rng.uniform(8/120, 10/120)
        baseline = rng.uniform(-0.1, 0.1)

        # Amplitude, phase shift and temporal stretching
        amplitude = math.exp(config['amplitude_sd'] *
                             random_stream(seed, index, 'amplitude').gauss(0, 1))
        shift = config['max_shift'] * random_stream(seed, index, 'shift').uniform(-1, 1)
        stretch = 1 + config['stretch_strength'] * random_stream(seed, index, 'stretch').uniform(-1, 1)

        anchor = ANCHORS[kind]
        errors = random_stream(seed, index, 'measurement')
        masks = random_stream(seed, index, 'missingness')
        observed = {'gene_id': gene}

        for minute in times:
            u = minute / DURATION
            warped = anchor + (u - anchor) / stretch - shift

            # Generate expression and add measurement noise
            value = baseline + amplitude * template(kind, warped, width)
            value += config['noise_sd'] * errors.gauss(0, 1)

            # Introduce missing values
            if masks.random() < config['missing_rate']:
                observed[f't{minute:g}'] = ''
            else:
                observed[f't{minute:g}'] = format(value, '.12g')

        expression.append(observed)
        truth.append({'gene_id': gene, 'true_cluster': kind})

    return expression, truth


# Save expression and labels for one dataset.
def write_dataset(folder, split, seed, config):
    expression, truth = generate(split, seed, config)
    write_csv(folder / 'expression.csv', expression)
    write_csv(folder / 'ground_truth.csv', truth)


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
                write_dataset(sweep / relative, split, seed, config)
                entries.append({'factor': factor, 'level_index': level_index, 'level': level,
                                'relative_dir': relative.as_posix(), 'seed': seed})
    write_csv(sweep / 'sweep_index.csv', entries)
    print(f'{split}: {len(seeds)} baselines and {len(entries)} sweep cases')


# Generate the fixed datasets used for tuning and benchmarking.
def build(output):
    build_split(output, 'validation dataset', VALIDATION_SEEDS, include_sweep=False)
    build_split(output, 'test dataset', TEST_SEEDS, include_sweep=True)


if __name__ == '__main__':
    build(SIMULATED_DATA)
