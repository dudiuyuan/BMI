"""Compare seven clustering methods across perturbation levels at K = 6."""

from functools import partial
from pathlib import Path
from statistics import mean
from time import perf_counter

from src.benchmark.methods import euclidean_k_medoids, kshape_cluster, pearson_k_medoids
from src.benchmark.metrics import clustering_scores, silhouette_score
from src.input.csv_io import read_csv, write_csv
from src.input.preprocessing import preprocess_expression
from src.main_method.dtw import MODES, Config, distance_matrix, dtw_distance
from src.main_method.k_medoids import k_medoids

ROOT = Path(__file__).resolve().parents[2]
TEST_DATA = ROOT / 'data/simulated_data/test dataset'
K = 6
COMPARISON_METHODS = {
    'euclidean': euclidean_k_medoids,
    'pearson': pearson_k_medoids,
    'kshape': kshape_cluster,
}
# Map the CSV method names to the modes in dtw.py.
DTW_MODE_BY_METHOD = {
    'dtw_standard': 'standard',
    'dtw_step': 'Diagonal',
    'dtw_time': 'Time',
    'dtw_step_time': 'Diagonal & Time',
}
METRICS = ('ari', 'nmi', 'silhouette', 'runtime_seconds', 'retained_genes')


def collect_conditions(data_root, groups, factor):
    conditions = {}
    if 'baseline' in groups:
        baseline = data_root / 'baseline'
        conditions[Path('baseline')] = [
            (int(folder.name[4:]), folder) for folder in sorted(baseline.glob('seed*'))
            if folder.is_dir()
        ]
    if 'sweep' in groups:
        sweep = data_root / 'sweep'
        for row in read_csv(sweep / 'sweep_index.csv'):
            if factor is not None and row['factor'] != factor:
                continue
            relative = Path(row['relative_dir'].replace('\\', '/'))
            conditions.setdefault(relative.parent, []).append((int(row['seed']), sweep / relative))
    if not conditions:
        raise ValueError('No benchmark conditions matched the selection')
    return conditions


def fit_method(method, values, times, seed):
    if method in COMPARISON_METHODS:
        distances, fits = COMPARISON_METHODS[method](values, times, [K], seed=seed)
        labels, _, seconds = fits[K]
    else:
        config = Config(**MODES[DTW_MODE_BY_METHOD[method]])
        distance = partial(dtw_distance, config=config)
        start = perf_counter()
        distances = distance_matrix(values, times, distance)
        labels, _ = k_medoids(distances, K, seed=seed)
        seconds = perf_counter() - start
    return distances, labels, seconds


def score_condition(cases, condition, seed):
    if len(cases) != 5 or len({data_seed for data_seed, _ in cases}) != 5:
        raise ValueError(f'{condition}: expected five distinct data seeds')

    methods = [*COMPARISON_METHODS, *DTW_MODE_BY_METHOD]
    results = {method: [] for method in methods}
    for data_seed, folder in cases:
        _, times, rows, _ = preprocess_expression(folder / 'expression.csv')
        gene_ids = [row[0] for row in rows]
        values = [row[1:] for row in rows]
        if K >= len(gene_ids):
            raise ValueError(f'{folder}: benchmark k must be smaller than the number of retained genes')
        true_clusters = {row['gene_id']: row['true_cluster']
                         for row in read_csv(folder / 'ground_truth.csv')}
        truth = [true_clusters[gene] for gene in gene_ids]

        for method in methods:
            distances, labels, seconds = fit_method(method, values, times, seed)
            if labels is None or len(set(labels)) != K:
                raise ValueError(f'{condition}, seed {data_seed}: {method} did not find {K} clusters')
            record = clustering_scores(truth, labels)
            record['silhouette'] = silhouette_score(distances, labels)
            record['runtime_seconds'] = seconds
            record['retained_genes'] = len(gene_ids)
            results[method].append(record)

    table = []
    for method, records in results.items():
        row = {'method': method}
        for metric in METRICS:
            row[f'{metric}_mean'] = mean(record[metric] for record in records)
        table.append(row)
    return table


def run(data_root, output, groups, seed=42, factor=None):
    conditions = collect_conditions(Path(data_root), groups, factor)
    for condition, cases in conditions.items():
        table = score_condition(cases, condition, seed)
        folder = condition if condition == Path('baseline') else Path('sweep') / condition
        write_csv(Path(output) / folder / 'metrics.csv', table)
        print(f'{condition}: 7 methods, k = {K}', flush=True)


if __name__ == '__main__':
    run(TEST_DATA, ROOT / 'results/benchmark/benchmark_perturbation', ('baseline', 'sweep'))
