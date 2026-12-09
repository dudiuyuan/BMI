"""Compare seven clustering methods across perturbation levels at K = 6."""

from pathlib import Path
from statistics import mean
from time import perf_counter

from src.benchmark.methods import euclidean_k_medoids, kshape_cluster, pearson_k_medoids
from src.benchmark.metrics import clustering_scores, silhouette_score
from src.input.csv_io import read_csv, write_csv
from src.input.preprocessing import preprocess_expression
from src.main_method.dtw import MODES, Config, TUNED_CONFIG, dtw_matrix
from src.main_method.k_medoids import k_medoids

ROOT = Path(__file__).resolve().parents[2]
TEST_DATA = ROOT / 'data/simulated_data/test dataset'
K = 6
COMPARISON_METHODS = {
    'euclidean': euclidean_k_medoids,
    'pearson': pearson_k_medoids,
    'kshape': kshape_cluster,
}
# Compare the main method with standard DTW and the two single-penalty ablations.
DTW_MODE_BY_METHOD = {
    'dtw_standard': 'standard',
    'dtw_step': 'Diagonal',
    'dtw_time': 'Time',
    'dtw_step_time': 'Diagonal & Time',
}
METRICS = ('ari', 'nmi', 'silhouette', 'runtime_seconds')


# Group seed folders by baseline or by sweep factor and level.
def collect_conditions(data_root, groups, factor):
    conditions = {}

    if 'baseline' in groups:
        baseline = data_root / 'baseline'
        cases = []
        for folder in sorted(baseline.glob('seed*')):
            if folder.is_dir():
                data_seed = int(folder.name[4:])
                cases.append((data_seed, folder))
        conditions[Path('baseline')] = cases

    if 'sweep' in groups:
        sweep = data_root / 'sweep'
        for row in read_csv(sweep / 'sweep_index.csv'):
            if factor is not None and row['factor'] != factor:
                continue

            seed_folder = Path(row['relative_dir'].replace('\\', '/'))
            condition = seed_folder.parent
            if condition not in conditions:
                conditions[condition] = []

            data_seed = int(row['seed'])
            conditions[condition].append((data_seed, sweep / seed_folder))

    return conditions


# Run a comparison method or use a DTW distance with K-medoids.
def fit_method(method, values, times, seed):
    if method in COMPARISON_METHODS:
        cluster = COMPARISON_METHODS[method]
        distances, fits = cluster(values, times, [K], seed=seed)
        labels, _, seconds = fits[K]
        return distances, labels, seconds

    mode = DTW_MODE_BY_METHOD[method]
    config = Config(**MODES[mode])
    start = perf_counter()
    distances = dtw_matrix(values, times, config)
    labels, _ = k_medoids(distances, K, seed=seed)
    seconds = perf_counter() - start
    return distances, labels, seconds


# Score each method on the same datasets, then average across the five seeds.
def score_condition(cases, condition, seed):
    data_seeds = [data_seed for data_seed, _ in cases]
    if len(data_seeds) != 5 or len(set(data_seeds)) != 5:
        raise ValueError(f'{condition}: expected five distinct data seeds')

    methods = list(COMPARISON_METHODS) + list(DTW_MODE_BY_METHOD)
    scores_by_method = {}
    for method in methods:
        scores_by_method[method] = []

    for _, folder in cases:
        # Preprocess once per dataset and match labels by gene ID.
        _, times, rows, _ = preprocess_expression(folder / 'expression.csv')
        gene_ids = [row[0] for row in rows]
        values = [row[1:] for row in rows]

        true_clusters = {}
        for row in read_csv(folder / 'ground_truth.csv'):
            true_clusters[row['gene_id']] = row['true_cluster']
        truth = [true_clusters[gene] for gene in gene_ids]

        for method in methods:
            distances, labels, seconds = fit_method(method, values, times, seed)
            record = clustering_scores(truth, labels)
            record['runtime_seconds'] = seconds

            # Silhouette is defined for 2 to n - 1 clusters.
            n_clusters = len(set(labels))
            record['silhouette'] = None
            if 2 <= n_clusters < len(labels):
                record['silhouette'] = silhouette_score(distances, labels)

            scores_by_method[method].append(record)

    # Write one row per method. Leave undefined silhouette scores out of the mean.
    table = []
    for method, records in scores_by_method.items():
        row = {'method': method}
        for metric in METRICS:
            scores = []
            for record in records:
                if record[metric] is not None:
                    scores.append(record[metric])
            average = None
            if scores:
                average = mean(scores)
            row[f'{metric}_mean'] = average
        table.append(row)
    return table


# Save one metrics table for the baseline and each selected sweep level.
def run(data_root, output, groups, seed=42, factor=None):
    conditions = collect_conditions(Path(data_root), groups, factor)
    output = Path(output)

    # Compile the DTW code before timing the clustering methods.
    dtw_matrix([[0.0, 0.0], [1.0, 1.0]], [0.0, 1.0], TUNED_CONFIG)

    for condition, cases in conditions.items():
        table = score_condition(cases, condition, seed)
        folder = output / condition
        if condition != Path('baseline'):
            folder = output / 'sweep' / condition
        write_csv(folder / 'metrics.csv', table)
        print(f'{condition}: 7 methods, k = {K}', flush=True)


if __name__ == '__main__':
    output = ROOT / 'results/benchmark/benchmark_perturbation'
    run(TEST_DATA, output, ('baseline', 'sweep'))
