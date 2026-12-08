import argparse
import csv
import json
import sys
import time
from datetime import datetime
from pathlib import Path
from statistics import mean, stdev

ROOT = Path(__file__).resolve().parents[1]
if not __package__:
    sys.path.insert(0, str(ROOT))

from benchmarks.data_loader import read_csv, write_csv, read_truth, get_simulated_datasets
from benchmarks.metrics import clustering_scores, silhouette_values
from data.preprocessing import preprocess_expression


METHODS = ['standard', 'Diagonal', 'Time', 'Diagonal & Time', 'euclidean', 'pearson']
METRICS = ['ari', 'nmi', 'silhouette']
K = 6
SEED = 42
N_INIT = 5
MAX_ITER = 100


def summarize(rows):
    groups = {}
    for row in rows:
        key = (row['dataset_type'], row['dataset_group'], row['factor'],
               row['level_index'], row['method'], row['k'])
        if key not in groups:
            groups[key] = []
        groups[key].append(row)
    summary = []
    for key, group in groups.items():
        kind, name, factor, level_index, method, k = key
        record = {'dataset_type': kind, 'dataset_group': name, 'factor': factor,
                  'level_index': level_index, 'level': group[0]['level'],
                  'method': method, 'k': k, 'n_runs': len(group)}
        for metric in METRICS:
            values = []
            for row in group:
                values.append(float(row[metric]))
            record[metric + '_mean'] = mean(values)
            record[metric + '_sd'] = stdev(values) if len(values) > 1 else 0.0
        summary.append(record)
    return summary


def write_summaries(summary, output):
    for group in ('baseline', 'sweep', 'real'):
        selected = [row for row in summary if row['dataset_group'] == group]
        if selected:
            write_csv(output / (group + '_summary.csv'), selected)


def calculate_distances(values, times, method):
    from algorithm import dtw, euclidean, pearson

    if method == 'euclidean':
        distance = euclidean.euclidean_distance
    elif method == 'pearson':
        distance = pearson.pearson_distance
    else:
        config = dtw.Config(**dtw.MODES[method])

        def distance(x, y, times):
            return dtw.dtw_distance(x, y, times, config)

    n = len(values)
    distances = [[0.0] * n for _ in values]
    for i in range(n):
        for j in range(i + 1, n):
            value = distance(values[i], values[j], times)
            distances[i][j] = value
            distances[j][i] = value
    return distances


def read_saved_real(source, method, gene_ids, parameters, k):
    # Reuse existing distances and clusters, then recalculate the scores.
    import numpy as np

    for row in read_csv(source / 'results.csv'):
        if row['method'] == method:
            old = row
            break
    if json.loads(old['parameters_json']) != parameters:
        raise ValueError('Saved real method parameters differ')
    path = source / old['prediction_file']
    rows = [row for row in read_csv(path)
            if row['dataset_id'] == old['dataset_id'] and row['method'] == method]
    if [row['gene_id'] for row in rows] != gene_ids or int(old['k']) != k:
        raise ValueError('Saved real gene order or K differs')
    labels = [int(row['predicted_cluster']) for row in rows]
    medoids = [i for i, row in enumerate(rows) if row['is_medoid'] == '1']
    n = len(gene_ids)
    distances = np.memmap(path.parent / 'distance_matrix.f64', dtype='<f8', mode='r', shape=(n, n))
    return distances, labels, medoids, float(old['distance_seconds_accelerated']), float(old['clustering_seconds_accelerated'])


def prediction_group(case):
    # One predictions file per dataset group: baseline, one per sweep factor, or real.
    if case['dataset_group'] == 'sweep':
        return 'sweep_' + case['factor']
    return case['dataset_group']


def run(args):
    sys.path.insert(0, str(args.team_root))
    from algorithm import dtw, k_medoids

    real = args.kind == 'real'
    args.output.mkdir(parents=True, exist_ok=False)
    if real:
        expression = args.expression or args.team_root / 'data/real/GSE3635/expression.csv'
        reference = args.reference or args.team_root / 'data/real/Biological_validation/Spellman_gene_labels.csv'
        cases = [{'dataset_id': 'GSE3635', 'dataset_group': 'real', 'factor': '',
                  'level_index': '', 'level': '', 'data_seed': '',
                  'input': expression, 'truth': reference}]
    else:
        data_root = args.data_root or args.team_root / 'data/simulated/test dataset'
        if args.generate:
            from data.simulated.generate_data import build

            generated = args.output / 'generated_data'
            build(generated)
            data_root = generated / 'benchmark'
        cases = get_simulated_datasets(data_root, args.groups)
    if not cases:
        raise ValueError('No datasets found for the selected groups')

    settings = {'k': args.k, 'seed': args.seed, 'n_init': N_INIT, 'max_iter': MAX_ITER,
                'modes': dtw.MODES, 'team_root': str(args.team_root),
                'kind': args.kind, 'real_results': str(args.real_results) if args.real_results else None}
    with open(args.output / 'settings.json', 'w', encoding='utf-8') as file:
        json.dump(settings, file, indent=2)
    results = []
    predictions = {}
    for case in cases:
        _, times, centered, report = preprocess_expression(case['input'])
        gene_ids = [row[0] for row in centered]
        values = [row[1:] for row in centered]
        group = prediction_group(case)
        if group not in predictions:
            predictions[group] = []
        n = len(gene_ids)
        if not 2 <= args.k < n:
            raise ValueError(f'Benchmark K must be between 2 and {n - 1} for {case["dataset_id"]}')
        for method in METHODS:
            cached = real and args.real_results is not None
            if cached:
                distances, labels, medoids, distance_seconds, clustering_seconds = read_saved_real(
                    args.real_results, method, gene_ids, dtw.MODES.get(method, {}), args.k)
            else:
                start = time.perf_counter()
                distances = calculate_distances(values, times, method)
                distance_seconds = time.perf_counter() - start
                if args.save_distances:
                    folder = args.output / 'distances' / case['dataset_id']
                    folder.mkdir(parents=True, exist_ok=True)
                    with open(folder / (method.replace(' & ', '-') + '.csv'), 'w', encoding='utf-8', newline='') as file:
                        writer = csv.writer(file)
                        writer.writerow(['gene_id'] + gene_ids)
                        for gene, row in zip(gene_ids, distances):
                            writer.writerow([gene] + row)
                start = time.perf_counter()
                labels, medoids = k_medoids.k_medoids(distances, args.k, args.seed, N_INIT, MAX_ITER)
                clustering_seconds = time.perf_counter() - start
            start = time.perf_counter()
            internal = silhouette_values(distances, labels)
            silhouette_seconds = time.perf_counter() - start
            # Reference labels are used only after clustering.
            matched, truth, n_reference = read_truth(case['truth'], gene_ids, real)
            prediction = []
            aligned_truth = [''] * n
            for index, label in zip(matched, truth):
                prediction.append(labels[index])
                aligned_truth[index] = label
            scores = clustering_scores(truth, prediction)
            for i in range(n):
                prediction_row = {}
                for name in ['dataset_id', 'dataset_group', 'factor', 'level_index', 'level', 'data_seed']:
                    prediction_row[name] = case[name]
                prediction_row.update({'method': method, 'gene_id': gene_ids[i], 'predicted_cluster': labels[i],
                                       'true_label': aligned_truth[i], 'is_medoid': int(i in medoids),
                                       'silhouette': internal[i]})
                predictions[group].append(prediction_row)
            n_input = report['rows_input'] if real else n_reference
            row = {'dataset_type': args.kind, 'method': method, 'k': args.k,
                   'n_input_genes': n_input, 'n_genes': n, 'n_scored_genes': len(matched),
                   'retained_fraction': n / n_input, 'n_timepoints': len(times),
                   'ari': scores['ari'], 'nmi': scores['nmi'], 'silhouette': sum(internal) / n,
                   'distance_seconds': distance_seconds, 'clustering_seconds': clustering_seconds,
                   'silhouette_seconds': silhouette_seconds, 'cached_distance_and_clustering': int(cached),
                   'prediction_file': f'predictions/{group}.csv'}
            for name in ['dataset_id', 'dataset_group', 'factor', 'level_index', 'level', 'data_seed']:
                row[name] = case[name]
            results.append(row)
            write_csv(args.output / 'results.csv', results)
            print(case['dataset_id'], method, 'done', flush=True)
            del distances
        write_csv(args.output / 'predictions' / f'{group}.csv', predictions[group])
    write_summaries(summarize(results), args.output)
    print('done:', args.output)


def add_arguments(parser):
    parser.add_argument('--kind', choices=['simulated', 'real'], default='simulated')
    parser.add_argument('--team-root', type=Path, default=ROOT)
    parser.add_argument('--data-root', '--data-dir', dest='data_root', type=Path)
    parser.add_argument('--groups', nargs='+', choices=['baseline', 'sweep'], default=['baseline', 'sweep'])
    parser.add_argument('--expression', type=Path)
    parser.add_argument('--reference', type=Path)
    parser.add_argument('--real-results', type=Path, help='Previously completed real-data results')
    parser.add_argument('--generate', action='store_true', help='Generate new simulated data before scoring')
    parser.add_argument('--save-distances', action='store_true',
                        help='Also save every distance matrix (large) under distances/')
    parser.add_argument('--k', type=int, default=K)
    parser.add_argument('--seed', '--clustering-seed', dest='seed', type=int, default=SEED)
    output = ROOT / 'benchmarks/results' / datetime.now().strftime('run_%Y%m%d_%H%M%S_%f')
    parser.add_argument('--output', type=Path, default=output)


def main():
    parser = argparse.ArgumentParser(description='Score clustering against reference labels')
    add_arguments(parser)
    args = parser.parse_args()
    try:
        run(args)
    except (ValueError, OSError, ImportError) as error:
        parser.exit(1, f'Error: {error}\n')


if __name__ == '__main__':
    main()
