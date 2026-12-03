import argparse
import csv
import json
import sys
import time
from pathlib import Path

from data_loader import read_csv, write_csv, read_expression, read_truth, get_simulated_datasets
from metrics import clustering_scores, silhouette_values


METHODS = ['standard', 'Diagonal', 'Time', 'Diagonal & Time', 'euclidean', 'pearson']
K = 6
SEED = 42
N_INIT = 5
MAX_ITER = 100


def calculate_distances(values, times, method, dtw, euclidean, pearson):
    n = len(values)
    distances = []
    for i in range(n):
        distances.append([0.0] * n)
    if method in dtw.MODES:
        config = dtw.Config(**dtw.MODES[method])
    for i in range(n):
        for j in range(i + 1, n):
            if method == 'euclidean':
                value = euclidean.euclidean_distance(values[i], values[j], times)
            elif method == 'pearson':
                value = pearson.pearson_distance(values[i], values[j], times)
            else:
                value = dtw.dtw_distance(values[i], values[j], times, config)
            distances[i][j] = value
            distances[j][i] = value
    return distances


def read_saved_real(source, method, gene_ids, parameters):
    # Reuse existing distances and clusters, then recalculate the scores.
    import numpy as np

    for row in read_csv(source / 'results.csv'):
        if row['method'] == method:
            old = row
            break
    if json.loads(old['parameters_json']) != parameters:
        raise ValueError('Saved real method parameters differ')
    path = source / old['prediction_file']
    rows = read_csv(path)
    if [row['gene_id'] for row in rows] != gene_ids or int(old['k']) != K:
        raise ValueError('Saved real gene order or K differs')
    labels = [int(row['predicted_cluster']) for row in rows]
    medoids = [i for i, row in enumerate(rows) if row['is_medoid'] == '1']
    n = len(gene_ids)
    distances = np.memmap(path.parent / 'distance_matrix.f64', dtype='<f8', mode='r', shape=(n, n))
    return distances, labels, medoids, float(old['distance_seconds_accelerated']), float(old['clustering_seconds_accelerated'])


def run(args):
    sys.path.insert(0, str(args.team_root))
    from algorithm import dtw, euclidean, pearson, k_medoids

    real = args.kind == 'real'
    if real:
        cases = [{'dataset_id': 'GSE3635', 'dataset_group': 'real', 'factor': '',
                  'level_index': '', 'level': '', 'data_seed': '',
                  'input': args.expression, 'truth': args.reference}]
    else:
        cases = get_simulated_datasets(args.data_root, args.groups)
    args.output.mkdir(parents=True, exist_ok=False)
    settings = {'k': K, 'seed': SEED, 'n_init': N_INIT, 'max_iter': MAX_ITER,
                'modes': dtw.MODES, 'team_root': str(args.team_root),
                'kind': args.kind, 'real_results': str(args.real_results) if args.real_results else None}
    with open(args.output / 'settings.json', 'w', encoding='utf-8') as file:
        json.dump(settings, file, indent=2)
    results = []
    for case in cases:
        gene_ids, times, values = read_expression(case['input'])
        n = len(gene_ids)
        for method in METHODS:
            folder = args.output / 'predictions' / case['dataset_id'] / method
            folder.mkdir(parents=True)
            cached = real and args.real_results is not None
            if cached:
                distances, labels, medoids, distance_seconds, clustering_seconds = read_saved_real(
                    args.real_results, method, gene_ids, dtw.MODES.get(method, {}))
            else:
                start = time.perf_counter()
                distances = calculate_distances(values, times, method, dtw, euclidean, pearson)
                distance_seconds = time.perf_counter() - start
                with open(folder / 'distance_matrix.csv', 'w', encoding='utf-8', newline='') as file:
                    writer = csv.writer(file)
                    writer.writerow(['gene_id'] + gene_ids)
                    for gene, row in zip(gene_ids, distances):
                        writer.writerow([gene] + row)
                start = time.perf_counter()
                labels, medoids = k_medoids.k_medoids(distances, K, SEED, N_INIT, MAX_ITER)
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
            rows = []
            for i in range(n):
                rows.append({'gene_id': gene_ids[i], 'predicted_cluster': labels[i],
                             'true_label': aligned_truth[i], 'is_medoid': int(i in medoids),
                             'silhouette': internal[i]})
            write_csv(folder / 'predictions.csv', rows)
            n_input = n if real else n_reference
            row = {'dataset_type': args.kind, 'method': method, 'k': K,
                   'n_input_genes': n_input, 'n_genes': n, 'n_scored_genes': len(matched),
                   'retained_fraction': n / n_input, 'n_timepoints': len(times),
                   'ari': scores['ari'], 'nmi': scores['nmi'], 'silhouette': sum(internal) / n,
                   'distance_seconds': distance_seconds, 'clustering_seconds': clustering_seconds,
                   'silhouette_seconds': silhouette_seconds, 'cached_distance_and_clustering': int(cached),
                   'prediction_file': (folder / 'predictions.csv').relative_to(args.output).as_posix()}
            for name in ['dataset_id', 'dataset_group', 'factor', 'level_index', 'level', 'data_seed']:
                row[name] = case[name]
            results.append(row)
            write_csv(args.output / 'results.csv', results)
            print(case['dataset_id'], method, 'done', flush=True)
            del distances
    print('done:', args.output)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--kind', choices=['simulated', 'real'], required=True)
    parser.add_argument('--team-root', type=Path, required=True)
    parser.add_argument('--data-root', type=Path)
    parser.add_argument('--groups', nargs='+', choices=['baseline', 'sweep'], default=['baseline', 'sweep'])
    parser.add_argument('--expression', type=Path)
    parser.add_argument('--reference', type=Path)
    parser.add_argument('--real-results', type=Path, help='Previously completed real-data results')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('use a new output folder')
    if args.data_root is None:
        args.data_root = args.team_root / 'data/simulated/test dataset'
    if args.expression is None:
        args.expression = args.team_root / 'data/real/GSE3635/centered.csv'
    if args.reference is None:
        args.reference = args.team_root / 'data/real/Biological_validation/Spellman_gene_labels.csv'
    run(args)


if __name__ == '__main__':
    main()
