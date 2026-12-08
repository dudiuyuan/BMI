"""Simulated benchmark for k-Shape, scored the same way as our methods.

Uses the team's own data loader, preprocessing and metrics from
Integrated1208, so k-Shape sees exactly the same genes (filtered,
imputed and centred), the same datasets and the same K. k-Shape then
z-scores each gene itself (see kshape_method.py).

Run from the kshape folder (Integrated1208/kshape):
    python3 benchmark_kshape.py
    python3 benchmark_kshape.py --groups baseline        # quick test
The output results.csv has the same columns as
benchmarks/results/results.csv (method = kshape).
"""
import argparse
import json
import sys
import time
from datetime import datetime
from pathlib import Path

HERE = Path(__file__).resolve().parent
TEAM_ROOT = HERE.parent   # kshape/ sits inside Integrated1208
sys.path.insert(0, str(TEAM_ROOT))
sys.path.insert(0, str(HERE))

from benchmarks.data_loader import write_csv, read_truth, get_simulated_datasets
from benchmarks.metrics import clustering_scores, silhouette_values
from benchmarks.benchmark import summarize, write_summaries, prediction_folder
from data.preprocessing import preprocess_expression
from kshape_method import run_kshape, sbd_distance_matrix

METHOD = 'kshape'
K = 6
SEED = 42
N_INIT = 5
MAX_ITER = 100


def run(args):
    cases = get_simulated_datasets(args.data_root, args.groups)
    if not cases:
        raise ValueError('No datasets found for the selected groups')
    args.output.mkdir(parents=True, exist_ok=False)
    settings = {'method': METHOD, 'k': args.k, 'seed': args.seed, 'n_init': N_INIT,
                'max_iter': MAX_ITER, 'centroid_init': 'zero',
                'input': 'team preprocessing (filter, impute, centre), then z-score per gene',
                'best_run': 'smallest total SBD to cluster centroids',
                'data_root': str(args.data_root), 'groups': args.groups}
    with open(args.output / 'settings.json', 'w', encoding='utf-8') as file:
        json.dump(settings, file, indent=2)

    results = []
    for number, case in enumerate(cases, 1):
        _, times, centered, report = preprocess_expression(case['input'])
        gene_ids = [row[0] for row in centered]
        values = [row[1:] for row in centered]
        n = len(gene_ids)

        start = time.perf_counter()
        labels, centroids, n_found = run_kshape(values, args.k, args.seed, N_INIT, MAX_ITER)
        clustering_seconds = time.perf_counter() - start
        if n_found < args.k:
            print(f'  note: {case["dataset_id"]} has {n_found} non-empty clusters (K = {args.k})')

        start = time.perf_counter()
        distances = sbd_distance_matrix(values)
        distance_seconds = time.perf_counter() - start
        start = time.perf_counter()
        internal = silhouette_values(distances, labels)
        silhouette_seconds = time.perf_counter() - start

        # Reference labels are used only after clustering.
        matched, truth, n_reference = read_truth(case['truth'], gene_ids)
        prediction = [labels[i] for i in matched]
        aligned_truth = [''] * n
        for index, label in zip(matched, truth):
            aligned_truth[index] = label
        scores = clustering_scores(truth, prediction)

        folder = prediction_folder(case, METHOD)
        (args.output / folder).mkdir(parents=True)
        rows = []
        for i in range(n):
            # k-Shape has centroids, not medoids, so is_medoid is always 0
            rows.append({'gene_id': gene_ids[i], 'predicted_cluster': labels[i],
                         'true_label': aligned_truth[i], 'is_medoid': 0,
                         'silhouette': internal[i]})
        write_csv(args.output / folder / 'predictions.csv', rows)

        row = {'dataset_type': 'simulated', 'method': METHOD, 'k': args.k,
               'n_input_genes': n_reference, 'n_genes': n, 'n_scored_genes': len(matched),
               'retained_fraction': n / n_reference, 'n_timepoints': len(times),
               'ari': scores['ari'], 'nmi': scores['nmi'], 'silhouette': sum(internal) / n,
               'distance_seconds': distance_seconds, 'clustering_seconds': clustering_seconds,
               'silhouette_seconds': silhouette_seconds, 'cached_distance_and_clustering': 0,
               'prediction_file': (folder / 'predictions.csv').as_posix()}
        for name in ['dataset_id', 'dataset_group', 'factor', 'level_index', 'level', 'data_seed']:
            row[name] = case[name]
        row['n_clusters_found'] = n_found
        results.append(row)
        write_csv(args.output / 'results.csv', results)
        print(f'{number}/{len(cases)} {case["dataset_id"]}  ARI = {scores["ari"]:.3f}', flush=True)

    write_summaries(summarize(results), args.output)
    print('done:', args.output)


def main():
    parser = argparse.ArgumentParser(description='Simulated benchmark for k-Shape')
    parser.add_argument('--data-root', type=Path, default=TEAM_ROOT / 'data/simulated/test dataset')
    parser.add_argument('--groups', nargs='+', choices=['baseline', 'sweep'], default=['baseline', 'sweep'])
    parser.add_argument('--k', type=int, default=K)
    parser.add_argument('--seed', type=int, default=SEED)
    output = HERE / 'results' / datetime.now().strftime('kshape_%Y%m%d_%H%M%S')
    parser.add_argument('--output', type=Path, default=output)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('output folder already exists; use a new name')
    run(args)


if __name__ == '__main__':
    main()
