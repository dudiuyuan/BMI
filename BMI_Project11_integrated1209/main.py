"""Cluster an expression CSV with DTW and K-medoids."""

import argparse
from pathlib import Path

from src.input.preprocessing import preprocess_expression
from src.main_method.cluster_plots import save_cluster_outputs
from src.main_method.dtw import MODES, Config, distance_matrix, dtw_distance
from src.main_method.k_medoids import k_medoids


def run_experiment(input_path, k, random_seed, output_dir, *, mode='Time', limit=None):
    names, times, rows, _ = preprocess_expression(input_path)
    if limit is not None:
        rows = rows[:max(0, limit)]

    gene_ids = [row[0] for row in rows]
    values = [row[1:] for row in rows]
    config = Config(**MODES[mode])

    def distance(x, y, times):
        return dtw_distance(x, y, times, config)

    distances = distance_matrix(values, times, distance)
    labels, medoids = k_medoids(distances, k, seed=random_seed)

    return save_cluster_outputs(output_dir, names, times, gene_ids, values, labels, medoids)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True, type=Path, help='Expression CSV')
    parser.add_argument('--mode', choices=MODES, default='Time', help='DTW mode (default: Time)')
    parser.add_argument('--k', type=int, default=6, help='Number of clusters')
    parser.add_argument('--seed', type=int, default=42, help='K-medoids random seed')
    parser.add_argument('--output', required=True, type=Path, help='Folder for CSVs and figure')
    parser.add_argument('--limit', type=int, help='Cluster only the first N retained genes')
    args = parser.parse_args()
    result = run_experiment(args.input, args.k, args.seed, args.output,
                            mode=args.mode, limit=args.limit)
    print(result)


if __name__ == '__main__':
    main()
