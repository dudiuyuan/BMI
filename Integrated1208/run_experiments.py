"""Cluster or plot expression data, benchmark simulations, or run biological validation."""

import argparse
from datetime import datetime
from pathlib import Path

from benchmarks import benchmark
from benchmarks.data_loader import write_csv
from data.preprocessing import preprocess_expression

ROOT = Path(__file__).resolve().parent


def make_run_dir(output_dir, input_path, method, k, seed):
    timestamp = datetime.now().strftime('%Y%m%d_%H%M%S_%f')
    method_name = method.replace(' & ', '-')
    name = f'{Path(input_path).stem}_{method_name}_k{k}_s{seed}_{timestamp}'
    folder = Path(output_dir) / name
    folder.mkdir(parents=True)
    return folder


def run_experiment(input_path, k, random_seed, output_dir, *, method='Time', limit=None):
    """Preprocess a raw CSV, cluster its retained genes and return the result path."""
    from algorithm.k_medoids import k_medoids

    _, times, rows, _ = preprocess_expression(input_path)
    gene_ids = [row[0] for row in rows]
    values = [row[1:] for row in rows]
    if limit is not None:
        if limit < 1:
            raise ValueError('The gene limit must be positive')
        gene_ids = gene_ids[:limit]
        values = values[:limit]
    if not 1 <= k <= len(gene_ids):
        raise ValueError(f'K must be between 1 and {len(gene_ids)} retained genes')

    distances = benchmark.calculate_distances(values, times, method)
    labels, medoids = k_medoids(distances, k=k, seed=random_seed)
    output_dir = make_run_dir(output_dir, input_path, method, k, random_seed)
    result = output_dir / 'clusters.csv'
    rows = [{'gene_id': gene, 'cluster': label, 'is_medoid': int(i in medoids)}
            for i, (gene, label) in enumerate(zip(gene_ids, labels))]
    write_csv(result, rows)
    return result


def add_clustering_arguments(parser):
    parser.add_argument('--k', type=int, default=benchmark.K)
    parser.add_argument('--seed', '--random-seed', dest='seed', type=int, default=benchmark.SEED)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='experiment', required=True)

    cluster = commands.add_parser('cluster', help='Cluster a gene expression CSV')
    cluster.add_argument('--input', type=Path, required=True)
    cluster.add_argument('--output', type=Path, default=ROOT / 'results',
                         help='Parent directory for the new run (default: results/)')
    cluster.add_argument('--method', choices=benchmark.METHODS, default='Time')
    cluster.add_argument('--limit', type=int, help='Cluster only the first N retained genes')
    add_clustering_arguments(cluster)

    plot = commands.add_parser('plot', help='Plot saved clusters without reclustering')
    plot.add_argument('--input', type=Path, required=True, help='Original expression CSV')
    plot.add_argument('--run-dir', type=Path, required=True, help='Directory containing clusters.csv')

    synthetic = commands.add_parser('synthetic', help='Score clustering on simulated data')
    benchmark.add_arguments(synthetic)
    synthetic.add_argument('--plots', action='store_true', help='Plot results with Matplotlib')

    commands.add_parser('biological', help='Run biological validation on GSE3635')
    args = parser.parse_args()

    try:
        if args.experiment == 'cluster':
            print(run_experiment(args.input, args.k, args.seed, args.output,
                                 method=args.method, limit=args.limit))
        elif args.experiment == 'plot':
            from algorithm.cluster_plots import plot_clusters

            print(plot_clusters(args.input, args.run_dir))
        elif args.experiment == 'biological':
            from biological_validation import validation

            validation.run()
        else:
            benchmark.run(args)
            if args.plots:
                from benchmarks.plotting import plot_results

                plot_results(args.output / 'results.csv', args.output / 'summary', write_tables=False)
    except (ValueError, OSError, ImportError) as error:
        parser.exit(1, f'Error: {error}\n')


if __name__ == '__main__':
    main()
