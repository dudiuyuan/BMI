"""Cluster a cleaned GSE3635 matrix and write the results."""

import csv
import json
from pathlib import Path
from time import perf_counter

from algorithm import dtw, euclidean, pearson
from algorithm.k_medoids import k_medoids


ROOT = Path(__file__).resolve().parents[1]
BASELINES = {
    "euclidean": euclidean.euclidean_distance,
    "pearson": pearson.pearson_distance,
}


def run(args):
    genes, times, expression = dtw.read_matrix(args.expression)
    if args.limit is not None:
        if args.limit < 2:
            raise ValueError("--limit must be at least 2")
        genes = genes[:args.limit]
        expression = expression[:args.limit]
    if args.k < 1 or args.k > len(genes):
        raise ValueError("k must be between 1 and the number of genes")
    if args.n_init < 1 or args.max_iter < 1:
        raise ValueError("n-init and max-iter must be positive")

    if args.method in BASELINES:
        distance = BASELINES[args.method]
    else:
        config = dtw.Config(**dtw.MODES[args.method][1])

        def distance(x, y, sample_times):
            return dtw.dtw_distance(x, y, sample_times, config)

    start = perf_counter()
    matrix = dtw.distance_matrix(expression, times, distance)
    distance_seconds = perf_counter() - start

    start = perf_counter()
    labels, medoids = k_medoids(matrix, args.k, args.seed, args.n_init, args.max_iter)
    clustering_seconds = perf_counter() - start

    output = args.output
    if output is None:
        output = ROOT / ("results/real_smoke" if args.limit is not None else "results/real_clustering")
    output = output / args.method
    output.mkdir(parents=True, exist_ok=True)

    medoid_indices = set(medoids)
    with (output / "assignments.csv").open("w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["gene_id", "cluster_id", "is_medoid"])
        for index, gene in enumerate(genes):
            writer.writerow([gene, labels[index], int(index in medoid_indices)])

    with (output / "medoids.csv").open("w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["cluster_id", "gene_id", *[f"t{t:g}" for t in times]])
        for cluster, index in enumerate(medoids):
            writer.writerow([cluster, genes[index], *expression[index]])

    metadata = {
        "expression": str(args.expression.resolve()),
        "method": args.method,
        "genes": len(genes),
        "time_points": times,
        "k": args.k,
        "seed": args.seed,
        "n_init": args.n_init,
        "max_iter": args.max_iter,
        "distance_seconds": distance_seconds,
        "clustering_seconds": clustering_seconds,
    }
    (output / "run.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Clustered {len(genes)} genes with {args.method}. Results: {output}")


def add_arguments(parser):
    parser.add_argument("--expression", type=Path, default=ROOT / "data/real/GSE3635/centered.csv")
    parser.add_argument("--method", choices=[*BASELINES, *dtw.MODES], default="euclidean")
    parser.add_argument("--k", type=int, default=5)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--n-init", type=int, default=5)
    parser.add_argument("--max-iter", type=int, default=100)
    parser.add_argument("--limit", type=int, help="Cluster only the first N genes for a quick check.")
    parser.add_argument("--output", type=Path, help="Directory where each method creates its own result folder.")
