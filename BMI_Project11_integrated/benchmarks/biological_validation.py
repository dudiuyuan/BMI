"""Check whether existing GSE3635 clusters share Spellman annotations."""

import csv
import json
import random
from collections import Counter
from pathlib import Path

from algorithm.dtw import read_matrix


ROOT = Path(__file__).resolve().parents[1]
REAL_DATA = ROOT / "data" / "real"
ANNOTATIONS = ("Process", "Function")
MISSING = {"", "unknown", "na", "n/a", "none", "null", "?"}


def read_by_gene(path, id_column, value_columns):
    with path.open(encoding="utf-8-sig", newline="") as file:
        reader = csv.DictReader(file)
        required = [id_column, *value_columns]
        if not all(column in (reader.fieldnames or []) for column in required):
            raise ValueError(f"{path} must contain these columns: {', '.join(required)}")
        rows = {}
        for row in reader:
            gene = (row[id_column] or "").strip().upper()
            if not gene or gene in rows:
                raise ValueError(f"{path}: empty or repeated gene ID {gene!r}")
            rows[gene] = {}
            for column in value_columns:
                value = (row[column] or "").strip()
                rows[gene][column] = value
    return rows


def save_csv(path, columns, rows):
    with path.open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def count_pairs(n):
    return n * (n - 1) // 2


def count_matching_pairs(clusters, annotations):
    counts = Counter(zip(clusters, annotations))
    return sum(count_pairs(size) for size in counts.values())


def functional_coherence(clusters, annotations, permutations, seed):
    """Compare observed matching pairs with shuffled annotations."""
    total_pairs = sum(count_pairs(size) for size in Counter(clusters).values())
    observed_pairs = count_matching_pairs(clusters, annotations)
    if total_pairs == 0:
        return None, None, None, total_pairs

    rng = random.Random(seed)
    shuffled = list(annotations)
    null_total = 0
    at_least_observed = 0
    for _ in range(permutations):
        rng.shuffle(shuffled)
        matches = count_matching_pairs(clusters, shuffled)
        null_total += matches
        if matches >= observed_pairs:
            at_least_observed += 1
    observed = observed_pairs / total_pairs
    null_mean = null_total / (permutations * total_pairs)
    p_value = (at_least_observed + 1) / (permutations + 1)
    return observed, null_mean, p_value, total_pairs


def add_fdr(rows):
    """Benjamini-Hochberg correction over the supplied p-values."""
    ranked = sorted(rows, key=lambda row: row["p_value"])
    adjusted = 1.0
    for rank in range(len(ranked), 0, -1):
        row = ranked[rank - 1]
        adjusted = min(adjusted, row["p_value"] * len(ranked) / rank)
        row["q_value"] = adjusted


def process_enrichment(assignments, genes, processes):
    from scipy.stats import fisher_exact

    total = len(genes)
    background = Counter(processes)
    rows = []
    for method, labels in assignments.items():
        clusters = [labels[gene] for gene in genes]
        cluster_sizes = Counter(clusters)
        counts = Counter(zip(clusters, processes))
        for cluster, size in sorted(cluster_sizes.items()):
            for process, term_count in sorted(background.items()):
                hits = counts[cluster, process]
                table = [[hits, size - hits], [term_count - hits, total - size - term_count + hits]]
                p_value = fisher_exact(table, alternative="greater")[1]
                rows.append(dict(method=method, cluster_id=cluster, process=process, hits=hits,
                                 cluster_annotated=size, background_hits=term_count,
                                 background_annotated=total, p_value=p_value))
    add_fdr(rows)
    return rows


def assignment_files(specifications, directory):
    if not specifications:
        files = {path.parent.name: path for path in sorted(directory.glob("*/assignments.csv"))}
        if not files:
            raise ValueError("No assignments found. Run run_experiments.py real first or pass --assignments-dir.")
        return files

    files = {}
    for item in specifications:
        method, separator, filename = item.partition("=")
        method = method.strip()
        if not separator or not method or not filename or method in files:
            raise ValueError("--assignment expects a different METHOD=CSV for each method")
        files[method] = Path(filename)
    return files


def run(args):
    if args.permutations < 1:
        raise ValueError("Use at least one permutation")
    expression_ids, _, _ = read_matrix(args.expression)
    expression_genes = [gene.strip().upper() for gene in expression_ids]
    if len(set(expression_genes)) != len(expression_genes):
        raise ValueError("Repeated expression gene IDs after normalizing case")
    reference = read_by_gene(args.reference, "ORF", ANNOTATIONS)

    assignments = {}
    shared = set(expression_genes)
    for method, path in assignment_files(args.assignment, args.assignments_dir).items():
        rows = read_by_gene(path, "gene_id", ["cluster_id"])
        labels = {gene: row["cluster_id"] for gene, row in rows.items()}
        if not labels or "" in labels.values():
            raise ValueError(f"{method}: missing cluster labels")
        assignments[method] = labels
        shared.intersection_update(labels)

    if not assignments or not shared:
        raise ValueError("Need at least one assignments CSV with genes in the expression matrix")
    matched = [gene for gene in expression_genes if gene in shared and gene in reference]
    if not matched:
        raise ValueError("No common expression and assignment IDs match Spellman ORFs")

    results = []
    enrichment = []
    for annotation in ANNOTATIONS:
        genes = []
        values = []
        for gene in matched:
            value = " ".join(reference[gene][annotation].casefold().split())
            if value not in MISSING:
                genes.append(gene)
                values.append(value)
        if annotation == "Process" and args.enrichment and genes:
            enrichment = process_enrichment(assignments, genes, values)

        for method, labels in assignments.items():
            clusters = [labels[gene] for gene in genes]
            score, null, p_value, total_pairs = functional_coherence(
                clusters, values, args.permutations, args.seed
            )
            results.append(dict(method=method, annotation=annotation, annotated_genes=len(genes),
                                within_cluster_pairs=total_pairs, coherence=score,
                                permutation_mean=null, p_value=p_value))

    for row in results:
        row["q_value"] = None
    add_fdr([row for row in results if row["p_value"] is not None])
    output = args.output
    output.mkdir(parents=True, exist_ok=True)
    save_csv(output / "matched_genes.csv", ["gene_id", *ANNOTATIONS],
             [dict(gene_id=gene, **reference[gene]) for gene in matched])
    save_csv(output / "functional_coherence.csv", list(results[0]), results)
    if enrichment:
        save_csv(output / "process_enrichment.csv", list(enrichment[0]), enrichment)
    summary = {
        "expression_genes": len(expression_genes),
        "assigned_genes_by_method": {method: len(labels) for method, labels in assignments.items()},
        "common_genes_before_annotation": len(shared),
        "matched_spellman_genes": len(matched),
        "permutations": args.permutations,
        "seed": args.seed,
        "process_enrichment_requested": args.enrichment,
    }
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Validated {len(assignments)} methods on {len(matched)} matched genes. Results: {output}")


def add_arguments(parser):
    parser.add_argument("--expression", type=Path, default=REAL_DATA / "GSE3635" / "centered.csv")
    parser.add_argument("--reference", type=Path,
                        default=REAL_DATA / "Biological_validation" / "Spellman_gene_labels.csv")
    parser.add_argument("--assignment", action="append", metavar="METHOD=CSV",
                        help="Repeat to read specific METHOD=CSV assignment files.")
    parser.add_argument("--assignments-dir", type=Path, default=ROOT / "results/real_clustering",
                        help="Read METHOD/assignments.csv from a clustering results directory.")
    parser.add_argument("--permutations", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--enrichment", action="store_true", help="Also run Process enrichment (requires SciPy).")
    parser.add_argument("--output", type=Path, default=ROOT / "results" / "biological")
