"""Compare integrated DTW with tslearn k-Shape on six-class simulations."""

import csv
import gzip
import hashlib
import json
import os
import sys
from collections import defaultdict
from dataclasses import dataclass
from importlib.metadata import version
from pathlib import Path
from statistics import mean, stdev

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parent / "lzy"
INTEGRATED = PROJECT / "BMI_Project11_integrated"
TEST = INTEGRATED / "data" / "simulated" / "test"
OUTPUT = ROOT / "results"

sys.dont_write_bytecode = True
sys.path[:0] = [str(ROOT / ".deps"), str(INTEGRATED)]
os.environ["NUMBA_CACHE_DIR"] = str(ROOT / ".numba-cache")
os.environ["MPLCONFIGDIR"] = str(ROOT / ".mplconfig")
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"

import matplotlib
import numpy as np
from sklearn.metrics import adjusted_rand_score
from tslearn.clustering import KShape
from tslearn.preprocessing import TimeSeriesScalerMeanVariance

from algorithm.dtw import Config as IntegratedConfig
from algorithm.dtw import MODES, dtw_distance
from algorithm.k_medoids import k_medoids
from algorithm.matrix import read_matrix

matplotlib.use("Agg")
from matplotlib import pyplot as plt

K = 6
SEEDS = tuple(range(1, 21))
N_INIT = 5
MAX_ITER = 100
INTEGRATED_PARAMS = MODES["Diagonal & Time"]
METHODS = ("integrated_dtw", "k_shape")
METHOD_STYLE = {
    "integrated_dtw": ("Integrated Diagonal & Time + K-medoids", "#405ea2", "s"),
    "k_shape": ("k-Shape", "#b34d28", "^"),
}
METRICS = (
    ("ari", "Adjusted Rand Index", "Higher is better"),
    ("early_late_cocluster", "Early–late pairs in the same cluster (%)", "Lower is better"),
)


@dataclass(frozen=True)
class Dataset:
    name: str
    path: Path
    data_seed: int
    shift: float | None = None


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def datasets():
    medium = PROJECT / "zrz" / "simulation_new"
    baseline = TEST / "baseline"
    fixed = [
        Dataset("medium", medium, 2028),
        Dataset("test_baseline", baseline, 94000),
    ]
    sweep = TEST / "sweep"
    for row in read_csv(sweep / "sweep_index.csv"):
        if row["factor"] == "max_shift":
            seed = int(row["seed"])
            level = float(row["level"])
            fixed.append(Dataset(f"shift_{level:g}_seed_{seed}", sweep / row["relative_dir"], seed, level))
    return fixed


def integrated_distances(values, times):
    config = IntegratedConfig(**INTEGRATED_PARAMS)
    n = len(values)
    distances = [[0.0] * n for _ in values]
    for i, left in enumerate(values):
        for j in range(i + 1, n):
            distance = dtw_distance(left, values[j], times, config)
            distances[i][j] = distances[j][i] = distance
    return distances


def evaluate(dataset, predictions):
    expression_file = dataset.path / "processed" / "centered.csv"
    truth_file = dataset.path / "ground_truth.csv"
    genes, times, values = read_matrix(expression_file)
    truth_rows = read_csv(truth_file)
    truth_by_gene = {row["gene_id"]: row["true_cluster"] for row in truth_rows}
    if len(set(genes)) != len(genes) or len(truth_by_gene) != len(truth_rows):
        raise ValueError(f"{dataset.name}: duplicate identifiers")
    truth = np.asarray([truth_by_gene[gene] for gene in genes])
    if len(set(truth)) != K or not np.isfinite(values).all():
        raise ValueError(f"{dataset.name}: expected six classes and finite expression values")
    early = np.flatnonzero(truth == "early_peak")
    late = np.flatnonzero(truth == "late_peak")
    cross_pairs = int(early.size * late.size)
    if not cross_pairs:
        raise ValueError(f"{dataset.name}: missing early or late peaks")

    distances = integrated_distances(values, times)
    shape_input = TimeSeriesScalerMeanVariance().fit_transform(np.asarray(values)[:, :, None])
    scores = []
    for method in METHODS:
        for seed in SEEDS:
            if method == "k_shape":
                estimator = KShape(n_clusters=K, random_state=seed, n_init=N_INIT, max_iter=MAX_ITER)
                labels = estimator.fit_predict(shape_input)
            else:
                labels, _ = k_medoids(distances, k=K, seed=seed, n_init=N_INIT, max_iter=MAX_ITER)
            labels = np.asarray(labels)
            if set(labels) != set(range(K)):
                raise ValueError(f"{dataset.name}: {method} returned an invalid six-cluster result, seed {seed}")
            same = int(np.count_nonzero(labels[early, None] == labels[late]))
            scores.append({
                "dataset": dataset.name, "data_seed": dataset.data_seed, "max_shift": dataset.shift,
                "method": method, "cluster_seed": seed, "k": K, "genes": len(genes),
                "ari": adjusted_rand_score(truth, labels), "early_late_pairs": cross_pairs,
                "early_late_same_pairs": same, "early_late_cocluster": same / cross_pairs,
            })
            predictions.writerows(
                (dataset.name, method, seed, gene, label, cluster)
                for gene, label, cluster in zip(genes, truth, labels, strict=True)
            )
    metadata = {
        "dataset": dataset.name, "expression": str(expression_file), "ground_truth": str(truth_file),
        "expression_sha256": sha256(expression_file), "ground_truth_sha256": sha256(truth_file),
        "gene_count": len(genes), "times": times,
    }
    return scores, metadata


def group(rows, *fields):
    grouped = defaultdict(list)
    for row in rows:
        grouped[tuple(row[field] for field in fields)].append(row)
    return grouped


def summarize(rows):
    dataset_summary = []
    for (dataset, data_seed, shift, method), runs in group(rows, "dataset", "data_seed", "max_shift", "method").items():
        summary = {"dataset": dataset, "data_seed": data_seed, "max_shift": shift,
                   "method": method, "clustering_runs": len(runs)}
        for metric, *_ in METRICS:
            scores = [row[metric] for row in runs]
            summary.update({f"{metric}_mean": mean(scores), f"{metric}_sd": stdev(scores),
                            f"{metric}_min": min(scores), f"{metric}_max": max(scores)})
        dataset_summary.append(summary)

    sweep_rows = [row for row in dataset_summary if row["max_shift"] is not None]
    sweep_summary = []
    for (shift, method), cases in group(sweep_rows, "max_shift", "method").items():
        summary = {"max_shift": shift, "method": method, "data_replicates": len(cases)}
        for metric, *_ in METRICS:
            scores = [row[f"{metric}_mean"] for row in cases]
            summary.update({f"{metric}_mean": mean(scores), f"{metric}_sd": stdev(scores)})
        sweep_summary.append(summary)
    return dataset_summary, sweep_summary


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def save_plot(figure, name):
    figure.savefig(OUTPUT / f"{name}.png", dpi=200, bbox_inches="tight")
    figure.savefig(OUTPUT / f"{name}.svg", bbox_inches="tight")
    plt.close(figure)


def plot_fixed(rows):
    figure, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), layout="constrained")
    titles = {"medium": "Medium simulation\n(seed 2028)",
              "test_baseline": "Integrated test baseline\n(seed 94000)"}
    for ax, (metric, label, direction) in zip(axes, METRICS, strict=True):
        scale = 1 if metric == "ari" else 100
        for index, method in enumerate(METHODS):
            name, color, marker = METHOD_STYLE[method]
            offset = (index - (len(METHODS) - 1) / 2) * 0.30
            for i, dataset in enumerate(titles):
                scores = [row[metric] * scale for row in rows
                          if row["dataset"] == dataset and row["method"] == method]
                ax.errorbar(i + offset, mean(scores), yerr=stdev(scores), fmt=marker,
                            color=color, capsize=3, label=name if i == 0 else None)
        ax.set_xticks(range(len(titles)), list(titles.values()))
        ax.set_ylabel(label)
        ax.set_title(direction)
        ax.grid(axis="y", alpha=0.25)
        if metric != "ari":
            ax.set_ylim(bottom=0)
    axes[0].legend(loc="best", fontsize=8)
    figure.suptitle("Six-class clustering (K=6) · Mean ± SD across 20 initialization seeds")
    save_plot(figure, "six_class_comparison")


def plot_sweep(rows):
    figure, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), layout="constrained")
    for ax, (metric, label, direction) in zip(axes, METRICS, strict=True):
        scale = 1 if metric == "ari" else 100
        for method in METHODS:
            name, color, marker = METHOD_STYLE[method]
            cases = sorted((row for row in rows if row["method"] == method), key=lambda row: row["max_shift"])
            ax.errorbar([row["max_shift"] for row in cases],
                        [row[f"{metric}_mean"] * scale for row in cases],
                        yerr=[row[f"{metric}_sd"] * scale for row in cases],
                        color=color, marker=marker, capsize=3, label=name)
        ax.set_xlabel("Simulated maximum time shift (fraction of duration)")
        ax.set_ylabel(label)
        ax.set_title(direction)
        ax.grid(axis="y", alpha=0.25)
        if metric != "ari":
            ax.set_ylim(bottom=0)
    axes[0].legend(loc="best", fontsize=8)
    figure.suptitle("Time-shift sweep (K=6) · Mean ± SD across five data seeds per level")
    save_plot(figure, "time_shift_sweep")


def main():
    OUTPUT.mkdir(exist_ok=True)
    all_scores, sources = [], []
    with gzip.open(OUTPUT / "assignments.csv.gz", "wt", encoding="utf-8", newline="") as stream:
        predictions = csv.writer(stream)
        predictions.writerow(("dataset", "method", "cluster_seed", "gene_id", "true_cluster", "cluster_id"))
        for dataset in datasets():
            scores, source = evaluate(dataset, predictions)
            all_scores.extend(scores)
            sources.append(source)
            print(f"{dataset.name}: {len(scores)} completed runs", flush=True)

    dataset_summary, sweep_summary = summarize(all_scores)
    write_csv(OUTPUT / "per_seed_metrics.csv", all_scores)
    write_csv(OUTPUT / "dataset_summary.csv", dataset_summary)
    write_csv(OUTPUT / "shift_summary.csv", sweep_summary)
    run = {
        "k": K, "seeds": SEEDS, "n_init": N_INIT, "max_iter": MAX_ITER,
        "integrated_dtw_parameters": INTEGRATED_PARAMS,
        "k_shape_preprocessing": "per-series z-score on the same centered matrix",
        "early_late_metric": "same predicted cluster / all true early × true late gene pairs",
        "source_code_sha256": {
            str(path): sha256(path) for path in (
                INTEGRATED / "algorithm" / "dtw.py", INTEGRATED / "algorithm" / "k_medoids.py",
            )
        },
        "versions": {name: version(name) for name in ("tslearn", "numpy", "scikit-learn", "matplotlib")},
        "inputs": sources,
    }
    (OUTPUT / "run.json").write_text(json.dumps(run, indent=2) + "\n", encoding="utf-8")
    plot_fixed(all_scores)
    plot_sweep(sweep_summary)


if __name__ == "__main__":
    main()
