"""Three methods for comparison with the main Time DTW method."""

from math import fsum, isclose, isfinite, sqrt
from time import perf_counter

from src.main_method.dtw import distance_matrix
from src.main_method.k_medoids import k_medoids


def euclidean_k_medoids(values, times, k_values, seed=42):
    """Cluster using Euclidean distances and the project's K-medoids."""
    start = perf_counter()
    distances = distance_matrix(
        values, times,
        lambda x, y, _: sqrt(fsum((a - b) ** 2 for a, b in zip(x, y))),
    )
    distance_seconds = perf_counter() - start

    fits = {}
    for k in k_values:
        start = perf_counter()
        labels, medoids = k_medoids(distances, k, seed=seed)
        fits[k] = labels, medoids, distance_seconds + (perf_counter() - start)
    return distances, fits


def pearson_k_medoids(values, times, k_values, seed=42):
    """Cluster using 1 - Pearson correlation and the project's K-medoids."""
    start = perf_counter()
    centered = []
    squares = []
    flat = []
    for row in values:
        average = fsum(row) / len(row)
        deviations = [value - average for value in row]
        total = fsum(value * value for value in deviations)
        centered.append(deviations)
        squares.append(total)
        scale = max(1.0, max(abs(value) for value in row))
        flat.append(sqrt(total / len(row)) <= 1e-12 * scale)

    n = len(values)
    distances = [[0.0] * n for _ in values]
    for i in range(n):
        for j in range(i + 1, n):
            if flat[i] or flat[j]:
                distance = float(flat[i] != flat[j])
            else:
                cross = fsum(a * b for a, b in zip(centered[i], centered[j]))
                correlation = cross / sqrt(squares[i] * squares[j])
                distance = 1.0 - max(-1.0, min(1.0, correlation))
            distances[i][j] = distances[j][i] = distance
    distance_seconds = perf_counter() - start

    fits = {}
    for k in k_values:
        start = perf_counter()
        labels, medoids = k_medoids(distances, k, seed=seed)
        fits[k] = labels, medoids, distance_seconds + (perf_counter() - start)
    return distances, fits


def kshape_cluster(values, times, k_values, seed=42, n_init=5):
    """Run the upstream CPU k-Shape implementation on evenly sampled series.

    Uses The Datum Lab's kshape-python (MIT), commit
    778e735624d15848556e4d23fe38c321d453937a.
    Software and paper references are listed in README.md.
    """
    from multiprocessing import dummy as thread_workers
    from unittest.mock import patch

    import numpy as np
    from kshape import core

    step = times[1] - times[0]
    if any(not isclose(b - a, step) for a, b in zip(times, times[1:])):
        raise ValueError('k-Shape requires evenly spaced sampling times')

    start = perf_counter()
    # Each row is the expression trajectory of one gene.
    series = np.asarray(values, dtype=float)

    # Standardize each gene across time.
    with np.errstate(divide='ignore', invalid='ignore'):
        series = core.zscore(series, axis=1)

    # kshape-python expects (genes, time points, 1) for a single variable.
    series = series[:, :, None]
    normalization_seconds = perf_counter() - start

    fits = {}
    random_state = np.random.get_state()
    try:
        # Use a thread to avoid starting a new process at each iteration.
        with patch.object(core, 'multiprocessing', thread_workers):
            for k in k_values:
                start = perf_counter()
                best_labels = None
                best_cost = float('inf')
                # Try a different fixed seed for each run.
                for run in range(n_init):
                    np.random.seed(seed + run)
                    model = core.KShapeClusteringCPU(k)
                    with np.errstate(divide='ignore', invalid='ignore'):
                        model.fit(series)
                    labels = model.labels_.astype(int)

                    # Add up the distances from genes to their cluster centers.
                    cost = 0.0
                    for gene, label in zip(series, labels):
                        center = model.centroids_[label]
                        correlation = core._ncc_c_3dim([gene, center]).max()
                        cost += 1.0 - correlation
                    if isfinite(cost) and cost < best_cost:
                        best_labels = labels.tolist()
                        best_cost = cost

                if best_labels is None:
                    raise ValueError(f'k-Shape found no finite cost after {n_init} runs (k={k}).')

                seconds = normalization_seconds + (perf_counter() - start)
                fits[k] = best_labels, None, seconds
    finally:
        # Restore NumPy's random state even if a fit fails.
        np.random.set_state(random_state)

    n = len(series)

    # Calculate pairwise SBD only for silhouette evaluation.
    distances = [[0.0] * n for _ in values]
    for i in range(n):
        for j in range(i + 1, n):
            correlation = float(core._ncc_c_3dim([series[i], series[j]]).max())
            distances[i][j] = distances[j][i] = max(0.0, 1.0 - correlation)

    return distances, fits
