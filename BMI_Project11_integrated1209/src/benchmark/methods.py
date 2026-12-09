"""Three methods for comparison with the main Time DTW method."""

from math import fsum, isclose, sqrt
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


def kshape_cluster(values, times, k_values, seed=42, n_init=5, max_iter=100):
    """Run the upstream CPU k-Shape implementation on evenly sampled series.

    Code: The Datum Lab, https://github.com/thedatumorg/kshape-python (MIT),
    commit 778e735624d15848556e4d23fe38c321d453937a.
    Method: Paparrizos and Gravano (2015), https://doi.org/10.1145/2723372.2737793.
    Extended paper: Paparrizos and Gravano (2017), https://doi.org/10.1145/3044711.
    """
    from multiprocessing.pool import ThreadPool
    from types import SimpleNamespace
    from unittest.mock import patch

    import numpy as np
    from kshape import core

    step = times[1] - times[0]
    if any(not isclose(b - a, step) for a, b in zip(times, times[1:])):
        raise ValueError('k-Shape requires evenly spaced sampling times')

    start = perf_counter()
    with np.errstate(divide='ignore', invalid='ignore'):
        series = core.zscore(np.asarray(values, dtype=float), axis=1)[:, :, None]
    normalization_seconds = perf_counter() - start
    n = len(series)

    # Pairwise shape-based distances for the silhouette score.
    distances = [[0.0] * n for _ in values]
    for i in range(n):
        for j in range(i + 1, n):
            correlation = float(core._ncc_c_3dim([series[i], series[j]]).max())
            distances[i][j] = distances[j][i] = max(0.0, 1.0 - correlation)

    fits = {}
    random_state = np.random.get_state()
    try:
        # One mapping worker avoids starting a new OS process at every iteration.
        with patch.object(core, 'multiprocessing', SimpleNamespace(Pool=ThreadPool)):
            with np.errstate(divide='ignore', invalid='ignore'):
                for k in k_values:
                    start = perf_counter()
                    best_labels = None
                    best_cost = float('inf')
                    for run in range(n_init + 15):
                        if run >= n_init and best_labels is not None:
                            break
                        np.random.seed(seed + run)
                        model = core.KShapeClusteringCPU(k, centroid_init='zero',
                                                         max_iter=max_iter, n_jobs=1)
                        model.fit(series)
                        labels = model.labels_.astype(int)
                        if len(set(labels)) < k:
                            continue
                        cost = sum(1.0 - core._ncc_c_3dim([gene, model.centroids_[label]]).max()
                                   for gene, label in zip(series, labels))
                        if cost < best_cost:
                            best_labels = labels.tolist()
                            best_cost = cost
                    seconds = normalization_seconds + (perf_counter() - start)
                    fits[k] = best_labels, None, seconds
    finally:
        np.random.set_state(random_state)

    return distances, fits
