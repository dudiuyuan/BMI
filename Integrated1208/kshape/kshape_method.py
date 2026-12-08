"""Run the original k-Shape code (kshape-python) on our expression data.

k-Shape is a complete clustering algorithm: it uses the shape-based
distance (SBD) and recomputes a shape centroid for each cluster.
We call the authors' code unchanged and only add:
  - z-normalisation of each gene (as in the k-Shape paper),
  - a seed and several random starts (their code has neither),
  - an SBD distance matrix, used only for the silhouette score.
"""
import sys
from pathlib import Path

import numpy as np

KSHAPE_DIR = Path(__file__).resolve().parent / 'kshape-python'
sys.path.insert(0, str(KSHAPE_DIR))
from kshape import core
from kshape.core import KShapeClusteringCPU, zscore, _ncc_c_3dim


class SerialPool:
    # kshape-python opens a multiprocessing.Pool in every iteration.
    # This does the same work one pair at a time, so it also runs in a
    # notebook and on macOS without the  if __name__ == '__main__'  issue.
    def __init__(self, n_jobs):
        self.n_jobs = n_jobs

    def map(self, function, items):
        results = []
        for item in items:
            results.append(function(item))
        return results

    def close(self):
        pass


class SerialMultiprocessing:
    Pool = SerialPool

    def cpu_count(self):
        return 1


core.multiprocessing = SerialMultiprocessing()


def to_array(values):
    # list of genes -> array of shape (genes, time points, 1), each gene z-scored
    data = np.array(values, dtype=float)
    data = zscore(data, axis=1, ddof=0)   # flat genes become all zeros
    return np.expand_dims(data, axis=2)


def sbd(x, y):
    # shape-based distance between two series of shape (time points, 1)
    return 1 - _ncc_c_3dim([x, y]).max()


def total_sbd(data, labels, centroids):
    # sum of SBD from each gene to its own cluster centroid
    total = 0.0
    for i in range(len(data)):
        total += sbd(data[i], centroids[labels[i]])
    return total


def run_kshape(values, k, seed=42, n_init=5, max_iter=100):
    """Return (labels, centroids, n_clusters_found) of the best of n_init runs.

    The best run is the one with the smallest total SBD to the centroids.
    """
    data = to_array(values)
    best = None
    for run in range(n_init):
        np.random.seed(seed + run)   # kshape-python uses the global numpy RNG
        model = KShapeClusteringCPU(k, centroid_init='zero', max_iter=max_iter, n_jobs=1)
        model.fit(data)
        labels = model.labels_.astype(int)
        score = total_sbd(data, labels, model.centroids_)
        if best is None or score < best[0]:
            best = (score, labels, model.centroids_)
    labels = best[1].tolist()
    return labels, best[2], len(set(labels))


def sbd_distance_matrix(values):
    # pairwise SBD between all genes (for the silhouette score)
    data = to_array(values)
    n = len(data)
    distances = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            value = max(0.0, sbd(data[i], data[j]))
            distances[i][j] = value
            distances[j][i] = value
    return distances
