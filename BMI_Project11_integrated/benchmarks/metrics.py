"""ARI, NMI and silhouette scores for clustering, and run time.

ARI uses Hubert-Arabie adjustment. NMI uses arithmetic-mean entropy.
"""
import time
from collections import Counter
from math import fsum, log

from algorithm.k_medoids import k_medoids


def clustering_scores(truth, prediction):
    truth, prediction = list(truth), list(prediction)
    if not truth or len(truth) != len(prediction):
        raise ValueError("Truth and prediction must have the same positive length")
    n = len(truth)
    rows, cols = Counter(truth), Counter(prediction)
    cells = Counter(zip(truth, prediction))
    choose2 = lambda size: size * (size - 1) // 2
    if n < 2:
        return {"ari": 1.0, "nmi": 1.0}
    observed = sum(choose2(size) for size in cells.values())
    sum_rows = sum(choose2(size) for size in rows.values())
    sum_cols = sum(choose2(size) for size in cols.values())
    # An integer form avoids cancellation when the expected agreement is large.
    numerator = 2 * (observed * choose2(n) - sum_rows * sum_cols)
    denominator = (sum_rows + sum_cols) * choose2(n) - 2 * sum_rows * sum_cols
    ari = numerator / denominator if denominator else 1.0
    h_true = -fsum(count / n * log(count / n) for count in rows.values())
    h_prediction = -fsum(count / n * log(count / n) for count in cols.values())
    mutual = fsum(count / n * log(count * n / (rows[a] * cols[b])) for (a, b), count in cells.items())
    normalizer = (h_true + h_prediction) / 2
    nmi = mutual / normalizer if normalizer else 1.0
    # Remove harmless negative or above-one roundoff; never hide a structural error.
    if -1e-12 < nmi < 0:
        nmi = 0.0
    if 1 < nmi < 1 + 1e-12:
        nmi = 1.0
    return {"ari": ari, "nmi": nmi}


def silhouette_score(distances, labels):
    """Return the mean silhouette score for one clustering."""
    n = len(distances)
    for row in distances:
        if len(row) != n:
            raise ValueError("The distance matrix must be square.")
    if len(labels) != n:
        raise ValueError("There must be one cluster label per gene.")

    groups = {}
    for gene, label in enumerate(labels):
        if label not in groups:
            groups[label] = []
        groups[label].append(gene)
    if not 2 <= len(groups) < n:
        raise ValueError("Silhouette requires between 2 and n - 1 clusters.")

    score_sum = 0.0
    for gene, label in enumerate(labels):
        own_group = groups[label]
        if len(own_group) == 1:
            continue  # Silhouette is zero for a single gene in a cluster.

        # Average distance to the other genes in this cluster.
        total = 0
        for other in own_group:
            if other != gene:
                total += distances[gene][other]
        a = total / (len(own_group) - 1)

        # Find the closest other cluster by average distance.
        b = float("inf")
        for other_label, members in groups.items():
            if other_label == label:
                continue
            total = 0
            for other in members:
                total += distances[gene][other]
            average = total / len(members)
            if average < b:
                b = average

        scale = max(a, b)
        if scale > 0:
            score_sum += (b - a) / scale

    return score_sum / n


def compare_k(distances, k_values, seed=42, n_init=5, max_iter=100):
    """Return the silhouette score for each k."""
    scores = {}
    for k in k_values:
        if not 2 <= k < len(distances):
            raise ValueError("Candidate k values must be between 2 and n - 1.")
        labels, _ = k_medoids(
            distances, k=k, seed=seed, n_init=n_init, max_iter=max_iter
        )
        scores[k] = silhouette_score(distances, labels)
    return scores


def timed(function):
    """Run function() and return (its result, seconds it took)."""
    start = time.perf_counter()
    result = function()
    seconds = time.perf_counter() - start
    return result, seconds
