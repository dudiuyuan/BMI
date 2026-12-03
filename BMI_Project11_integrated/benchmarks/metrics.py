"""Calculate ARI, NMI and silhouette scores."""

from math import log


def choose_two(number):
    return number * (number - 1) // 2


def entropy(counts, n):
    value = 0.0
    for count in counts.values():
        probability = count / n
        value -= probability * log(probability)
    return value


def clustering_scores(truth, prediction):
    if len(truth) == 0 or len(truth) != len(prediction):
        raise ValueError('Truth and prediction must have the same positive length.')

    n = len(truth)
    true_counts = {}
    predicted_counts = {}
    joint_counts = {}
    for i in range(n):
        true_label = truth[i]
        predicted_label = prediction[i]
        pair = (true_label, predicted_label)
        true_counts[true_label] = true_counts.get(true_label, 0) + 1
        predicted_counts[predicted_label] = predicted_counts.get(predicted_label, 0) + 1
        joint_counts[pair] = joint_counts.get(pair, 0) + 1

    # ARI compares pairs of genes and corrects for agreement by chance.
    observed = 0
    for count in joint_counts.values():
        observed += choose_two(count)
    true_pairs = 0
    for count in true_counts.values():
        true_pairs += choose_two(count)
    predicted_pairs = 0
    for count in predicted_counts.values():
        predicted_pairs += choose_two(count)

    ari = 1.0
    if n > 1:
        expected = true_pairs * predicted_pairs / choose_two(n)
        maximum = (true_pairs + predicted_pairs) / 2
        if maximum != expected:
            ari = (observed - expected) / (maximum - expected)

    # NMI divides mutual information by the mean of the two entropies.
    information = 0.0
    for pair, count in joint_counts.items():
        true_label, predicted_label = pair
        ratio = count * n / (true_counts[true_label] * predicted_counts[predicted_label])
        information += count / n * log(ratio)
    mean_entropy = (entropy(true_counts, n) + entropy(predicted_counts, n)) / 2
    nmi = 1.0
    if mean_entropy != 0:
        nmi = information / mean_entropy
        nmi = max(0.0, min(1.0, nmi))
    return {'ari': ari, 'nmi': nmi}


def silhouette_values(distances, prediction):
    n = len(distances)
    if len(prediction) != n:
        raise ValueError('There must be one cluster label per gene.')

    groups = {}
    for i in range(n):
        label = prediction[i]
        if label not in groups:
            groups[label] = []
        groups[label].append(i)
    if not 2 <= len(groups) < n:
        raise ValueError('Silhouette requires between 2 and n - 1 clusters.')

    scores = []
    for i in range(n):
        row = distances[i]
        if hasattr(row, 'tolist'):
            row = row.tolist()
        own_group = groups[prediction[i]]
        if len(own_group) == 1:
            scores.append(0.0)
            continue

        # a: mean distance to the other genes in the same cluster.
        total = 0.0
        for j in own_group:
            if j != i:
                total += row[j]
        a = total / (len(own_group) - 1)

        # b: the smallest mean distance to another cluster.
        b = float('inf')
        for label, members in groups.items():
            if label != prediction[i]:
                total = 0.0
                for j in members:
                    total += row[j]
                b = min(b, total / len(members))

        if max(a, b) == 0:
            scores.append(0.0)
        else:
            scores.append((b - a) / max(a, b))
    return scores


def silhouette_score(distances, prediction):
    scores = silhouette_values(distances, prediction)
    return sum(scores) / len(scores)
