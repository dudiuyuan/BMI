"""Dynamic time warping on a shared sampling time grid."""

from collections import namedtuple
from math import inf, sqrt

import numpy as np
from numba import njit, prange


STEP_PENALTY = 0.05
TIME_PENALTY = 2

# Keep the main method's penalty values when using either penalty on its own.
MODES = {
    'standard': {},
    'Diagonal': {'step_penalty': STEP_PENALTY},
    'Time': {'time_penalty': TIME_PENALTY},
    'Diagonal & Time': {'step_penalty': STEP_PENALTY, 'time_penalty': TIME_PENALTY},
}


class Config:
    def __init__(self, step_penalty=0.0, time_penalty=0.0):
        self.step_penalty = step_penalty
        self.time_penalty = time_penalty


def dtw_distance(x, y, times, config):
    """Return DTW distance with the specified step and time penalties."""
    n = len(times)
    span = times[-1] - times[0]
    t = []
    for time in times:
        t.append((time - times[0]) / span)

    previous_row = [inf] * (n + 1)
    previous_row[0] = 0.0

    for i in range(1, n + 1):
        current_row = [inf] * (n + 1)

        for j in range(1, n + 1):
            time_gap = abs(t[i - 1] - t[j - 1])
            expression_cost = (x[i - 1] - y[j - 1]) ** 2
            time_cost = config.time_penalty * time_gap ** 2
            cost = expression_cost + time_cost

            diagonal = previous_row[j - 1]
            left = current_row[j - 1] + config.step_penalty
            up = previous_row[j] + config.step_penalty
            current_row[j] = cost + min(diagonal, left, up)

        previous_row = current_row

    return sqrt(previous_row[n])


TUNED_CONFIG = Config(**MODES['Diagonal & Time'])


def tuned_distance(x, y, times):
    return dtw_distance(x, y, times, TUNED_CONFIG)


def distance_matrix(values, times, distance):
    """Compute each pair once and mirror it across the diagonal."""
    n = len(values)
    distances = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            value = distance(values[i], values[j], times)
            distances[i][j] = value
            distances[j][i] = value
    return distances


# Same dtw_distance, compiled with numba; rows of the matrix run in parallel.
Penalties = namedtuple('Penalties', ['step_penalty', 'time_penalty'])
compiled_dtw = njit(dtw_distance)


@njit(parallel=True)
def compiled_matrix(values, times, penalties):
    n = len(values)
    distances = np.zeros((n, n))
    for i in prange(n):
        for j in range(i + 1, n):
            distances[i, j] = compiled_dtw(values[i], values[j], times, penalties)
    return distances + distances.T


def dtw_matrix(values, times, config):
    """All pairwise DTW distances; same result as distance_matrix with dtw_distance."""
    penalties = Penalties(float(config.step_penalty), float(config.time_penalty))
    distances = compiled_matrix(np.array(values, dtype=float), np.array(times, dtype=float), penalties)
    return distances.tolist()
