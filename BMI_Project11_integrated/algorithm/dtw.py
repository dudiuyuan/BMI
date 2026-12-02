import argparse
from math import inf, sqrt
from pathlib import Path

from .input_matrix import read_matrix, run


MODES = {
    'standard': {},
    'Diagonal': {'step_penalty': 0.1},
    'Time': {'time_penalty': 5},
    'Diagonal & Time': {'step_penalty': 0.05, 'time_penalty': 2},
}


class Config:
    def __init__(self, step_penalty=0.0, time_penalty=0.0):
        self.step_penalty = step_penalty
        self.time_penalty = time_penalty


def dtw_distance(x, y, times, config):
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


def get_args():
    parser = argparse.ArgumentParser()
    parser.add_argument('--mode', choices=list(MODES), required=True)
    parser.add_argument('--input', type=Path, required=True, help='CSV: gene_id,t0,t10,...')
    parser.add_argument('--output', type=Path, required=True, help='output folder')
    return parser.parse_args()


def main():
    args = get_args()
    config = Config(**MODES[args.mode])

    def distance(x, y, times):
        return dtw_distance(x, y, times, config)

    run(distance, args.input, args.output)


if __name__ == '__main__':
    main()
