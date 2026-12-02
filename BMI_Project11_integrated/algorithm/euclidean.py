import argparse
from math import fsum, sqrt
from pathlib import Path

from .input_matrix import run


def euclidean_distance(x, y, times):
    squares = []
    for a, b in zip(x, y):
        squares.append((a - b) ** 2)
    return sqrt(fsum(squares))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=Path, required=True, help='CSV: gene_id,t0,t10,...')
    parser.add_argument('--output', type=Path, required=True, help='output folder')
    args = parser.parse_args()
    run(euclidean_distance, args.input, args.output)


if __name__ == '__main__':
    main()
