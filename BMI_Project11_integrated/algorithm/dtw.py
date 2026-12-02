import argparse
import csv
import json
from array import array
from dataclasses import asdict, dataclass
from math import inf, sqrt
from pathlib import Path


MODES = {
    'standard': {},
    'Diagonal': {'step_penalty': 0.1},
    'Time': {'time_penalty': 5},
    'Diagonal & Time': {'step_penalty': 0.05, 'time_penalty': 2},
}


@dataclass
class Config:
    step_penalty: float = 0.0    
    time_penalty: float = 0.0    


def dtw_distance(x, y, times, config):
    n = len(times)

    # rescale time to [0, 1]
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


def read_matrix(path):
    gene_ids = []
    values = []
    with open(path, encoding='utf-8-sig', newline='') as file:
        reader = csv.reader(file)
        header = next(reader)
        times = []
        for name in header[1:]:
            times.append(float(name[1:]))    # 't10' -> 10.0
        for row in reader:
            gene_ids.append(row[0])
            values.append([float(value) for value in row[1:]])
    return gene_ids, times, values


def get_args(with_mode=False):
    parser = argparse.ArgumentParser()
    if with_mode:
        parser.add_argument('--mode', choices=list(MODES), required=True)
    parser.add_argument('--input', type=Path, required=True, help='CSV: gene_id,t0,t10,...')
    parser.add_argument('--output', type=Path, required=True, help='output folder')
    return parser.parse_args()


def run(method, distance, input_path, output_path, info=None):
    gene_ids, times, values = read_matrix(input_path)
    n = len(gene_ids)


    distances = array('d', [0.0]) * (n * n)
    for i in range(n):
        for j in range(i + 1, n):
            value = distance(values[i], values[j], times)
            distances[i * n + j] = value
            distances[j * n + i] = value   
        if i % 500 == 0:
            print(f'row {i + 1}/{n}')

    output_path.mkdir(parents=True, exist_ok=True)
    with open(output_path / 'distance_matrix.csv', 'w', newline='') as file:
        writer = csv.writer(file)
        writer.writerow(['gene_id'] + gene_ids)
        for i in range(n):
            row = [gene_ids[i]]
            for j in range(n):
                row.append(distances[i * n + j])
            writer.writerow(row)

   
    record = {'method': method}
    if info is not None:
        record.update(info)
    record['input'] = str(input_path)
    record['genes'] = n
    record['timepoints'] = times
    with open(output_path / 'run.json', 'w', encoding='utf-8') as file:
        json.dump(record, file, indent=2, ensure_ascii=False)
    print('done:', output_path)


def main():
    args = get_args(with_mode=True)
    config = Config(**MODES[args.mode])

    def distance(x, y, times):
        return dtw_distance(x, y, times, config)

    run('dtw', distance, args.input, args.output, {'mode': args.mode, 'params': asdict(config)})


if __name__ == '__main__':
    main()
