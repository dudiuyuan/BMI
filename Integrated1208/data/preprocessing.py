import argparse
import csv
from math import isfinite
from pathlib import Path


def read_expression(path):
    rows = []
    seen = set()
    with open(path, encoding='utf-8-sig', newline='') as file:
        reader = csv.reader(file)
        header = next(reader)
        if len(header) < 4 or header[0] != 'gene_id':
            raise ValueError('Expected gene_id and at least three time columns')
        names = header[1:]
        times = []
        for name in names:
            if not name.startswith('t'):
                raise ValueError('Time columns must look like t0,t10,t20')
            time = float(name[1:])
            if not isfinite(time) or (times and time <= times[-1]):
                raise ValueError('Times must be finite and strictly increasing')
            times.append(time)
        for row in reader:
            if len(row) != len(header):
                raise ValueError('An expression row has the wrong length')
            gene = row[0].strip()
            if not gene or gene in seen:
                raise ValueError('Gene IDs must be nonempty and unique')
            seen.add(gene)
            values = []
            for token in row[1:]:
                if token.strip().lower() in ['', 'na', 'nan', 'null']:
                    values.append(None)
                else:
                    value = float(token)
                    if not isfinite(value):
                        raise ValueError('Expression values must be finite')
                    values.append(value)
            rows.append((gene, values))
    return names, times, rows


def interpolate(times, values):
    observed = []
    for i in range(len(values)):
        if values[i] is not None:
            observed.append(i)
    if not observed:
        raise ValueError('Cannot fill an entirely missing row')
    result = list(values)
    first = observed[0]
    last = observed[-1]
    for i in range(first):
        result[i] = values[first]
    for i in range(last + 1, len(values)):
        result[i] = values[last]
    for left, right in zip(observed, observed[1:]):
        # Fill internal gaps using the actual sampling times.
        for i in range(left + 1, right):
            weight = (times[i] - times[left]) / (times[right] - times[left])
            result[i] = values[left] + weight * (values[right] - values[left])
    return result


def preprocess_expression(input_path, max_missing=0.4):
    """Return column names, times, centered rows and preprocessing counts."""
    if not 0 <= max_missing < 1:
        raise ValueError('max_missing must be between 0 and 1')
    names, times, rows = read_expression(input_path)
    centered = []
    report = {'rows_input': len(rows), 'rows_kept': 0,
              'missing_cells_input': 0, 'imputed_cells': 0}
    for gene, values in rows:
        missing = values.count(None)
        report['missing_cells_input'] += missing
        if missing == len(values):
            continue
        if missing / len(values) > max_missing:
            continue
        filled = interpolate(times, values)
        mean = sum(filled) / len(filled)
        row = [gene]
        for value in filled:
            row.append(value - mean)
        centered.append(row)
        report['rows_kept'] += 1
        report['imputed_cells'] += missing
    if not centered:
        raise ValueError('No genes remain after filtering')
    return names, times, centered, report


def preprocess_file(input_path, output_dir, max_missing=0.4):
    names, _, centered, report = preprocess_expression(input_path, max_missing)
    output_dir.mkdir(parents=True, exist_ok=True)
    with open(output_dir / 'centered.csv', 'w', encoding='utf-8', newline='') as file:
        writer = csv.writer(file)
        writer.writerow(['gene_id'] + names)
        writer.writerows(centered)
    return report


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--max-missing', type=float, default=0.4)
    args = parser.parse_args()
    report = preprocess_file(args.input, args.output, args.max_missing)
    print('Genes kept:', report['rows_kept'], '/', report['rows_input'])


if __name__ == '__main__':
    main()
