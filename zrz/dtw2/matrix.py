import csv
from array import array


def read_matrix(path):
    gene_ids = []
    values = []
    with open(path, encoding='utf-8-sig', newline='') as file:
        reader = csv.reader(file)
        header = next(reader)
        times = []
        for name in header[1:]:
            times.append(float(name[1:]))    
        for row in reader:
            gene_ids.append(row[0])
            values.append([float(value) for value in row[1:]])
    return gene_ids, times, values


def write_matrix(output_path, gene_ids, distances):
    n = len(gene_ids)
    output_path.mkdir(parents=True, exist_ok=True)
    with open(output_path / 'distance_matrix.csv', 'w', newline='') as file:
        writer = csv.writer(file)
        writer.writerow(['gene_id'] + gene_ids)
        for i in range(n):
            row = [gene_ids[i]]
            for j in range(n):
                row.append(distances[i * n + j])
            writer.writerow(row)


def run(distance, input_path, output_path):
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

    write_matrix(output_path, gene_ids, distances)
    print('done:', output_path)
