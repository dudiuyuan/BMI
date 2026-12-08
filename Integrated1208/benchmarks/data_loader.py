import csv
from pathlib import Path


def read_csv(path):
    with open(path, encoding='utf-8-sig', newline='') as file:
        return list(csv.DictReader(file))


def write_csv(path, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, 'w', encoding='utf-8', newline='') as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def read_expression(path):
    gene_ids = []
    values = []
    with open(path, encoding='utf-8-sig', newline='') as file:
        reader = csv.reader(file)
        header = next(reader)
        times = []
        for name in header[1:]:
            times.append(float(name[1:]))
        for row in reader:
            if len(row) != len(header):
                raise ValueError('Each expression row must have the same number of columns')
            gene_id = row[0].strip()
            if not gene_id or gene_id in gene_ids:
                raise ValueError('Gene IDs must be nonempty and unique')
            gene_ids.append(gene_id)
            expression = []
            for value in row[1:]:
                expression.append(float(value))
            values.append(expression)
    if not gene_ids:
        raise ValueError('The expression file contains no genes')
    return gene_ids, times, values


def read_truth(path, gene_ids, real=False):
    rows = read_csv(path)
    id_column = 'ORF' if real else 'gene_id'
    label_column = 'Peak' if real else 'true_cluster'
    labels = {}
    seen = set()
    for row in rows:
        gene_id = row[id_column].strip()
        if real:
            gene_id = gene_id.upper()
        if not gene_id or gene_id in seen:
            raise ValueError('Reference gene IDs must be nonempty and unique')
        seen.add(gene_id)
        label = row[label_column].strip()
        if label.lower() in ['', 'unknown', 'na', 'n/a', 'none', 'nan']:
            if real:
                continue
            raise ValueError(f'Missing reference label: {gene_id}')
        labels[gene_id] = label
    matched_indices = []
    ordered_truth = []
    for i in range(len(gene_ids)):
        gene_id = gene_ids[i].strip()
        if real:
            gene_id = gene_id.upper()
        if gene_id in labels:
            matched_indices.append(i)
            ordered_truth.append(labels[gene_id])
        elif not real:
            raise ValueError(f'Missing reference label: {gene_id}')
    return matched_indices, ordered_truth, len(labels)


def raw_case_files(folder):
    # Accept both the current case folders and older generated datasets.
    if (folder / 'generated_raw').is_dir():
        folder = folder / 'generated_raw'
    return folder / 'expression.csv', folder / 'ground_truth.csv'


def get_simulated_datasets(data_root, groups):
    data_root = Path(data_root)
    cases = []
    if 'baseline' in groups:
        for folder in sorted((data_root / 'baseline').glob('seed*')):
            seed = int(folder.name[4:])
            expression, truth = raw_case_files(folder)
            cases.append({
                'dataset_id': f'baseline_S{seed}', 'dataset_group': 'baseline',
                'factor': '', 'level_index': '', 'level': '', 'data_seed': seed,
                'input': expression, 'truth': truth,
            })
    if 'sweep' in groups:
        sweep_root = data_root / 'sweep'
        for row in read_csv(sweep_root / 'sweep_index.csv'):
            folder = sweep_root / row['relative_dir'].replace('\\', '/')
            expression, truth = raw_case_files(folder)
            cases.append({
                'dataset_id': f"sweep_{row['factor']}_L{row['level_index']}_S{row['seed']}",
                'dataset_group': 'sweep', 'factor': row['factor'],
                'level_index': int(row['level_index']), 'level': float(row['level']),
                'data_seed': int(row['seed']),
                'input': expression, 'truth': truth,
            })
    return cases
