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
    """Read a gene_id,t0,t10,... CSV and represent missing entries as None."""
    rows = []
    with open(path, encoding='utf-8-sig', newline='') as file:
        reader = csv.reader(file)
        names = next(reader)[1:]
        times = [float(name[1:]) for name in names]
        for gene, *tokens in reader:
            values = []
            for token in tokens:
                if token.strip().lower() in ('', 'na', 'nan', 'null'):
                    values.append(None)
                else:
                    values.append(float(token))
            rows.append((gene.strip(), values))
    return names, times, rows
