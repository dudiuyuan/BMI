"""Build data/real/GSE3635/expression.csv from the files in data/real/GSE3635/raw/.

Values are GEO's normalized log ratios from the Series Matrix. A gene is
removed if, at any time point, its spot is flagged in GEO's sample table
(Flagged? = TRUE) or its value is cut off at +2 or -2 by Rosetta Resolver.
"""

import csv
import gzip
import re
from pathlib import Path


DATA = Path(__file__).resolve().parents[2] / 'data' / 'real' / 'GSE3635'
ORF = re.compile(r'Y[A-P][LR]\d{3}[CW](-[A-Z])?')
CUTOFF = 2


def read_series_matrix(path):
    """Return time points sorted by time and a dict gene -> values."""
    with gzip.open(path, 'rt', encoding='utf-8') as file:
        rows = csv.reader(file, delimiter='\t')
        for row in rows:
            if row and row[0] == '!Sample_title':
                titles = row[1:]
            if row == ['!series_matrix_table_begin']:
                break

        next(rows)  # sample IDs
        minutes = [int(re.search(r'time point (\d+) min', title).group(1)) for title in titles]
        order = sorted(range(len(minutes)), key=lambda i: minutes[i])

        values = {}
        for row in rows:
            if row == ['!series_matrix_table_end']:
                break
            gene = row[0].strip().upper()
            if ORF.fullmatch(gene):
                values[gene] = [row[i + 1] for i in order]

    return [minutes[i] for i in order], values


def read_flagged_genes(path):
    """Return the IDs flagged (Flagged? = TRUE) in any sample table of the family SOFT file."""
    flagged = set()
    with gzip.open(path, 'rt', encoding='latin-1') as file:
        in_table = False
        for line in file:
            if line.startswith('!sample_table_begin'):
                in_table = True
                header = next(file).rstrip('\n').split('\t')
                id_col = header.index('ID_REF')
                flag_col = header.index('Flagged?')
            elif line.startswith('!sample_table_end'):
                in_table = False
            elif in_table:
                fields = line.rstrip('\n').split('\t')
                if fields[flag_col].upper() == 'TRUE':
                    flagged.add(fields[id_col].strip().upper())
    return flagged


def is_cut_off(values):
    return any(value != '' and abs(float(value)) >= CUTOFF for value in values)


def build_expression(raw_dir, output):
    minutes, values = read_series_matrix(raw_dir / 'GSE3635_series_matrix.txt.gz')

    flagged = read_flagged_genes(raw_dir / 'GSE3635_family.soft.gz') & values.keys()
    cut_off = {gene for gene in values if is_cut_off(values[gene])}
    removed = flagged | cut_off
    kept = sorted(gene for gene in values if gene not in removed)

    with open(output, 'w', encoding='utf-8', newline='') as file:
        writer = csv.writer(file)
        writer.writerow(['gene_id'] + [f't{minute}' for minute in minutes])
        for gene in kept:
            writer.writerow([gene] + values[gene])

    print(f'{len(values)} genes in the Series Matrix')
    print(f'{len(flagged)} flagged genes, {len(cut_off)} genes with values at +-{CUTOFF}, '
          f'{len(removed)} removed in total')
    print(f'{len(kept)} genes written to {output.name}')


if __name__ == '__main__':
    build_expression(DATA / 'raw', DATA / 'expression.csv')
