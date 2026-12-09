from src.input.csv_io import read_expression


def interpolate(times, values):
    observed = []
    for i in range(len(values)):
        if values[i] is not None:
            observed.append(i)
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
    names, times, rows = read_expression(input_path)
    centered = []
    report = {'rows_input': len(rows), 'rows_kept': 0,
              'missing_cells_input': 0, 'imputed_cells': 0}
    for gene, values in rows:
        missing = values.count(None)
        report['missing_cells_input'] += missing
        if missing == len(values) or missing / len(values) > max_missing:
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
