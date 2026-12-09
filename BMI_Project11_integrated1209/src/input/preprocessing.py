from src.input.csv_io import read_expression


def interpolate(times, values):
    observed = [i for i in range(len(values)) if values[i] is not None]
    result = values.copy()
    first, last = observed[0], observed[-1]

    # Fill missing values at the boundaries
    for i in range(first):
        result[i] = values[first]
    for i in range(last + 1, len(values)):
        result[i] = values[last]

    # Linear interpolation between observed points
    for left, right in zip(observed, observed[1:]):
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

        # Filter genes with too many missing values
        if missing == len(values) or missing / len(values) > max_missing:
            continue

        filled = interpolate(times, values)

        # Mean centering
        mean = sum(filled) / len(filled)
        centered.append([gene] + [x - mean for x in filled])
        report['rows_kept'] += 1
        report['imputed_cells'] += missing


    return names, times, centered, report
