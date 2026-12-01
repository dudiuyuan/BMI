"""Clean a gene-by-time expression CSV before clustering."""

import argparse
import csv
import json
import math
import re
from pathlib import Path


TIME_RE = re.compile(r"^t(\d+(?:\.\d+)?)$")
MISSING = {"", "na", "nan", "null"}


# Read the sampling times and gene expression values from the CSV.
def read_expression(path):
    with path.open(newline="", encoding="utf-8-sig") as file:
        reader = csv.reader(file)
        header = next(reader, [])
        if len(header) < 4 or header[0] != "gene_id":
            raise ValueError("Expected gene_id followed by at least three time columns")

        names = header[1:]
        times = []
        for name in names:
            match = TIME_RE.fullmatch(name)
            if match is None:
                raise ValueError(f"Expected a time column such as t10, got {name!r}")
            time = float(match.group(1))
            if not math.isfinite(time) or (times and time <= times[-1]):
                raise ValueError("Sampling times must be finite and strictly increasing")
            times.append(time)

        seen = set()
        rows = []
        for line_number, row in enumerate(reader, 2):
            if not row:
                continue
            if len(row) != len(header):
                raise ValueError(f"Wrong number of columns on line {line_number}")
            gene_id = row[0].strip()
            if not gene_id or gene_id in seen:
                raise ValueError(f"Blank or repeated gene_id on line {line_number}")
            seen.add(gene_id)

            values = []
            for token in row[1:]:
                if token.strip().lower() in MISSING:
                    values.append(None)
                else:
                    number = float(token)
                    if not math.isfinite(number):
                        raise ValueError(f"Non-finite expression on line {line_number}")
                    values.append(number)
            rows.append((gene_id, values))
    return names, times, rows


# Count the longest run of missing points in one gene.
def longest_missing_run(values):
    longest = 0
    current = 0
    for value in values:
        if value is None:
            current += 1
            longest = max(longest, current)
        else:
            current = 0
    return longest


# Fill the gaps in a gene with at least one observed value.
def interpolate(times, values):
    observed = []
    for index, value in enumerate(values):
        if value is not None:
            observed.append(index)

    filled = list(values)
    first = observed[0]
    last = observed[-1]
    for index in range(first):
        filled[index] = filled[first]

    for left, right in zip(observed, observed[1:]):
        for index in range(left + 1, right):
            weight = (times[index] - times[left]) / (times[right] - times[left])
            filled[index] = filled[left] + weight * (filled[right] - filled[left])

    for index in range(last + 1, len(filled)):
        filled[index] = filled[last]
    return filled


# Filter genes with too much missing data and fill the remaining gaps.
def clean(rows, times, *, max_missing=0.4, max_gap=None):
    if not 0 <= max_missing < 1:
        raise ValueError("max_missing must be in [0, 1)")
    if max_gap is not None and max_gap < 0:
        raise ValueError("max_gap must be at least 0")

    processed = []
    row_log = []
    for gene_id, values in rows:
        missing = values.count(None)
        fraction = missing / len(values)
        longest_gap = longest_missing_run(values)

        imputed_cells = 0
        if missing == len(values):
            reason = "all_missing"
        elif fraction > max_missing:
            reason = "too_missing"
        elif max_gap is not None and longest_gap > max_gap:
            reason = "gap_too_long"
        else:
            reason = "kept"
            processed.append((gene_id, interpolate(times, values)))
            imputed_cells = missing

        row_log.append({
            "gene_id": gene_id,
            "missing_before": missing,
            "missing_fraction": format(fraction, ".6g"),
            "decision": reason,
            "imputed_cells": imputed_cells,
            "longest_gap": longest_gap,
        })
    return processed, row_log


# Clean the input, subtract each gene's mean, and save the results.
def preprocess_file(input_path, output_dir, *, max_missing=0.4, max_gap=None):
    names, times, rows = read_expression(input_path)
    processed, log = clean(rows, times, max_missing=max_missing, max_gap=max_gap)
    output_dir.mkdir(parents=True, exist_ok=True)
    with (output_dir / "row_log.csv").open("w", newline="", encoding="utf-8") as file:
        fields = ["gene_id", "missing_before", "missing_fraction",
                  "decision", "imputed_cells", "longest_gap"]
        writer = csv.DictWriter(file, fieldnames=fields)
        writer.writeheader()
        writer.writerows(log)
    if not processed:
        raise ValueError("No genes remain after missingness filtering")

    with (output_dir / "centered.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(["gene_id", *names])
        for gene_id, values in processed:
            mean = sum(values) / len(values)
            centered = [value - mean for value in values]
            writer.writerow([gene_id, *centered])

    report = {
        "input": str(input_path),
        "rows_input": len(rows),
        "rows_kept": len(processed),
        "rows_too_missing": sum(row["decision"] == "too_missing" for row in log),
        "rows_all_missing": sum(row["decision"] == "all_missing" for row in log),
        "rows_gap_too_long": sum(row["decision"] == "gap_too_long" for row in log),
        "missing_cells_input": sum(row["missing_before"] for row in log),
        "imputed_cells": sum(row["imputed_cells"] for row in log),
        "max_missing": max_missing,
        "max_gap": max_gap,
    }
    (output_dir / "preprocessing_log.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    return report


# Read the command-line arguments and run preprocessing.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--max-missing", type=float, default=0.4)
    parser.add_argument("--max-gap", type=int, help="Maximum consecutive missing time points.")
    args = parser.parse_args()
    report = preprocess_file(
        args.input, args.output, max_missing=args.max_missing, max_gap=args.max_gap
    )
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
