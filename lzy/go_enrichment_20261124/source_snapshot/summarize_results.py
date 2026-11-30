"""Summarize fixed benchmark scores and draw exportable scientific charts.

Uses Python standard library and Pillow; SVGs are editable vector figures.
"""
from __future__ import annotations

import argparse
import csv
import html
import json
import math
import statistics
from collections import Counter, defaultdict
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

METHODS = ["standard", "time", "time-dynamics", "diagonal-time-dynamics", "diagonal-time", "euclidean", "pearson"]
LABELS = {"standard": "Standard DTW", "time": "Time DTW", "time-dynamics": "Time + dynamics DTW",
          "diagonal-time-dynamics": "Window + time + dynamics", "diagonal-time": "Window + time DTW",
          "euclidean": "Euclidean", "pearson": "Pearson (1-r)"}
COLORS = {method: color for method, color in zip(METHODS, ["#50545a", "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#332288"])}
FACTORS = ["noise_sd", "max_shift", "amplitude_sd", "missing_rate", "stretch_sd"]
FACTOR_LABELS = {"noise_sd": "Noise SD", "max_shift": "Maximum shift / duration", "amplitude_sd": "Amplitude log SD",
                 "missing_rate": "Missing probability", "stretch_sd": "Stretch log SD"}
METRICS = ["ari", "nmi", "distance_seconds", "clustering_seconds"]


def read_csv(filename):
    with filename.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(filename, rows):
    if not rows:
        raise ValueError(f"No rows to write: {filename}")
    filename.parent.mkdir(parents=True, exist_ok=True)
    with filename.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def mean_sd(values):
    return statistics.mean(values), statistics.stdev(values) if len(values) > 1 else 0.0


def summarize(rows):
    groups = defaultdict(list)
    seen = set()
    for row in rows:
        identity = (row["dataset_id"], row["method"], row["task"])
        if identity in seen:
            raise ValueError(f"Duplicate result {identity}")
        seen.add(identity)
        if row["dataset_group"] == "sweep":
            key = (row["task"], row["method"], row["factor"], float(row["level"]))
            groups[key].append(row)
    summary = []
    for (task, method, factor, level), values in sorted(groups.items()):
        seeds = {int(row["data_seed"]) for row in values}
        if len(values) != 5 or seeds != set(range(3100, 3105)):
            raise ValueError(f"Incomplete five-seed condition: {(task, method, factor, level)}")
        record = dict(task=task, method=method, factor=factor, level_index=int(values[0]["level_index"]),
                      level=level, n_data_seeds=len(values), data_seeds=";".join(map(str, sorted(seeds))))
        for metric in METRICS:
            record[metric + "_mean"], record[metric + "_sd"] = mean_sd([float(row[metric]) for row in values])
        record.update(n_genes_min=min(int(row["n_genes"]) for row in values),
                      n_genes_max=max(int(row["n_genes"]) for row in values))
        summary.append(record)
    if len(summary) != 280:
        raise ValueError(f"Expected 280 complete condition summaries, found {len(summary)}")
    return summary


def paired(rows):
    sweep = [row for row in rows if row["dataset_group"] == "sweep"]
    lookup = {(row["dataset_id"], row["task"], row["method"]): row for row in sweep}
    groups, raw = defaultdict(list), []
    for row in sweep:
        if row["method"] == "standard":
            continue
        control = lookup[row["dataset_id"], row["task"], "standard"]
        record = {key: row[key] for key in ["dataset_id", "task", "method", "factor", "level", "data_seed"]}
        record.update(ari_delta=float(row["ari"])-float(control["ari"]),
                      nmi_delta=float(row["nmi"])-float(control["nmi"]))
        raw.append(record)
        groups[row["task"], row["method"], row["factor"], float(row["level"])].append(record)
    aggregate = []
    for (task, method, factor, level), values in sorted(groups.items()):
        record = dict(task=task, method=method, factor=factor, level=level, n_pairs=len(values))
        for metric in ("ari", "nmi"):
            deltas = [row[metric + "_delta"] for row in values]
            record[metric + "_delta_mean"], record[metric + "_delta_sd"] = mean_sd(deltas)
            record[metric + "_wins"] = sum(value > 1e-12 for value in deltas)
            record[metric + "_ties"] = sum(abs(value) <= 1e-12 for value in deltas)
            record[metric + "_losses"] = sum(value < -1e-12 for value in deltas)
        aggregate.append(record)
    return raw, aggregate


class Chart:
    """Draw identical geometry to a high-resolution raster and a vector SVG."""
    def __init__(self, width, height):
        self.width, self.height = width, height
        self.image = Image.new("RGB", (width, height), "white")
        self.draw = ImageDraw.Draw(self.image)
        self.svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
                    '<rect width="100%" height="100%" fill="white"/>']
        self.fonts = {}

    def font(self, size):
        if size not in self.fonts:
            for filename in ["C:/Windows/Fonts/arial.ttf", "C:/Windows/Fonts/calibri.ttf", "DejaVuSans.ttf"]:
                try:
                    self.fonts[size] = ImageFont.truetype(filename, size)
                    break
                except OSError:
                    continue
            else:
                self.fonts[size] = ImageFont.load_default()
        return self.fonts[size]

    def text(self, x, y, text, size=19, color="#222222", anchor="left"):
        label = str(text)
        font = self.font(size)
        box = self.draw.textbbox((0, 0), label, font=font)
        width = box[2] - box[0]
        xx = x - width/2 if anchor == "middle" else x-width if anchor == "right" else x
        self.draw.text((xx, y), label, font=font, fill=color)
        svg_anchor = {"middle": "middle", "right": "end", "left": "start"}[anchor]
        self.svg.append(f'<text x="{x}" y="{y+size}" font-family="Arial, sans-serif" font-size="{size}" text-anchor="{svg_anchor}" fill="{color}">{html.escape(label)}</text>')

    def line(self, points, color="#222222", width=2, dashed=False):
        points = [(float(x), float(y)) for x, y in points]
        if dashed:
            for (x1, y1), (x2, y2) in zip(points, points[1:]):
                length = math.hypot(x2-x1, y2-y1)
                for offset in range(0, int(length)+1, 15):
                    low, high = offset/max(length, 1), min(offset+8, length)/max(length, 1)
                    self.draw.line((x1+(x2-x1)*low, y1+(y2-y1)*low,
                                    x1+(x2-x1)*high, y1+(y2-y1)*high), fill=color, width=width)
        else:
            self.draw.line(points, fill=color, width=width)
        dash = ' stroke-dasharray="8,7"' if dashed else ''
        self.svg.append(f'<polyline points="{" ".join(f"{x:.2f},{y:.2f}" for x,y in points)}" fill="none" stroke="{color}" stroke-width="{width}"{dash}/>')

    def marker(self, x, y, color, shape):
        radius = 5
        if shape % 3 == 0:
            self.draw.ellipse((x-radius, y-radius, x+radius, y+radius), fill="white", outline=color, width=3)
            self.svg.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{radius}" fill="white" stroke="{color}" stroke-width="3"/>')
        elif shape % 3 == 1:
            self.draw.rectangle((x-radius, y-radius, x+radius, y+radius), fill="white", outline=color, width=3)
            self.svg.append(f'<rect x="{x-radius:.2f}" y="{y-radius:.2f}" width="10" height="10" fill="white" stroke="{color}" stroke-width="3"/>')
        else:
            points = [(x, y-radius-1), (x+radius+1, y+radius), (x-radius-1, y+radius), (x, y-radius-1)]
            self.draw.polygon(points, fill="white", outline=color, width=3)
            self.svg.append(f'<polygon points="{" ".join(f"{a:.2f},{b:.2f}" for a,b in points)}" fill="white" stroke="{color}" stroke-width="3"/>')

    def save(self, path):
        self.image.save(path.with_suffix(".png"), dpi=(220, 220))
        path.with_suffix(".svg").write_text("\n".join(self.svg + ["</svg>"]), encoding="utf-8")


def plot(summary, output, task, metric):
    selected = [row for row in summary if row["task"] == task]
    timing = metric.endswith("seconds")
    title_metric = {"ari": "Adjusted Rand index (ARI)", "nmi": "Normalized mutual information (NMI)",
                    "distance_seconds": "Distance computation time", "clustering_seconds": "Clustering computation time"}[metric]
    chart = Chart(1980, 1400)
    chart.text(55, 24, f"{title_metric} - {'phase-sensitive, K=6' if task=='phase6' else 'shape-based, K=5'}", 32)
    chart.text(55, 73, "Mean +/- sample SD across five simulated datasets per condition; fixed clustering seed=42, n_init=5", 20, "#555555")
    all_lows = [row[metric+"_mean"]-row[metric+"_sd"] for row in selected]
    all_highs = [row[metric+"_mean"]+row[metric+"_sd"] for row in selected]
    if timing:
        positive = [value for value in all_lows if value > 0]
        ymin = 10 ** math.floor(math.log10(min(positive)))
        ymax = 10 ** math.ceil(math.log10(max(all_highs)))
        if ymax <= ymin:
            ymax = ymin * 10
        y_ticks = [10**power for power in range(int(round(math.log10(ymin))), int(round(math.log10(ymax)))+1)]
    else:
        ymin, ymax = min(-0.05, min(all_lows)-0.03), max(1.05, max(all_highs)+0.03)
        ymin = math.floor(ymin*10)/10
        y_ticks = [value/5 for value in range(math.ceil(ymin*5), 6)]
    panel_w, panel_h = 940, 380
    positions = [(45, 140), (1025, 140), (45, 540), (1025, 540), (45, 940)]
    for factor, (left, top) in zip(FACTORS, positions):
        chart.text(left+65, top, FACTOR_LABELS[factor], 24)
        x0, x1, y0, y1 = left+80, left+panel_w-35, top+48, top+panel_h-62
        rows = [row for row in selected if row["factor"] == factor]
        levels = sorted({row["level"] for row in rows})
        pad = (levels[-1]-levels[0])*.045
        xmin, xmax = levels[0]-pad, levels[-1]+pad
        xx = lambda value: x0+(value-xmin)/(xmax-xmin)*(x1-x0)
        if timing:
            yy = lambda value: y1-(math.log10(max(value,ymin))-math.log10(ymin))/(math.log10(ymax)-math.log10(ymin))*(y1-y0)
        else:
            yy = lambda value: y1-(value-ymin)/(ymax-ymin)*(y1-y0)
        for tick in y_ticks:
            chart.line([(x0, yy(tick)), (x1, yy(tick))], "#e2e4e7", 1)
            chart.text(x0-12, yy(tick)-12, f"{tick:g}", 17, anchor="right")
        chart.line([(x0, y0), (x0, y1), (x1, y1)], width=2)
        for tick in levels:
            chart.line([(xx(tick), y1), (xx(tick), y1+5)], width=2)
            chart.text(xx(tick), y1+10, f"{tick:g}", 18, anchor="middle")
        chart.text(x0, y1+37, "Perturbation strength", 17, "#555555")
        for index, method in enumerate(METHODS):
            series = sorted([row for row in rows if row["method"] == method], key=lambda row: row["level"])
            color = COLORS[method]
            points = [(xx(row["level"]), yy(row[metric+"_mean"])) for row in series]
            chart.line(points, color, 3, dashed=method in ["euclidean", "pearson"])
            for row, (x,y) in zip(series, points):
                low = max(ymin, row[metric+"_mean"]-row[metric+"_sd"])
                high = min(ymax, row[metric+"_mean"]+row[metric+"_sd"])
                chart.line([(x, yy(low)), (x, yy(high))], color, 2)
                chart.line([(x-4, yy(low)), (x+4, yy(low))], color, 2)
                chart.line([(x-4, yy(high)), (x+4, yy(high))], color, 2)
                chart.marker(x, y, color, index)
    legend_x, legend_y = 1100, 963
    chart.text(legend_x, legend_y-20, "Methods", 24)
    for index, method in enumerate(METHODS):
        y = legend_y+25+index*34
        chart.line([(legend_x, y+12), (legend_x+55, y+12)], COLORS[method], 3, method in ["euclidean", "pearson"])
        chart.marker(legend_x+27, y+12, COLORS[method], index)
        chart.text(legend_x+72, y, LABELS[method], 20)
    chart.text(legend_x, 1260, "Y: seconds (log scale)" if timing else "Y: score; higher is better", 18, "#555555")
    chart.text(55, 1360, "Error bars show dataset variation, not confidence intervals. Timing excludes file I/O; identical inputs reuse measured times.", 17, "#555555")
    chart.save(output / "figures" / f"{task}_{metric}")


def report(rows, summary, paired_summary, output):
    lookup = {(row["task"], row["method"], row["factor"], row["level"]): row for row in summary}
    max_levels = {factor: max(row["level"] for row in summary if row["factor"] == factor) for factor in FACTORS}
    baseline = [row for row in rows if row["dataset_group"] == "baseline"]
    lines = ["# Project 11: first formal simulation benchmark", "",
             f"Score rows: {len(rows)}; baseline: {len(baseline)}; formal sweep: {sum(row['dataset_group']=='sweep' for row in rows)}.",
             "Uses seven final zrz distances and xqf alternating k-medoids with centered input, clustering seed=42, n_init=5, max_iter=100.",
             "ARI/NMI join retained genes by ID. +/- denotes sample SD across five data seeds, not confidence intervals.", "",
             "## Main observations", ""]
    for factor in FACTORS:
        high = max_levels[factor]
        standard = lookup['phase6', 'standard', factor, high]
        candidates = [lookup['phase6', method, factor, high] for method in METHODS]
        best = max(candidates, key=lambda row: row['ari_mean'])
        lines.append(f"Six-class task, {factor}={high:g}: standard DTW ARI={standard['ari_mean']:.3f}+/-{standard['ari_sd']:.3f}; "
                     f"highest observed mean among seven methods: {best['method']}, {best['ari_mean']:.3f}+/-{best['ari_sd']:.3f}. "
                     "This describes one condition, not general optimality or statistical significance.")
    shape_standard = lookup['shape5', 'standard', 'stretch_sd', max_levels['stretch_sd']]
    shape_modifications = [lookup['shape5', method, 'stretch_sd', max_levels['stretch_sd']] for method in METHODS[1:5]]
    shape_best_modification = max(shape_modifications, key=lambda row: row['ari_mean'])
    lines += ["", "The two label targets show different tradeoffs. At maximum stretch in the five-class shape task, "
              f"standard DTW ARI={shape_standard['ari_mean']:.3f}+/-{shape_standard['ari_sd']:.3f}; "
              f"highest mean among four modified configurations: {shape_best_modification['method']}, "
              f"{shape_best_modification['ari_mean']:.3f}+/-{shape_best_modification['ari_sd']:.3f}."
              "This is compatible with penalties preserving phase but constraining shape alignment. Scores alone do not establish an error mechanism; inspect composition tables.",
              "Pearson is more robust to large amplitude differences, consistent with amplitude-invariant correlation distance; it can also ignore biologically meaningful intensity differences."]
    for task, description in [('phase6', 'Six-class phase task (K=6)'), ('shape5', 'Five-class shape task (K=5)')]:
        lines += ["", f"## {description}: ARI at each maximum perturbation level", "",
                  "| Method | Noise 0.25 | Shift 0.16 | Amplitude logSD 0.6 | Missing 0.31 | Stretch logSD 0.4 |",
                  "| --- | ---: | ---: | ---: | ---: | ---: |"]
        for method in METHODS:
            cells = [f"{lookup[task,method,factor,max_levels[factor]]['ari_mean']:.3f} ± {lookup[task,method,factor,max_levels[factor]]['ari_sd']:.3f}" for factor in FACTORS]
            lines.append("| " + " | ".join([method, *cells]) + " |")
    lines += ["", "## Paired comparison with standard DTW", "",
              "Each difference uses the same data seed and task: method score minus standard. Individual differences: paired_runs.csv; summaries: paired_vs_standard.csv.", "",
              "| Six-class task: maximum noise 0.25 | ARI difference mean +/- SD | Wins/ties/losses across five seeds |", "| --- | ---: | ---: |"]
    for method in METHODS[1:]:
        row = next(row for row in paired_summary if row['task']=='phase6' and row['method']==method and row['factor']=='noise_sd' and row['level']==max_levels['noise_sd'])
        lines.append(f"| {method} | {row['ari_delta_mean']:.3f} ± {row['ari_delta_sd']:.3f} | {row['ari_wins']}/{row['ari_ties']}/{row['ari_losses']} |")
    lines += ["", "## Baseline: development data, reported separately", "", "Baseline participated in parameter selection and is not an independent final test. One fixed clustering seed need not equal the earlier average across 20 clustering seeds.", "",
              "| Method | Six-class ARI | Six-class NMI | Five-class ARI | Five-class NMI |", "| --- | ---: | ---: | ---: | ---: |"]
    for method in METHODS:
        pair = {row['task']: row for row in baseline if row['method']==method}
        if len(pair) == 2:
            lines.append(f"| {method} | {float(pair['phase6']['ari']):.3f} | {float(pair['phase6']['nmi']):.3f} | {float(pair['shape5']['ari']):.3f} | {float(pair['shape5']['nmi']):.3f} |")
    missing = [row for row in rows if row['dataset_group']=='sweep' and row['factor']=='missing_rate' and float(row['level'])==max_levels['missing_rate']]
    lines += ["", "## Runtime, filtering and interpretation limits", "",
              f"- Maximum missingness retains {min(int(row['n_genes']) for row in missing)}-{max(int(row['n_genes']) for row in missing)} / 150 genes. Scores use each retained set; sample changes must be considered.",
              "- Distance and clustering times are separate and plotted on logarithmic axes. Both tasks reuse one distance matrix, so their times must not be summed. Repeated base inputs retain measured time with measurement_id/cache markers; reuse is not zero algorithm runtime.",
              "- Each condition has five independent simulations but one fixed external clustering seed. Five internal starts are not five data sets. This version does not independently quantify initialization sensitivity.",
              "- The 100 directories include repeated base conditions and only 80 distinct matrices. Do not average all scores into overall accuracy or treat all 100 as independent replicates.",
              "- Parameters were selected for six-class labels; the five-class task is supplementary. It merges early/late peaks, giving broad_peak 50/150 genes before cleaning and 25 per other class.",
              "- Some modes change multiple parameters. Scores characterize complete configurations, not isolated contributions of a dynamics term or window.",
              "- The flat/noise class is a zero template plus noise, without a common dynamic shape. High noise causes true-class overlap.",
              "- Runtime is a single measurement on this machine, without claims of stable or significant fine speed differences.",
              "- No N/T scaling, real-GEO biological validation or new parameter search is performed. Real-data support and simulated ARI/NMI are separate evaluations.", "",
              "## Inspecting errors", "",
              "Inspect phase6/shape5 predictions and composition counts under ../predictions/<dataset_id>/<method>/. Check early/late merging, class splitting and flat-class contamination; equal ARI can hide different errors.", "",
              "## Key files", "", "- summary.csv: 280 conditions with means, sample SD and retained counts.",
              "- paired_runs.csv: individual paired differences from standard DTW for matched data seeds.", "- paired_vs_standard.csv: 240 condition-level paired summaries.",
              "- figures/: six PNGs with SVG counterparts, covering ARI/NMI for both tasks and six-class distance/clustering runtimes.", "",
              "Interpretation is generated from measured scores for team review. Review before formal submission and disclose AI assistance as required by the course."]
    (output / "results_interpretation.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rows = read_csv(args.results)
    summary = summarize(rows)
    pairs, paired_summary = paired(rows)
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / "figures").mkdir(exist_ok=True)
    write_csv(args.output / "summary.csv", summary)
    write_csv(args.output / "paired_runs.csv", pairs)
    write_csv(args.output / "paired_vs_standard.csv", paired_summary)
    write_csv(args.output / "baseline_scores.csv", [row for row in rows if row["dataset_group"] == "baseline"])
    for task in ['phase6', 'shape5']:
        for metric in ['ari', 'nmi']:
            plot(summary, args.output, task, metric)
    for metric in ['distance_seconds', 'clustering_seconds']:
        plot(summary, args.output, 'phase6', metric)
    report(rows, summary, paired_summary, args.output)
    (args.output / "summary_verification.json").write_text(json.dumps(dict(
        input_rows=len(rows), condition_summaries=len(summary), paired_runs=len(pairs),
        paired_condition_summaries=len(paired_summary), independent_data_seeds_per_condition=5,
        uncertainty="sample SD (ddof=1), not confidence interval", plots=6), indent=2), encoding="utf-8")
    print(json.dumps(dict(output=str(args.output), rows=len(rows), summaries=len(summary), plots=6), ensure_ascii=True))


if __name__ == '__main__':
    main()
