import argparse
import sys
from pathlib import Path

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from benchmarks.benchmark import METRICS, summarize, write_summaries
from benchmarks.data_loader import read_csv


METHODS = ['standard', 'Diagonal', 'Time', 'Diagonal & Time', 'euclidean', 'pearson']
LABELS = ['Standard', 'Step', 'Time', 'Step + time', 'Euclidean', 'Pearson']
COLORS = ['#50545a', '#0072B2', '#D55E00', '#009E73', '#E69F00', '#332288']
MARKERS = ['o', 's', '^', 'D', 'v', 'P']
SCORE_NAMES = ['ARI', 'NMI', 'Mean silhouette']
FACTORS = ['noise_sd', 'max_shift', 'amplitude_sd', 'missing_rate', 'stretch_strength']
TITLES = ['Expression noise', 'Time shift', 'Amplitude variation',
          'Missing observations', 'Time stretching']
X_LABELS = ['Noise SD', 'Maximum shift / duration', 'Amplitude log SD',
            'Missing probability', 'Stretch strength']


def save_figure(figure, output, name):
    from matplotlib import pyplot as plt

    for extension in ['png', 'svg']:
        figure.savefig(output / (name + '.' + extension), dpi=220)
    plt.close(figure)


def level_value(row):
    return float(row['level'])


def plot_bars(summary, output, name, title, note, error_bars):
    from matplotlib import pyplot as plt

    by_method = {}
    for row in summary:
        by_method[row['method']] = row
    figure, axes = plt.subplots(1, 3, figsize=(14, 5.2))
    for metric_index, metric in enumerate(METRICS):
        ax = axes[metric_index]
        for method_index, method in enumerate(METHODS):
            row = by_method[method]
            error = row[metric + '_sd'] if error_bars else None
            ax.bar(method_index, row[metric + '_mean'], yerr=error,
                   color=COLORS[method_index], capsize=3, width=0.65)
        ax.set_xticks(range(len(METHODS)), LABELS, rotation=35, ha='right')
        ax.set_title(SCORE_NAMES[metric_index], fontsize=13)
        ax.grid(axis='y', alpha=0.22)
        ax.set_axisbelow(True)
        ax.axhline(0, color='#888888', linewidth=0.5)
        ax.margins(y=0.12)
    figure.suptitle(title, fontsize=17, y=0.99)
    figure.text(0.025, 0.018, note, fontsize=9)
    figure.tight_layout(rect=(0.01, 0.11, 0.99, 0.94), w_pad=2)
    save_figure(figure, output, name)


def plot_sweep(summary, output):
    from matplotlib import pyplot as plt

    figure, axes = plt.subplots(3, 5, figsize=(19, 11), sharey='row')
    for metric_index, metric in enumerate(METRICS):
        for factor_index, factor in enumerate(FACTORS):
            ax = axes[metric_index, factor_index]
            for method_index, method in enumerate(METHODS):
                group = []
                for row in summary:
                    if row['factor'] == factor and row['method'] == method:
                        group.append(row)
                group.sort(key=level_value)
                x, y, sd = [], [], []
                for row in group:
                    x.append(float(row['level']))
                    y.append(row[metric + '_mean'])
                    sd.append(row[metric + '_sd'])
                style = '--' if method in ['euclidean', 'pearson'] else '-'
                ax.errorbar(x, y, yerr=sd, color=COLORS[method_index],
                            marker=MARKERS[method_index], linestyle=style,
                            label=LABELS[method_index], markersize=4, capsize=2.5,
                            linewidth=1.35, elinewidth=0.75)
            if metric_index == 0:
                ax.set_title(TITLES[factor_index], fontsize=12)
            if factor_index == 0:
                ax.set_ylabel(SCORE_NAMES[metric_index], fontsize=11)
            ax.set_xlabel(X_LABELS[factor_index])
            ax.set_xticks(x)
            ax.tick_params(labelsize=9)
            ax.grid(alpha=0.22)
            ax.margins(x=0.05, y=0.12)
            ax.axhline(0, color='#888888', linewidth=0.5)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    figure.suptitle('Simulation robustness benchmark at K = ' + str(summary[0]['k']),
                   fontsize=18, y=0.99)
    figure.legend(handles, labels, loc='upper center', bbox_to_anchor=(0.5, 0.957),
                  ncol=6, frameon=False, fontsize=10)
    note = 'Points: mean +/- sample SD across data seeds. ARI/NMI use true_cluster.\n'
    note += "One perturbation changes per panel. Silhouette uses each method's own distances."
    figure.text(0.025, 0.018, note, fontsize=10)
    figure.tight_layout(rect=(0.01, 0.075, 0.99, 0.91), h_pad=2, w_pad=1.5)
    save_figure(figure, output, 'sweep_all_metrics')


def plot_results(results, output, write_tables=True):
    import matplotlib

    matplotlib.use('Agg')
    rows = read_csv(results)
    summary = summarize(rows)
    output.mkdir(parents=True, exist_ok=True)
    if write_tables:
        write_summaries(summary, output)
    for group in ('baseline', 'sweep', 'real'):
        selected = [row for row in summary if row['dataset_group'] == group]
        if not selected:
            continue
        k = str(selected[0]['k'])
        if group == 'sweep':
            plot_sweep(selected, output)
        elif group == 'baseline':
            note = 'Bars: mean +/- sample SD across data seeds. ARI/NMI use true_cluster.\n'
            note += "Silhouette uses each method's own distances."
            plot_bars(selected, output, 'baseline_all_metrics',
                      'Simulated baseline benchmark at K = ' + k, note, True)
        else:
            real = rows[0]
            for row in rows:
                if row['dataset_type'] == 'real':
                    real = row
                    break
            note = 'ARI/NMI: ' + str(real['n_scored_genes']) + ' reference-labeled genes; '
            note += 'silhouette: ' + str(real['n_genes']) + ' genes.\n'
            note += "One run per method. Silhouette uses each method's own distances."
            plot_bars(selected, output, 'real_all_metrics',
                      'Real-data benchmark at K = ' + k, note, False)
    print('done:', output)


def main():
    parser = argparse.ArgumentParser(description='Plot benchmark scores at one K value')
    parser.add_argument('--results', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    plot_results(args.results, args.output)


if __name__ == '__main__':
    main()
