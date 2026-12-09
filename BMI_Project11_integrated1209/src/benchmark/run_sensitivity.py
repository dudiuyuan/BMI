"""Compare DTW penalty settings on the test baseline and perturbation sweeps."""

from pathlib import Path
from statistics import mean

from src.benchmark.metrics import clustering_scores
from src.benchmark.run_benchmark import ROOT, TEST_DATA, collect_conditions
from src.input.csv_io import read_csv, write_csv
from src.input.preprocessing import preprocess_expression
from src.main_method import dtw
from src.main_method.k_medoids import k_medoids
from src.main_method.parameters.grid import STEP_PENALTIES, TIME_PENALTIES


def dtw_distances(values, times, config):
    def distance(x, y, times):
        return dtw.dtw_distance(x, y, times, config)

    return dtw.distance_matrix(values, times, distance)


def score_condition(cases):
    scores = {}
    for step_penalty in STEP_PENALTIES:
        for time_penalty in TIME_PENALTIES:
            scores[(step_penalty, time_penalty)] = []

    for _, folder in cases:
        _, times, rows, _ = preprocess_expression(folder / 'expression.csv')
        values = [row[1:] for row in rows]
        true_clusters = {row['gene_id']: row['true_cluster']
                         for row in read_csv(folder / 'ground_truth.csv')}
        truth = [true_clusters[row[0]] for row in rows]

        for (step_penalty, time_penalty), runs in scores.items():
            config = dtw.Config(step_penalty=step_penalty, time_penalty=time_penalty)
            distances = dtw_distances(values, times, config)
            labels, _ = k_medoids(distances, k=6, seed=42)
            runs.append(clustering_scores(truth, labels))

    table = []
    for (step_penalty, time_penalty), runs in scores.items():
        table.append({
            'step_penalty': step_penalty,
            'time_penalty': time_penalty,
            'ari_mean': mean(run['ari'] for run in runs),
            'nmi_mean': mean(run['nmi'] for run in runs),
        })
    return table


def save_heatmap(path, rows, title):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    steps = list(STEP_PENALTIES)
    times = list(TIME_PENALTIES)
    scores = {(row['step_penalty'], row['time_penalty']): row['ari_mean'] for row in rows}
    values = [[scores[(step, time)] for time in times] for step in steps]
    best_step, best_time = max(scores, key=scores.get)
    default_step = dtw.TUNED_CONFIG.step_penalty
    default_time = dtw.TUNED_CONFIG.time_penalty

    fig, ax = plt.subplots(figsize=(8.2, 5), layout='constrained')
    image = ax.imshow(values, cmap='viridis', vmin=-1, vmax=1, aspect='auto')
    fig.colorbar(image, ax=ax, label='Mean ARI')
    for i, row in enumerate(values):
        for j, score in enumerate(row):
            color = 'black' if score >= 0.2 else 'white'
            ax.text(j, i, f'{score:.4f}', color=color, ha='center', va='center', fontsize=9)

    # Different sizes keep both outlines visible when the settings coincide.
    for step, time, width, color, style, label in [
        (default_step, default_time, 0.96, 'white', '-', 'Current default'),
        (best_step, best_time, 0.80, '#c02d25', '--', 'Highest mean ARI'),
    ]:
        x, y = times.index(time), steps.index(step)
        rectangle = Rectangle((x - width / 2, y - width / 2), width, width,
                              fill=False, edgecolor=color, linestyle=style,
                              linewidth=2, label=label)
        ax.add_patch(rectangle)

    ax.set_xticks(range(len(times)), [f'{time:g}' for time in times])
    ax.set_yticks(range(len(steps)), [f'{step:g}' for step in steps])
    ax.set(xlabel='Time penalty', ylabel='Step penalty', title=title)
    legend = ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.16), ncol=2,
                       facecolor='#464646', labelcolor='white', framealpha=1)
    legend.get_frame().set_edgecolor('#464646')
    fig.savefig(path, dpi=180)
    plt.close(fig)


def run(data_root, output, groups, factor=None):
    conditions = collect_conditions(Path(data_root), groups, factor)
    for condition, cases in conditions.items():
        if len(cases) != 5 or len({seed for seed, _ in cases}) != 5:
            raise ValueError(f'{condition} needs five distinct test data seeds')
        rows = score_condition(cases)
        if condition.name == 'baseline':
            folder = Path(output) / condition
            title = 'Baseline'
        else:
            folder = Path(output) / 'sweep' / condition
            level = condition.name.split('_', 1)[1]
            title = f'{condition.parent.name} = {level}'
        write_csv(folder / 'parameter_metrics.csv', rows)
        save_heatmap(folder / 'ari_heatmap.png', rows, title)
        print(f'{condition}: {len(cases)} test data seeds', flush=True)


if __name__ == '__main__':
    run(TEST_DATA, ROOT / 'results/benchmark/benchmark_sensitivity', ('baseline', 'sweep'))
