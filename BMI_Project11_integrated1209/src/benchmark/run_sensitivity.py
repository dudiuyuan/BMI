"""Compare DTW penalty settings on the test baseline and perturbation sweeps."""

from pathlib import Path
from statistics import mean

from src.benchmark.metrics import clustering_scores
from src.benchmark.run_benchmark import K, ROOT, TEST_DATA, collect_conditions
from src.input.csv_io import read_csv, write_csv
from src.input.preprocessing import preprocess_expression
from src.main_method import dtw
from src.main_method.k_medoids import k_medoids
from src.main_method.parameters.parameters import STEP_PENALTIES, TIME_PENALTIES


# Compute the distance matrix for one pair of DTW penalties.
def dtw_distances(values, times, config):
    def distance(first, second, sampling_times):
        return dtw.dtw_distance(first, second, sampling_times, config)

    return dtw.distance_matrix(values, times, distance)


# Compare every penalty setting on the same datasets.
def score_condition(cases):
    scores_by_setting = {}
    for step_penalty in STEP_PENALTIES:
        for time_penalty in TIME_PENALTIES:
            scores_by_setting[(step_penalty, time_penalty)] = []

    for _, folder in cases:
        # Preprocess each dataset once and match the true labels by gene ID.
        _, times, rows, _ = preprocess_expression(folder / 'expression.csv')
        values = [row[1:] for row in rows]
        true_clusters = {}
        for row in read_csv(folder / 'ground_truth.csv'):
            true_clusters[row['gene_id']] = row['true_cluster']
        truth = [true_clusters[row[0]] for row in rows]

        for setting, scores in scores_by_setting.items():
            step_penalty, time_penalty = setting
            config = dtw.Config(step_penalty=step_penalty, time_penalty=time_penalty)
            distances = dtw_distances(values, times, config)
            labels, _ = k_medoids(distances, k=K, seed=42)
            scores.append(clustering_scores(truth, labels))

    # Keep one row per setting with the mean score across data seeds.
    table = []
    for setting, scores in scores_by_setting.items():
        step_penalty, time_penalty = setting
        ari_values = [score['ari'] for score in scores]
        nmi_values = [score['nmi'] for score in scores]
        table.append({
            'step_penalty': step_penalty,
            'time_penalty': time_penalty,
            'ari_mean': mean(ari_values),
            'nmi_mean': mean(nmi_values),
        })
    return table


# Plot the mean ARI and mark the default and highest-scoring settings.
def save_heatmap(path, rows, title):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    step_penalties = list(STEP_PENALTIES)
    time_penalties = list(TIME_PENALTIES)
    ari_by_setting = {}
    for row in rows:
        setting = (row['step_penalty'], row['time_penalty'])
        ari_by_setting[setting] = row['ari_mean']

    # Step penalties are rows and time penalties are columns.
    values = []
    for step in step_penalties:
        values.append([ari_by_setting[(step, time)] for time in time_penalties])

    best_step, best_time = max(ari_by_setting, key=ari_by_setting.get)
    default_step = dtw.TUNED_CONFIG.step_penalty
    default_time = dtw.TUNED_CONFIG.time_penalty

    fig, ax = plt.subplots(figsize=(8.2, 5), layout='constrained')
    image = ax.imshow(values, cmap='viridis', vmin=-1, vmax=1, aspect='auto')
    fig.colorbar(image, ax=ax, label='Mean ARI')
    for i, row in enumerate(values):
        for j, score in enumerate(row):
            color = 'black' if score >= 0.2 else 'white'
            ax.text(j, i, f'{score:.4f}', color=color, ha='center', va='center', fontsize=9)

    # Use two outline sizes so both are visible when the settings coincide.
    outlines = [
        (default_step, default_time, 0.96, 'white', '-', 'Current default'),
        (best_step, best_time, 0.80, '#c02d25', '--', 'Highest mean ARI'),
    ]
    for step, time, width, color, style, label in outlines:
        column = time_penalties.index(time)
        row = step_penalties.index(step)
        corner = (column - width / 2, row - width / 2)
        rectangle = Rectangle(corner, width, width, fill=False, edgecolor=color,
                              linestyle=style, linewidth=2, label=label)
        ax.add_patch(rectangle)

    ax.set_xticks(range(len(time_penalties)), [f'{time:g}' for time in time_penalties])
    ax.set_yticks(range(len(step_penalties)), [f'{step:g}' for step in step_penalties])
    ax.set(xlabel='Time penalty', ylabel='Step penalty', title=title)
    legend = ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.16), ncol=2,
                       facecolor='#464646', labelcolor='white', framealpha=1)
    legend.get_frame().set_edgecolor('#464646')
    fig.savefig(path, dpi=180)
    plt.close(fig)


# Save a score table and heatmap for each experiment condition.
def run(data_root, output, groups, factor=None):
    conditions = collect_conditions(Path(data_root), groups, factor)
    output = Path(output)

    for condition, cases in conditions.items():
        data_seeds = [seed for seed, _ in cases]
        if len(data_seeds) != 5 or len(set(data_seeds)) != 5:
            raise ValueError(f'{condition} needs five distinct test data seeds')

        rows = score_condition(cases)
        if condition.name == 'baseline':
            folder = output / condition
            title = 'Baseline'
        else:
            folder = output / 'sweep' / condition
            level = condition.name.split('_', 1)[1]
            title = f'{condition.parent.name} = {level}'

        write_csv(folder / 'parameter_metrics.csv', rows)
        save_heatmap(folder / 'ari_heatmap.png', rows, title)
        print(f'{condition}: {len(cases)} test data seeds', flush=True)


if __name__ == '__main__':
    output = ROOT / 'results/benchmark/benchmark_sensitivity'
    run(TEST_DATA, output, ('baseline', 'sweep'))
