"""Render figures from the tables in biological_validation/results.

python3 -m biological_validation.plotting          # png only
python3 -m biological_validation.plotting --svg    # also write svg copies
"""

import argparse
import csv
from math import log10
from pathlib import Path
from textwrap import fill

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / 'biological_validation' / 'results'
EXPRESSION = ROOT / 'data' / 'real' / 'GSE3635' / 'expression.csv'
# Must match biological_validation/validation.py.
METHODS = {'standard': 'Standard DTW', 'euclidean': 'Euclidean', 'pearson': 'Pearson',
           'best-dtw': 'best DTW (Time)'}
N_CLUSTERS = 6
PHASE_ORDER = ['G1', 'S', 'S/G2', 'G2/M', 'M/G1']    # order through the cell cycle
SVG = False


def read_table(name):
    path = RESULTS / f'{name}.csv'
    with path.open(encoding='utf-8-sig', newline='') as file:
        return list(csv.DictReader(file))


def save_figure(fig, folder, name):
    fig.savefig(folder / f'{name}.png', dpi=180)
    if SVG:
        fig.savefig(folder / f'{name}.svg')


def plot_phi(ax, rows, terms, size, star_size):
    positions = {term: i for i, term in enumerate(terms)}
    rows = [row for row in rows if row['phi'] is not None]
    x = [positions[row['term']] for row in rows]
    y = [row['cluster'] for row in rows]
    phi = [row['phi'] for row in rows]
    points = ax.scatter(x, y, s=[abs(value) * size for value in phi], c=phi,
                        cmap='RdBu_r', vmin=-1, vmax=1, edgecolors='#777777', linewidth=.35)
    for column, cluster, row in zip(x, y, rows):
        if row['q_phi'] < .05:
            ax.text(column, cluster, '*', ha='center', va='center', fontsize=star_size)
    ax.grid(alpha=.15)
    ax.set_axisbelow(True)
    return points


def figures(tables, similarity_summary, methods, k):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    folder = RESULTS / 'figures'
    folder.mkdir(exist_ok=True)
    clusters = range(k)
    cluster_limits = (-.6, k - .4)

    for basis in ('Process_coarse', 'Phase'):
        records = tables[basis]
        terms = sorted({row['term'] for row in records})
        if basis == 'Phase':
            terms = [phase for phase in PHASE_ORDER if phase in terms]
        by_method = {method: [row for row in records if row['method'] == method]
                     for method in methods}
        fig, axes = plt.subplots(len(methods), 1, figsize=(max(11, len(terms) * .8), 9),
                                 sharex=True, layout='constrained')
        for ax, (method, label) in zip(axes, methods.items()):
            points = plot_phi(ax, by_method[method], terms, size=1250, star_size=10)
            ax.set(yticks=clusters, ylabel='Cluster', title=label,
                   xlim=(-.6, len(terms) - .4), ylim=cluster_limits[::-1])
        axes[-1].set_xticks(range(len(terms)), [fill(term, 22) for term in terms],
                            rotation=45, ha='right', fontsize=8)
        fig.suptitle(f'{basis}: cluster membership vs annotation\n'
                     'Marker area shows |phi|. * marks two-sided Fisher BH q < 0.05.', fontsize=13)
        fig.colorbar(points, ax=axes, label='Phi coefficient', shrink=.55, pad=.02)
        for value in (.1, .3, .5):
            axes[0].scatter([], [], s=value * 1250, c='none', edgecolors='gray', label=f'|phi|={value}')
        axes[0].legend(loc='upper left', bbox_to_anchor=(1.08, 1), fontsize=8)
        save_figure(fig, folder, f'{basis}_phi_balloon')
        plt.close(fig)

    # GO biological-process enrichment: one panel per method, top 3 terms per cluster.
    go = tables['GO_all']
    names = {row['term']: row['term_name'] for row in go}
    go_scale = max(1, max(-log10(max(row['q_enrichment'], 1e-300)) for row in go))
    selected_by_method = {}
    for method in methods:
        method_rows = [row for row in go if row['method'] == method]
        selected = []
        for cluster in clusters:
            hits = [row for row in method_rows if row['cluster'] == cluster
                    and row['significant_enrichment'] and row['GO_aspect'] == 'biological_process']
            hits.sort(key=lambda row: (row['q_enrichment'], row['p_enrichment']))
            selected.extend(row['term'] for row in hits[:3])
        selected_by_method[method] = list(dict.fromkeys(selected))

    heights = [max(1.5, len(selected) * .45) for selected in selected_by_method.values()]
    fig, axes = plt.subplots(len(methods), 1, figsize=(12, sum(heights) + 2),
                             height_ratios=heights, layout='constrained')
    points = None
    for ax, (method, label) in zip(axes, methods.items()):
        selected = selected_by_method[method]
        positions = {term: i for i, term in enumerate(selected)}
        rows = [row for row in go if row['method'] == method and row['term'] in positions]
        if rows:
            points = ax.scatter(
                [row['cluster'] for row in rows], [positions[row['term']] for row in rows],
                s=[row['a'] * 20 for row in rows],
                c=[-log10(max(row['q_enrichment'], 1e-300)) for row in rows],
                cmap='viridis', vmin=0, vmax=go_scale, linewidth=.8,
                edgecolors=['black' if row['significant_enrichment'] else '#bbbbbb' for row in rows],
            )
        else:
            ax.text(.5, .5, 'No significant biological-process terms', ha='center', transform=ax.transAxes)
        ax.set_xticks(clusters, [f'C{cluster}' for cluster in clusters])
        ax.set_yticks(range(len(selected)), [fill(f'{names[term]} {term}', 65) for term in selected], fontsize=8)
        ax.set(xlim=cluster_limits, ylim=(len(selected) - .65, -.65), title=label)
    axes[-1].set_xlabel('Expression cluster')
    if points is not None:
        fig.colorbar(points, ax=axes, label='-log10(enrichment BH q)', shrink=.5)
    for count in (3, 10, 20):
        axes[0].scatter([], [], s=count * 20, c='none', edgecolors='gray', label=f'{count} hits')
    axes[0].legend(fontsize=8, loc='upper left', bbox_to_anchor=(1.01, 1))
    fig.suptitle('GO biological-process enrichment per cluster (seed 42)\n'
                 'Marker area shows gene hits. Black outlines mark BH q < 0.05 and at least 3 hits.')
    save_figure(fig, folder, 'GO_BP_enrichment')
    plt.close(fig)

    scenarios = ('Process_coarse', 'GO_BP', 'common_Process_coarse', 'common_GO_BP')
    rows = {(row['annotation'], row['method']): row for row in similarity_summary}
    fig, axes = plt.subplots(2, 2, figsize=(14, 9), layout='constrained')
    positions = range(len(methods))
    for ax, scenario in zip(axes.flat, scenarios):
        data = [rows[scenario, method] for method in methods]
        ax.bar(positions, [row['ratio_mean'] for row in data],
               yerr=[row['ratio_sd'] for row in data], capsize=3, color='#4477aa')
        ax.axhline(1, color='black', linestyle='--', lw=1)
        ax.set_xticks(positions, list(methods.values()), rotation=45, ha='right', fontsize=8)
        ax.set(title=scenario, ylabel='Shared-annotation pairs / random expectation')
    seed_count = similarity_summary[0]['n_seeds']
    fig.suptitle(f'Within-cluster shared annotation across {seed_count} initialization seeds\n'
                 'Bars: mean ratio; error bars: SD across seeds; dashed line: random clustering.')
    save_figure(fig, folder, 'seed_stability')
    plt.close(fig)


def cluster_profiles(clusters, methods, k):
    """Members (grey) and medoid (red) of every seed-42 cluster, one row per method."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from data.preprocessing import preprocess_expression

    _, times, centered, _ = preprocess_expression(EXPRESSION)
    expression = {row[0]: row[1:] for row in centered}
    fig, axes = plt.subplots(len(methods), k, figsize=(3 * k, 2.6 * len(methods)),
                             sharex=True, sharey=True, squeeze=False, layout='constrained')
    for axes_row, (method, label) in zip(axes, methods.items()):
        for cluster, ax in enumerate(axes_row):
            members = [row for row in clusters if int(row[f'{method}_cluster']) == cluster]
            for row in members:
                ax.plot(times, expression[row['gene_id']], color='grey', alpha=.15, lw=.5)
            medoid = next(row['gene_id'] for row in members if row[f'{method}_is_medoid'] == '1')
            ax.plot(times, expression[medoid], color='#d62728', lw=2)
            ax.axhline(0, color='black', lw=.5)
            ax.set_title(f'C{cluster} (n={len(members)})', fontsize=9)
        axes_row[0].set_ylabel(f'{label}\ncentred expression', fontsize=9)
    for ax in axes[-1]:
        ax.set_xlabel('Time (min)')
    fig.suptitle('GSE3635 clusters (seed 42): grey = member genes, red = medoid')
    save_figure(fig, RESULTS / 'figures', 'cluster_profiles')
    plt.close(fig)


def main():
    global SVG
    parser = argparse.ArgumentParser(description='Plot the biological validation tables.')
    parser.add_argument('--svg', action='store_true', help='Also save svg copies of the figures')
    SVG = parser.parse_args().svg

    tables = {}
    enrichment = read_table('enrichment')
    for basis in ('Process_coarse', 'Phase', 'GO_all'):
        rows = [row for row in enrichment if row['annotation'] == basis]
        for row in rows:
            row['cluster'] = int(row['cluster'])
            row['phi'] = float(row['phi']) if row['phi'] else None
            row['q_phi'] = float(row['q_phi'])
            row['q_enrichment'] = float(row['q_enrichment'])
            row['p_enrichment'] = float(row['p_enrichment'])
            row['a'] = int(row['a'])
            row['significant_enrichment'] = row['significant_enrichment'] == 'True'
        tables[basis] = rows

    if {row['term'] for row in tables['Phase']}.difference(PHASE_ORDER):
        raise ValueError('Phase statistics contain labels outside PHASE_ORDER. Rerun validation.')

    similarity_summary = read_table('summary')
    for row in similarity_summary:
        row['ratio_mean'] = float(row['ratio_mean'])
        row['ratio_sd'] = float(row['ratio_sd'])
    figures(tables, similarity_summary, METHODS, N_CLUSTERS)
    cluster_profiles(read_table('clusters'), METHODS, N_CLUSTERS)
    print(f'Biological validation figures: {RESULTS / "figures"}')


if __name__ == '__main__':
    main()
