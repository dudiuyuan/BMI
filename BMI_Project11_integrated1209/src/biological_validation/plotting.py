"""Render figures from run.csv and statistical tables in results/biological_validation."""

import csv
from math import log10
from pathlib import Path
from textwrap import fill

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / 'results' / 'biological_validation'
SPELLMAN_LABELS = ROOT / 'data' / 'real' / 'Biological_validation' / 'Spellman_gene_labels.csv'


def read_table(name):
    path = RESULTS / 'tables' / f'{name}.csv'
    with path.open(encoding='utf-8-sig', newline='') as file:
        return list(csv.DictReader(file))


def save_figure(fig, folder, name):
    fig.savefig(folder / f'{name}.png', dpi=180)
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


def figures(tables, similarity_summary, methods, k, phase_labels):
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
            terms = [phase for phase in phase_labels if phase in terms]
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

        for method, label in methods.items():
            fig, ax = plt.subplots(figsize=(13, 5.4))
            points = plot_phi(ax, by_method[method], terms, size=1450, star_size=12)
            ax.set(yticks=clusters, ylabel='Expression cluster',
                   xlim=(-1, len(terms) - .3), ylim=cluster_limits[::-1])
            ax.set_xticks(range(len(terms)), [fill(term, 17) for term in terms],
                          rotation=40, ha='right', fontsize=8)
            fig.suptitle(f'{label}: {basis} association\n'
                         'Marker area shows |phi|. * marks two-sided BH q < 0.05.', fontsize=12)
            fig.subplots_adjust(left=.08, right=.89, bottom=.43, top=.83)
            fig.colorbar(points, ax=ax, label='Phi coefficient', fraction=.035, pad=.025)
            save_figure(fig, folder, f'{basis}_phi_{method}')
            plt.close(fig)

    go = tables['GO_all']
    names = {row['term']: row['term_name'] for row in go}
    go_scale = max(1, max(-log10(max(row['q_enrichment'], 1e-300)) for row in go))
    for method, label in methods.items():
        method_rows = [row for row in go if row['method'] == method]
        selected = []
        for cluster in clusters:
            hits = [row for row in method_rows if row['cluster'] == cluster
                    and row['significant_enrichment'] and row['GO_aspect'] == 'biological_process']
            hits.sort(key=lambda row: (row['q_enrichment'], row['p_enrichment']))
            selected.extend(row['term'] for row in hits[:3])
        selected = list(dict.fromkeys(selected))
        positions = {term: i for i, term in enumerate(selected)}

        fig, ax = plt.subplots(figsize=(11, max(3.2, len(selected) * .5)), layout='constrained')
        rows = [row for row in method_rows if row['term'] in positions]
        if rows:
            points = ax.scatter(
                [row['cluster'] for row in rows], [positions[row['term']] for row in rows],
                s=[row['a'] * 20 for row in rows],
                c=[-log10(max(row['q_enrichment'], 1e-300)) for row in rows],
                cmap='viridis', vmin=0, vmax=go_scale, linewidth=.8,
                edgecolors=['black' if row['significant_enrichment'] else '#bbbbbb' for row in rows],
            )
            fig.colorbar(points, ax=ax, label='-log10(enrichment BH q)')
        else:
            ax.text(.5, .5, 'No significant biological-process terms', ha='center', transform=ax.transAxes)
        ax.set_xticks(clusters, [f'C{cluster}' for cluster in clusters])
        ax.set_yticks(range(len(selected)), [fill(f'{names[term]} {term}', 65) for term in selected], fontsize=8)
        ax.set(xlim=cluster_limits, ylim=(len(selected) - .65, -.65), xlabel='Expression cluster',
               title=f'{label}: GO biological-process enrichment\n'
                     'Marker area shows gene hits. Black outlines mark BH q < 0.05 and at least 3 hits.')
        for count in (3, 10, 20):
            ax.scatter([], [], s=count * 20, c='none', edgecolors='gray', label=f'{count} hits')
        ax.legend(fontsize=8, loc='upper left', bbox_to_anchor=(1.03, 1))
        save_figure(fig, folder, f'GO_BP_{method}')
        plt.close(fig)

    scenarios = ('Process_coarse', 'GO_BP', 'common_Process_coarse', 'common_GO_BP')
    rows = {(row['scenario'], row['method']): row for row in similarity_summary}
    fig, axes = plt.subplots(2, 2, figsize=(14, 9), layout='constrained')
    positions = range(len(methods))
    for ax, scenario in zip(axes.flat, scenarios):
        data = [rows[scenario, method] for method in methods]
        ax.bar(positions, [row['ratio_mean'] for row in data],
               yerr=[row['ratio_sd'] for row in data], capsize=3, color='#4477aa')
        ax.axhline(1, color='black', linestyle='--', lw=1)
        ax.set_xticks(positions, list(methods.values()), rotation=45, ha='right', fontsize=8)
        ax.set(title=scenario, ylabel='S / expected random S')
    seed_count = similarity_summary[0]['n_seeds']
    fig.suptitle(f'Within-cluster shared annotation across {seed_count} initialization seeds\n'
                 'Error bars show the sample SD across seeds.')
    save_figure(fig, folder, 'seed_stability')
    plt.close(fig)


def main():
    with (RESULTS / 'run.csv').open(encoding='utf-8-sig', newline='') as file:
        run = list(csv.DictReader(file))
    cluster_counts = {int(row['k']) for row in run}
    if len(cluster_counts) != 1:
        raise ValueError('run.csv must record the same cluster count for every method')
    k = cluster_counts.pop()
    with SPELLMAN_LABELS.open(encoding='utf-8-sig', newline='') as file:
        phase_labels = sorted({row['Peak'].strip() for row in csv.DictReader(file)} - {''})
    labels = {'standard': 'Standard DTW', 'euclidean': 'Euclidean', 'pearson': 'Pearson',
              'best-dtw': 'best DTW'}
    methods = {row['method']: labels.get(row['method'], row['mode'] or row['method']) for row in run}

    tables = {}
    for basis in ('Process_coarse', 'Phase', 'GO_all'):
        rows = read_table(f'{basis}_all_tests')
        for row in rows:
            row['cluster'] = int(row['cluster'])
            row['phi'] = float(row['phi']) if row['phi'] else None
            row['q_phi'] = float(row['q_phi'])
            row['q_enrichment'] = float(row['q_enrichment'])
            row['p_enrichment'] = float(row['p_enrichment'])
            row['a'] = int(row['a'])
            row['significant_enrichment'] = row['significant_enrichment'] == 'True'
        tables[basis] = rows

    if {row['term'] for row in tables['Phase']}.difference(phase_labels):
        raise ValueError('Phase statistics contain labels missing from Spellman_gene_labels.csv. Rerun validation.')

    similarity_summary = read_table('similarity_seed_summary')
    for row in similarity_summary:
        row['ratio_mean'] = float(row['ratio_mean'])
        row['ratio_sd'] = float(row['ratio_sd'])
    figures(tables, similarity_summary, methods, k, phase_labels)
    print(f'Biological validation figures: {RESULTS / "figures"}')


if __name__ == '__main__':
    main()
