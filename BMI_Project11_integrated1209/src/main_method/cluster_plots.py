"""Save a table and figure showing the representative trajectory of each cluster."""

from pathlib import Path

from src.input.csv_io import write_csv


def save_cluster_outputs(output_dir, names, times, gene_ids, values, labels, medoids):
    output_dir = Path(output_dir)
    assignments = []
    for i, (gene, label) in enumerate(zip(gene_ids, labels)):
        assignments.append({'gene_id': gene, 'cluster': label,
                            'is_medoid': int(i == medoids[label])})

    clusters = output_dir / 'clusters.csv'
    write_csv(clusters, assignments)
    save_cluster_profiles(output_dir, names, times, gene_ids, values, labels, medoids)
    return clusters


def save_cluster_profiles(output_dir, names, times, gene_ids, values, labels, medoids):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    output_dir = Path(output_dir)
    members = [[] for _ in medoids]
    for gene, label in enumerate(labels):
        members[label].append(gene)

    columns = min(3, len(medoids))
    panels = (len(medoids) + columns - 1) // columns
    fig, axes = plt.subplots(panels, columns, figsize=(5 * columns, 3.5 * panels),
                             sharex=True, sharey=True, squeeze=False, layout='constrained')
    profiles = []
    for cluster, medoid in enumerate(medoids):
        ax = axes.flat[cluster]
        for gene in members[cluster]:
            ax.plot(times, values[gene], color='grey', alpha=0.3, lw=0.7)
        medoid_gene = gene_ids[medoid]
        ax.plot(times, values[medoid], color='#d62728', lw=2, label=f'Medoid: {medoid_gene}')
        ax.set(title=f'Cluster {cluster} (n={len(members[cluster])})',
               xlabel='Sampling time', ylabel='Centred expression')
        ax.axhline(0, color='black', lw=0.5)
        ax.legend(fontsize='small')

        profile = {'cluster': cluster, 'n_genes': len(members[cluster]),
                   'medoid_gene_id': medoid_gene}
        profile.update(zip(names, values[medoid]))
        profiles.append(profile)

    for ax in list(axes.flat)[len(medoids):]:
        ax.set_visible(False)

    write_csv(output_dir / 'cluster_profiles.csv', profiles)
    figure_path = output_dir / 'cluster_profiles.png'
    fig.savefig(figure_path, dpi=180)
    plt.close(fig)
    return figure_path
