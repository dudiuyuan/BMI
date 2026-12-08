"""Plot saved clusters, medoid profiles and the effect of k."""

from pathlib import Path

from benchmarks.data_loader import read_csv, write_csv
from data.preprocessing import preprocess_expression


def plot_clusters(input_path, run_dir):
    """Export medoid trajectories and plot members of each saved cluster."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    run_dir = Path(run_dir)
    names, times, rows, _ = preprocess_expression(input_path)
    expression = {row[0]: row[1:] for row in rows}
    assignments = read_csv(run_dir / "clusters.csv")
    clusters = sorted({int(row["cluster"]) for row in assignments})
    columns = min(3, len(clusters))
    panels = (len(clusters) + columns - 1) // columns
    fig, axes = plt.subplots(panels, columns, figsize=(5 * columns, 3.5 * panels),
                             sharex=True, sharey=True, squeeze=False, layout="constrained")
    profiles = []
    for cluster, ax in zip(clusters, axes.flat):
        members = [row for row in assignments if int(row["cluster"]) == cluster]
        for row in members:
            ax.plot(times, expression[row["gene_id"]], color="grey", alpha=0.3, lw=0.7)
        medoid = next(row["gene_id"] for row in members if row["is_medoid"] == "1")
        ax.plot(times, expression[medoid], color="#d62728", lw=2, label=f"Medoid: {medoid}")
        ax.set(title=f"Cluster {cluster} (n={len(members)})",
               xlabel="Sampling time", ylabel="Centred expression")
        ax.axhline(0, color="black", lw=0.5)
        ax.legend(fontsize="small")
        profiles.append({"cluster": cluster, "n_genes": len(members), "medoid_gene_id": medoid,
                         **dict(zip(names, expression[medoid]))})
    for ax in list(axes.flat)[len(clusters):]:
        ax.set_visible(False)
    fig.suptitle(Path(input_path).stem)
    write_csv(run_dir / "cluster_profiles.csv", profiles)
    result = run_dir / "cluster_profiles.png"
    fig.savefig(result, dpi=180)
    plt.close(fig)
    return result


def plot_medoid_profiles(expression, time_points, medoids, gene_ids=None):
    """Plot the medoid rows of expression, ordered like the DTW matrix."""
    import matplotlib.pyplot as plt

    if len(medoids) == 0 or len(time_points) == 0:
        raise ValueError("Medoids and sampling times are required.")
    if gene_ids is not None and len(gene_ids) != len(expression):
        raise ValueError("There must be one gene ID per expression row.")
    for gene in medoids:
        if not 0 <= gene < len(expression):
            raise ValueError("Each medoid must index a row of the expression matrix.")
        if len(expression[gene]) != len(time_points):
            raise ValueError("Each profile needs one expression value per time point.")

    fig, ax = plt.subplots(figsize=(8, 4), layout="constrained")
    for cluster, gene in enumerate(medoids):
        label = f"Cluster {cluster}"
        if gene_ids is not None:
            label += f" ({gene_ids[gene]})"
        ax.plot(time_points, expression[gene], marker="o", label=label)
    ax.set_xlabel("Sampling time")
    ax.set_ylabel("Expression")
    ax.set_title("Medoid profiles")
    ax.legend()
    return fig


def plot_k_sensitivity(scores, fixed_k=5):
    """Plot the silhouette scores against k."""
    import matplotlib.pyplot as plt

    if not scores:
        raise ValueError("At least one silhouette score is required.")
    k_values = sorted(scores)
    fig, ax = plt.subplots(figsize=(6, 4), layout="constrained")
    ax.plot(k_values, [scores[k] for k in k_values], marker="o")
    if fixed_k in scores:
        ax.axvline(fixed_k, linestyle="--", color="grey", label=f"Reference k={fixed_k}")
        ax.legend()
    ax.set_xticks(k_values)
    ax.set_xlabel("Number of clusters (k)")
    ax.set_ylabel("Mean silhouette score")
    ax.set_title("Sensitivity to the number of clusters")
    return fig
