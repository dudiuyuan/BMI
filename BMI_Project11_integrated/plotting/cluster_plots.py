"""Plot medoid profiles and the effect of k."""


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
