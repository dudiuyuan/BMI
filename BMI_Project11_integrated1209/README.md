# BMI Project 11: Clustering gene expression time series

This project groups genes by the shape of their expression trajectories. The main method uses dynamic time warping (DTW) to compare trajectories and K-medoids to assign genes to clusters. The repository includes simulated benchmarks and a biological validation notebook for the yeast cell-cycle dataset GSE3635.

- [Simulated data guide](data/simulated_data/README.md)
- [Results guide](results/README.md)

## Installation

From the project root, install the dependencies. The CPU workflow was tested with Python 3.9.6. Git is required to install the pinned version of the k-Shape package.

```bash
python3 -m pip install -r requirements.txt
```

## Run the project

### Cluster one expression matrix

```bash
python3 main.py \
  --input 'data/simulated_data/test dataset/baseline/seed94000/expression.csv' \
  --output /tmp/bmi-cluster-example
```

The first CSV column is `gene_id`. The remaining columns are ordered time points such as `t0`, `t10` and `t20`. Leave a cell empty to represent a missing expression value. Preprocessing removes genes with more than 40% missing values, fills missing entries and centres each retained gene's trajectory.

The main method uses both DTW penalties, with a step penalty of 0.05 and a time penalty of 2. The default cluster count is six and the default clustering seed is 42. Use `--k` to change the cluster count and `--seed` to change K-medoids initialization.

The step penalty applies to horizontal or vertical moves in the alignment. The time penalty applies when matched observations have different sampling times. `--limit` runs the pipeline on the first specified number of retained genes for a quick check.

The output directory contains `clusters.csv`, `cluster_profiles.csv` and `cluster_profiles.png`. See the [results guide](results/README.md) for the columns and a worked example.

### Generate data and run benchmarks

Run these commands from the project root. The input CSVs are included. Run the generator when you want to recreate them.

```bash
python3 -m src.input.generate_data
NUMBA_NUM_THREADS=1 python3 -m src.benchmark.run_benchmark
python3 -m src.benchmark.run_sensitivity
```

| Entry point | Inputs | Outputs |
| --- | --- | --- |
| `generate_data` | The fixed seeds and perturbation settings in the script | Validation baselines and test baselines and sweeps under `data/simulated_data/` |
| `run_benchmark` | The fixed test set and its ground-truth labels | Mean ARI, NMI, Silhouette and runtime for seven methods in each condition |
| `run_sensitivity` | The same test set and the shared DTW penalty grid | Mean ARI and NMI for 30 settings, plus one ARI heatmap per condition |

Each test condition uses five data seeds. The benchmark scores each dataset separately before taking the mean. It matches the true labels to the genes retained by preprocessing. The simulation seed controls which dataset is generated. The clustering seed controls algorithm initialization.

The validation tuning notebook uses only the validation baselines. The main method uses the best settings among the validation runs with both penalties active. The perturbation benchmark also runs standard DTW and two ablations, each with one penalty set to zero. The test-set sensitivity run evaluates 30 pairs with both penalties active and marks the main method in each heatmap. [Validation tuning notebook](src/main_method/parameters/tune_dtw2.ipynb)

### Biological validation

Open the biological validation notebook with its kernel working directory set to `src/biological_validation/`. For example, from the project root:

```bash
cd src/biological_validation
python3 -m jupyterlab biological_validation.ipynb
```

This notebook applies `Diagonal & Time` DTW to the GSE3635 yeast cell-cycle time series. It compares `k=2–9` using the K-medoids objective and calls the main pipeline at the selected `k`. The notebook currently sets `k=4`. It then analyses Gene Ontology (GO) biological-process terms and Spellman cell-cycle phases. [Biological validation notebook](src/biological_validation/biological_validation.ipynb)

The checkout includes GSE3635, the Spellman table and a long-form GO annotation table. [GO_long.csv](data/real/Biological_validation/GO_long.csv)

Re-running the GO section requires `GO_BP_terms.csv` and `GO_BP_annotations.csv` in `data/real/Biological_validation/`. These two files are missing from the current checkout. The saved biological results can be viewed directly. [GSE3635 source](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE3635) · [Saved biological results](results/README.md#biological-validation)

## Source files and functions

### Input and simulation

| File | Functions and how they work together |
| --- | --- |
| [`src/input/csv_io.py`](src/input/csv_io.py) | `read_csv()` reads a CSV into dictionaries and `write_csv()` saves a list of dictionaries. `read_expression()` parses the time headers and converts missing entries to `None` for preprocessing. |
| [`src/input/preprocessing.py`](src/input/preprocessing.py) | `preprocess_expression()` reads the expression matrix, filters genes by missingness and centres the trajectories. It returns the time column names, sampling times, processed rows and preprocessing counts. `interpolate()` fills internal gaps by linear interpolation and uses the nearest observation at the ends. The main program, benchmarks and notebooks share this code. |
| [`src/input/generate_data.py`](src/input/generate_data.py) | `random_stream()` gives each source of variation its own reproducible random draws. `template()` defines the six underlying trajectory shapes. `generate()` applies the perturbations and returns expression rows and class labels. `write_dataset()` saves the pair of CSVs, `build_split()` creates baselines and optional sweeps, and `build()` creates both fixed splits. |

### Main clustering method

| File | Functions and how they work together |
| --- | --- |
| [`main.py`](main.py) | `main()` reads the command-line options. `run_experiment()` calls preprocessing, builds a DTW distance matrix, runs K-medoids and sends the labels and medoids to the plotting module. The biological validation notebook also calls `run_experiment()`. |
| [`src/main_method/dtw.py`](src/main_method/dtw.py) | `MODES` and `Config` specify the penalties. `dtw_distance()` uses dynamic programming to compare two trajectories and `tuned_distance()` uses the default configuration. `distance_matrix()` computes one distance per pair and fills a symmetric matrix for K-medoids. `compiled_matrix()` and `dtw_matrix()` provide a Numba-compiled way to construct the DTW matrix. |
| [`src/main_method/k_medoids.py`](src/main_method/k_medoids.py) | `assign_clusters()` assigns genes to medoids and `distance_to_members()` measures how well a candidate represents its cluster. `k_medoids()` alternates assignment and medoid updates, then keeps the run with the lowest total distance. It returns each gene's cluster label and the medoid indices. |
| [`src/main_method/cluster_plots.py`](src/main_method/cluster_plots.py) | `save_cluster_outputs()` writes the cluster assignments and calls `save_cluster_profiles()`. The latter writes the medoid trajectories and plots them over the member trajectories. |
| [`src/main_method/parameters/parameters.py`](src/main_method/parameters/parameters.py) | Defines the five step and six time penalties shared by the validation tuning notebook and the sensitivity benchmark. |
| [`src/main_method/parameters/tune_dtw2.ipynb`](src/main_method/parameters/tune_dtw2.ipynb) | `load()` preprocesses a validation dataset and aligns its labels. `plot_classes()` displays the simulated trajectories. `score()` evaluates repeated clusterings. `name()` labels settings in the results table and `best()` selects the top setting for a summary. |

### Evaluation

| File | Functions and how they work together |
| --- | --- |
| [`src/benchmark/__init__.py`](src/benchmark/__init__.py) | Marks `src.benchmark` as a Python package so its modules can be imported together. |
| [`src/benchmark/methods.py`](src/benchmark/methods.py) | `euclidean_k_medoids()` and `pearson_k_medoids()` compute their distances and call the project's K-medoids. `kshape_cluster()` standardizes the trajectories, fits the upstream CPU model five times by default and keeps the lowest finite shape-distance cost. It also computes the pairwise shape distances needed by Silhouette. |
| [`src/benchmark/metrics.py`](src/benchmark/metrics.py) | `clustering_scores()` computes ARI and NMI from the true and predicted labels. `choose_two()` counts pairs for ARI and `entropy()` supports NMI. `silhouette_values()` scores individual genes using distances and cluster labels, and `silhouette_score()` averages those scores. |
| [`src/benchmark/run_benchmark.py`](src/benchmark/run_benchmark.py) | `collect_conditions()` groups datasets by baseline or sweep level. `fit_method()` runs one of the three comparison functions or DTW with K-medoids. `score_condition()` scores all seven methods and averages over the five data seeds. `run()` saves one `metrics.csv` per condition. |
| [`src/benchmark/run_sensitivity.py`](src/benchmark/run_sensitivity.py) | Reuses `collect_conditions()` from the perturbation benchmark. `dtw_distances()` builds a matrix for one penalty pair. `score_condition()` evaluates the parameter grid and averages ARI and NMI. `save_heatmap()` plots the results and `run()` saves the CSV and heatmap. |
| [`src/biological_validation/biological_validation.ipynb`](src/biological_validation/biological_validation.ipynb) | Its local `dtw_matrix()`, `assign()` and `k_medoids()` support the elbow analysis. It calls `main.run_experiment()` for the final clusters. `ancestors()` expands GO terms through their parent relationships and `bh()` adjusts multiple-testing p-values. |

## k-Shape references

- The Datum Lab. *kshape-python*. MIT licence, pinned at commit `778e735624d15848556e4d23fe38c321d453937a`. [Source repository](https://github.com/thedatumorg/kshape-python/tree/778e735624d15848556e4d23fe38c321d453937a)
- Paparrizos, J., and Gravano, L. (2015). *k-Shape: Efficient and Accurate Clustering of Time Series*. ACM SIGMOD, pp. 1855–1870. [DOI](https://doi.org/10.1145/2723372.2737793)
- Paparrizos, J., and Gravano, L. (2017). *Fast and Accurate Time-Series Clustering*. ACM Transactions on Database Systems, 42(2), Article 8. [DOI](https://doi.org/10.1145/3044711)
