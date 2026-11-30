# Project 11: Member E runnable delivery

> Historical archive of the 2026-10-26 delivery. Commands and completion claims below describe that original state; retired scripts are not restored by the English translation. Current analyses are in the dated sibling directories.

This directory implements GSE3635 source checks, cleaning, unsupervised clustering, biological enrichment validation and a generic CSV CLI. See [Member_E_summary.md](Member_E_summary.md) for results and methods.

## Quick start: Windows PowerShell

Python 3.13 was tested and is recommended for this archived delivery. Data are supplied, so rerunning does not require data downloads; installing dependencies initially requires network access.

```powershell
cd D:\BMI\project11
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements-lock.txt
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
.\.venv\Scripts\python.exe main.py --input data/gse3635/gene_log10ratio_with_missing.csv --method dtw --k 6 --window 1 --output results/example_cli --seed 11
```

The example `k=6, window=1` is a demonstration. Formal settings were selected by the predefined rule in `results/biological_validation/selected_parameters.json`. CLI options can change without editing source. Use `--method euclidean` or `--method pearson` for baselines and `--scaling none` to retain amplitude. `--window` is an index radius, 10 minutes per unit here; baselines ignore it.

## Full reconstruction from original files

```powershell
# Skip downloading if the source files already exist in data.
powershell -ExecutionPolicy Bypass -File download_sources.ps1
.\.venv\Scripts\python.exe prepare_gse3635.py --archive ../GSE3635_RAW.tar
.\.venv\Scripts\python.exe analyze_real.py
.\.venv\Scripts\python.exe simulation.py --n 120 --t 25 --seed 11 --output data/simulated
.\.venv\Scripts\python.exe main.py --input data/simulated/expression.csv --method dtw --k 6 --window 2 --output results/simulation_cli --seed 11
.\.venv\Scripts\python.exe benchmark.py
.\.venv\Scripts\python.exe build_report.py
```

The raw archive is also saved at `data/gse3635/raw/GSE3635_RAW.tar`; substitute this for `--archive` if the original location is unavailable. Formal analysis uses all retained genes. An NxN float32 matrix occupies approximately 144 MiB, with additional intermediates; allow several GB of memory. Initial Numba compilation adds startup time.

## Input/output contract

CSV begins with `gene_id`, followed by numeric time-column names such as `t0,t10,t20,...`. Rows are genes and columns are time points, sorted numerically; unequal intervals are allowed and at least two distinct times are required. Exclude true_cluster and annotation columns from expression. Missing values are blank/NaN; nonnumeric text raises an error; infinity is treated as missing. Harmonize IDs with references beforehand; the CLI preserves supplied IDs without guessing aliases.

`main.py` writes assignments.csv, medoids.csv, medoid_curves.png, heatmap.png, processed_input.csv, preprocessing_audit.csv and run_config.json. Duplicate IDs use per-time-point medians. Defaults remove genes with >20% missing or fewer than two valid points, interpolate on actual times with nearest-value endpoints, and use population SD (ddof=0) for z-score; constants become zero. Z-score removes amplitude and gene mean, so it does not support claims of amplitude recovery.

To validate assignments produced by another member separately:

```powershell
.\.venv\Scripts\python.exe biological_validation.py --assignments results/biological_validation/dtw/assignments.csv --reference data/references/spellman800.csv --expression results/biological_validation/dtw/processed_input.csv --output results/revalidate
```

## Code interfaces and team integration

| File | Interface / integration role |
|---|---|
| `preprocessing.py` | `preprocess(frame, scaling, max_missing) -> clean_frame, log, audit`; shared interface with A |
| `dtw.py` | `dtw(x, y, window)`; interface with B; self-written core DP with Numba acceleration only |
| `distance_matrix.py` | `distance_matrix(X, method, window) -> D`; unifies three distances |
| `clustering.py` | `cluster(D, k, seed, n_init) -> labels, medoid_indices, objective, iterations`; interface with C |
| `main.py` | Generic entry point; imports no biological reference or simulated ground truth |
| `analyze_real.py` | Unsupervised search over 18 k/window settings, full runs of three distances, reference read only afterward |
| `biological_validation.py` | Fisher, BH, phase distributions and reference matching audit; core Member E validation |
| `simulation.py` / `benchmark.py` | Supplementary integration checks across five perturbations; to be merged with the formal A/D versions |
| `build_report.py` | Generates the result summary from saved tables rather than hand-entering statistical scores |

DTW is the square root of accumulated squared local cost, without path-length normalization, in a band of index radius w. Unequal lengths require w>=abs(n-m); a single-pair window=None is unconstrained. CSV rows share columns. Pairwise time is O(Tw), rolling-row memory O(T), and full-matrix memory O(N^2). Window 0 equals Euclidean. Pearson distance is 1-r, defined as 1 for constant/nonconstant and 0 for two constants. Multistart alternating k-medoids does not guarantee a global optimum and is not full PAM swap.

At the original delivery, member A-D source code, actual versions and member names were unavailable. These modules were independent implementations for integration. Missing fields in docs/integration_handover.md had to be supplied by members, not represented as already collected.

## Data use and interpretation limits

Original GEO and platform provenance is retained; the platform describes noncommercial distribution. yeastCC uses Artistic-2.0, and the historical CellCycle98.txt first line separately states noncommercial use. This delivery is for course research; redistribution must retain original notices and comply with applicable terms.

Real-data enrichment is supporting biological evidence for a reference set, not clustering accuracy. The 800 genes are not complete ground truth for every real cluster. Simulated ARI/NMI are separate. This small integration benchmark does not replace Member D's formal evaluation, additional generator design or scale experiments.
