# Simulated data

[Project README](../../README.md) · [Results guide](../../results/README.md)

Each dataset contains 150 simulated genes, with 25 genes in each of six classes. The trajectories are early-peaking, late-peaking, oscillatory, transiently induced, transiently repressed or flat with measurement noise. They are sampled every 10 minutes from 0 to 120 minutes.

## Validation and test sets

| Directory | Data seeds | Contents and use |
| --- | --- | --- |
| [`validation dataset/`](validation%20dataset/) | 63000–63004 | Five baseline datasets for choosing DTW penalties in the [tuning notebook](../../src/main_method/parameters/tune_dtw2.ipynb). |
| [`test dataset/`](test%20dataset/) | 94000–94004 | Five baseline datasets and 100 sweep datasets for the perturbation and sensitivity benchmarks. The main program also produces a clustering output for each of these 105 datasets. |

Example test paths:

```text
test dataset/
├── baseline/seed94000/
│   ├── expression.csv
│   └── ground_truth.csv
└── sweep/
    ├── sweep_index.csv
    └── missing_rate/level3_0.4/seed94000/
        ├── expression.csv
        └── ground_truth.csv
```

| File | Purpose |
| --- | --- |
| `expression.csv` | Input for `main.py` and both benchmarks. The first column is `gene_id` and the remaining columns are `t0` through `t120`. An empty cell represents a missing observation. |
| `ground_truth.csv` | The simulated class (`true_cluster`) for each `gene_id`. The benchmarks use it to compute ARI and NMI after matching the genes retained by preprocessing. |
| `sweep_index.csv` | Lists the factor, level index, numeric level, data seed and relative directory for every sweep dataset. Both benchmarks use it to group the five datasets that belong to each level. |

## Baseline and sweep settings

The baseline uses all five perturbations. Each sweep changes only the named factor. Datasets with the same data seed reuse the same underlying random draws for the gene classes and perturbations. This allows level-by-level comparisons across the five matched seeds.

| Factor | Meaning | Baseline | Sweep levels |
| --- | --- | ---: | --- |
| `noise_sd` | Standard deviation of additive measurement noise | 0.10 | 0, 0.15, 0.30, 0.45 |
| `max_shift` | Maximum phase shift as a fraction of the sampling duration | 0.04 | 0, 0.04, 0.08, 0.12 |
| `amplitude_sd` | Standard deviation of the log-amplitude multiplier | 0.25 | 0, 0.25, 0.50, 0.80 |
| `missing_rate` | Probability of a missing expression value | 0.05 | 0, 0.10, 0.25, 0.40 |
| `stretch_strength` | Maximum fractional change in the time stretch factor | 0.15 | 0, 0.15, 0.30, 0.45 |

These are raw simulation inputs. Filtering, interpolation and centring take place in memory when the main program, tuning notebook or benchmarks run.

## Recreate the datasets

Run this command from the project root. It writes both fixed splits to this directory.

```bash
python3 -m src.input.generate_data
```

To reproduce the same folder structure elsewhere, call `build(output)` with a `Path` in Python. The seeds, templates and perturbation settings are defined in the [generator](../../src/input/generate_data.py).
