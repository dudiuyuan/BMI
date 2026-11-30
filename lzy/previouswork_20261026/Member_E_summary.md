# Project 11: Member E delivery summary

> Historical archive of the 2026-10-26 delivery. Commands and completion claims below describe that original state; retired scripts are not restored by the English translation. Current analyses are in the dated sibling directories.

Delivery date: 2026-10-26. Subject: GSE3635, using all genes retained after cleaning. Original project location: `D:\BMI\project11`.

## 1. Delivery outcome

Completed official metadata/time checks, raw GPR retention, GPL1914 mapping, common preprocessing, three distances with the same k-medoids optimizer, medoid/heatmap plots, Spellman 800 membership/phase validation, a generic CLI and isolated-environment acceptance checks.

The primary analysis retained **6,136 genes x 13 time points**. Unsupervised selection chose **k=3, DTW window=2**, allowing matched sampling points up to 20 minutes apart, with seed=11. **784/800** reference genes matched, representing **12.78%** of the input background. Clusters enriched for known periodic genes at BH q<0.05: **[1]**.

These are **supporting biological results for real data**, not real-data clustering accuracy. Simulated ARI/NMI are reported separately; real enrichment does not replace the simulated benchmark.

## 2. Sources and measurement meaning

- [GEO GSE3635](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE3635): 13 points every 10 min from 0 to 120 min after alpha-factor synchronization. GEO explicitly states no replicates. Platform: [GPL1914](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL1914).
- Cy5 labels synchronized time-point samples; Cy3 labels an asynchronous reference culture. These are two-channel DNA/cDNA microarrays, not RNA-seq.
- [GSM81064 processing description](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM81064): Rosetta Resolver normalized log ratio. Comparing VALUE with log10(Ratio) across samples gives maximum residual `2.61e-08`, supporting the base-10 interpretation. Raw GPR Log Ratio is not substituted for GEO VALUE.
- Maximum VALUE discrepancy between the GEO series matrix and independent SOFT sample tables is `0.0`. Analysis uses submitted normalized VALUE and does not claim to reproduce proprietary Rosetta Resolver normalization from raw data.
- The original download date of user-supplied GSE3635_RAW.tar is unknown. Supplementary sources were downloaded on 2026-10-26; sizes and SHA256 are in `data/gse3635/source_manifest.json`.

Raw GPR contains 91,728 spot records. Raw spot Flags and submitted GEO Flagged? are different processing layers, retained in raw_gpr_qc.csv and geo_quality_flags.csv. This analysis masks normalized values using GEO Flagged?, without reapplying unvalidated raw-GPR thresholds.

### Time points and sample order

| sample_id | time_minutes | source_scan_date |
| --- | --- | --- |
| GSM81064 | 0 | 2001-05-03 |
| GSM81065 | 10 | 2001-05-03 |
| GSM81066 | 20 | 2001-05-03 |
| GSM81067 | 30 | 2001-05-03 |
| GSM81068 | 40 | 2001-04-11 |
| GSM81069 | 50 | 2001-04-11 |
| GSM81070 | 60 | 2001-04-11 |
| GSM81071 | 70 | 2001-04-11 |
| GSM81072 | 80 | 2001-04-11 |
| GSM81073 | 90 | 2001-04-11 |
| GSM81074 | 100 | 2001-04-11 |
| GSM81075 | 110 | 2001-04-11 |
| GSM81076 | 120 | 2001-04-11 |

Scan dates in sample titles split 0-30 min and 40-120 min into two groups, suggesting possible technical batch/time confounding. Dates alone do not establish a batch effect, and without replicates the confounded batch should not simply be regressed out.

## 3. Cleaning and ID provenance

GEO has 6228 probe/summary-ID rows. GPL1914 ID-to-ORF mapping excludes 14 controls or invalid ORFs, giving 6214 unique genes. No duplicated mapped genes occur here; the generic duplicate/multiprobe rule remains a per-time-point median. Historical ORF, Gene and SGDID fields are retained without speculative old-to-current alias mapping.

Mask 1282 values with GEO Flagged?=TRUE. The table also has 172 original missing values, potentially overlapping flags, so counts are not simply additive. Remove genes with >20% missing or fewer than 2 valid points: 78 removed, 6136 retained. Interpolate 864 missing retained-gene values on actual minutes, using nearest observations at endpoints. Retention/removal is recorded in gene_filter_audit.csv.

Both expression_log10ratio.csv and expression_zscore.csv are supplied. Primary analysis uses gene-wise z-score to compare trajectory shape. It removes gene mean/amplitude and can amplify low-amplitude noise, so the result does not support absolute-expression or accurate amplitude-recovery claims. --scaling none provides amplitude-preserving comparison. Simulated and real inputs share preprocessing.py.

## 4. Algorithms and parameter selection

Self-written DTW DP uses squared local differences and the minimum accumulated up/left/diagonal cost, square-rooted at the endpoint without path-length normalization. Numba compiles it only. The index band is abs(i-j)<=w; w=0 equals Euclidean. Pearson distance is 1-r, defined as 1 for constant/nonconstant and 0 for two constants. K-medoids alternates assignment and within-cluster updates from 5 fixed-seed-derived starts for up to 100 iterations, without global-optimum guarantees.

Evaluate 18 combinations: window in {0,1,2}, k in {3,4,5,6,7,8}, using all 6136 genes. Compute silhouette on 800 genes sampled with seed=11. Require each cluster to contain at least ceil(1% of input), minimum 5; maximize score, breaking ties by smaller window then k. Score-sample IDs are in selection_score_genes.csv. **Tuning does not read Spellman membership, phase or enrichment scores.**

| window | k | silhouette | minimum_cluster_size |
| --- | --- | --- | --- |
| 0 | 3 | 0.1264 | 1786 |
| 0 | 4 | 0.1199 | 1178 |
| 0 | 5 | 0.09719 | 648 |
| 0 | 6 | 0.08709 | 677 |
| 0 | 7 | 0.08685 | 674 |
| 0 | 8 | 0.08076 | 419 |
| 1 | 3 | 0.1304 | 1401 |
| 1 | 4 | 0.1193 | 1185 |
| 1 | 5 | 0.09243 | 965 |
| 1 | 6 | 0.09558 | 669 |
| 1 | 7 | 0.07518 | 698 |
| 1 | 8 | 0.0794 | 502 |
| 2 | 3 | 0.1314 | 1613 |
| 2 | 4 | 0.0983 | 1140 |
| 2 | 5 | 0.09116 | 940 |
| 2 | 6 | 0.08555 | 552 |
| 2 | 7 | 0.08665 | 345 |
| 2 | 8 | 0.08541 | 349 |

Selected sampled silhouette=0.1314 indicates weak separation. Windows change distance geometry, so cross-window silhouette is a descriptive heuristic, not proof of biological optimality. The limited k range and k=3 do not establish three true phases. Window 2 retains limited time elasticity without removing synchronization error or technical confounding.

The three distances use the same input, scaling, k, seed and optimizer:

| method | k | window | enriched_clusters | distance_seconds | total_seconds |
| --- | --- | --- | --- | --- | --- |
| dtw | 3 | 2 | 1 | 20.2 | 24.05 |
| euclidean | 3 | 2 | 2 | 0.5802 | 5.089 |
| pearson | 3 | 2 | 0 | 0.4234 | 4.531 |

Timings are measured on this machine and affected by compilation, parallel processes and system load; they are not a controlled performance comparison. Member D should conduct formal efficiency experiments. Each method directory contains all assignments, actual medoids, full heatmap and configuration.

![DTW medoids](../results/biological_validation/dtw/medoid_curves.png)

![DTW heatmap](../results/biological_validation/dtw/heatmap.png)

Each trajectory panel displays at most 100 evenly selected gene curves and the actual medoid in red. Heatmaps show all genes. The 99th percentile of absolute values clips display colors only and does not change clustering values.

## 5. Spellman reference and statistical validation

The reference comes from vignettes/orf800.txt and CellCycle98.txt in official [Bioconductor yeastCC](https://bioconductor.org/packages/3.22/data/experiment/html/yeastCC.html) v1.50.0. Originals are retained; orf800.Rd traces the list to Spellman's CellCycle98.xls. It is a post-clustering reference, not training labels.

Parsing confirms 800 unique ORFs. YEL077C has a blank original ORF cell, but matching YPD and SGD cells both contain YEL077C and it occurs in orf800, so that consistent ID is restored. spellman800.csv records this mapping_rule. Untraceable historical aliases are not guessed.

Matches are 793/800 before cleaning and 784/800 afterward, coverage 98.00%; unmatched genes are in reference_not_in_input.csv. The enrichment background is **all genes actually clustered**, N=6136 with K=784 reference hits, not the full yeast genome or just the 800 genes.

For cluster size n and a hits, the 2x2 table is [[a,n-a],[K-a,N-n-K+a]]. Use one-sided Fisher exact for enrichment, followed by BH across all clusters of that method. Save raw p, q, fold enrichment, odds ratio and all contingency counts.

| cluster_id | cluster_size | known_count | known_fraction | fold_enrichment | p_value | q_value_bh |
| --- | --- | --- | --- | --- | --- | --- |
| 0 | 2374 | 184 | 0.07751 | 0.6066 | 1 | 1 |
| 1 | 1613 | 305 | 0.1891 | 1.48 | 7.181e-17 | 2.154e-16 |
| 2 | 2149 | 295 | 0.1373 | 1.074 | 0.05563 | 0.08344 |

q<0.05 indicates reference-set enrichment relative to the input background, not clustering accuracy. Genes outside Spellman are not proven nonperiodic. Sampling assumptions apply at gene-set level and coexpressed genes are dependent, so p/q are exploratory support. Corrections are per method, with no claimed global cross-method FDR.

## 6. Phase validation and observed peak times

Retain the original five labels: G1=300, S=71, S/G2=121, G2/M=195, M/G1=113, **without replacing them with four G1/S/G2/M classes**. Labels come from historical CellCycle98 Peak; its numeric Phase and phase order are not GSE3635 minutes.

Phase enrichment uses the 784 input genes with Spellman phase labels. All cluster x phase tests form one BH family, keeping periodic-gene enrichment distinct from overrepresentation of a particular phase. Significant results:

| cluster_id | phase | phase_hits | fraction_among_matched | q_value_bh |
| --- | --- | --- | --- | --- |
| 0 | G2/M | 99 | 0.538 | 1.437e-22 |
| 0 | M/G1 | 49 | 0.2663 | 2.534e-07 |
| 1 | S | 44 | 0.1443 | 9.634e-05 |
| 1 | S/G2 | 73 | 0.2393 | 1.081e-07 |
| 2 | G1 | 171 | 0.5797 | 5.812e-19 |

![Phase distribution](../results/biological_validation/dtw/phase_distribution.png)

peak_times.csv lists the time of each gene's global maximum in this series, taking the earliest tie. This is descriptive and may depend on imputation; it is not each cycle's true peak and does not identify, for example, 30 min automatically as S phase. DTW permits time warping, so mixed phases within clusters are possible and should be reported.

## 7. Optional mechanistic context

[Pramila et al. (2002)](https://pmc.ncbi.nlm.nih.gov/articles/PMC187489/) provides experimental context for Mcm1 and Yox1/Yhp1 in ECB and M/G1 transcriptional regulation. Here we show cluster membership and observed peaks only. Coclustering, correlation and peak order do not establish regulatory causality, and cited mechanisms do not mean clustering reproduced the experiments.

| gene_id | symbol | cluster_id | phase | observed_peak_time |
| --- | --- | --- | --- | --- |
| YAL040C | CLN3 | 2 | G2/M | t0 |
| YBL023C | MCM2 | 0 | G2/M | t10 |
| YBR202W | CDC47 | 0 | G2/M | t10 |
| YDR451C | YHP1 (SGD) | 1 | S | t40 |
| YEL032W | MCM3 | 2 | M/G1 | t10 |
| YER111C | SWI4 | 2 | M/G1 | t10 |
| YGL201C | MCM6 | 0 | G2/M | t10 |
| YJL194W | CDC6 | 0 | M/G1 | t70 |
| YLR274W | CDC46 | 0 | M/G1 | t10 |
| YML027W | YOX1 | 1 | G1 | t10 |
| YMR043W | MCM1 | 0 | nan | t90 |
| YPR019W | CDC54 | 0 | G2/M | t10 |

Some historical platform symbols differ from modern names; the table primarily retains downloaded symbols. YDR451C has blank platform Gene; YHP1 is separately confirmed and marked using the [SGD YDR451C entry](https://wiki.yeastgenome.org/index.php/YDR451C). This name does not change clustering or reference matching. mechanism_examples.csv retains the full traceable examples.

## 8. Supplementary simulated integration checks

Six classes: early peak, late peak, oscillation, transient increase, transient decrease and approximately flat noise; N=120, T=25, seeds=101,102,103. Vary noise, shift, amplitude, missing and stretch separately at three levels, keeping other defaults fixed. There are 216 method runs including unscaled amplitude comparisons. Full settings are in results/benchmarks/experiment_config.json. Report means/sample SD of ARI, NMI and runtime.

Default noise=0.1 is overridden by 0/0.15/0.4 in the noise sweep. Peaks use exp(-((u-c)/s)^2): early/late c=0.2/0.8, s=0.12; transient c=0.5, s=0.08 with opposite signs; oscillation sin(4*pi*u); flat template 0. Shift is uniform with endpoint clipping; amplitude is lognormal; stretch is monotone u**exp(U(-stretch,stretch)); missingness is independent. Truth is saved separately and not passed to clustering.

The truth is **phase-sensitive**. Early and late peaks have the same shifted shape, so DTW may consider them similar and reduce ARI; this does not automatically indicate a DP bug. DTW is not assumed superior to baselines. Example phase-perturbation results:

| condition | method | window | mean | std |
| --- | --- | --- | --- | --- |
| shift=0 | dtw | 2 | 0.8246 | 0.1098 |
| shift=0 | dtw | 24 | 0.6981 | 0.09494 |
| shift=0 | euclidean | 0 | 0.7368 | 0.04139 |
| shift=0 | pearson | 0 | 0.7378 | 0.03966 |
| shift=0.2 | dtw | 2 | 0.4062 | 0.06263 |
| shift=0.2 | dtw | 24 | 0.4898 | 0.05628 |
| shift=0.2 | euclidean | 0 | 0.2418 | 0.03746 |
| shift=0.2 | pearson | 0 | 0.2329 | 0.02537 |

![Supplementary benchmark](../results/benchmarks/benchmark_ari.png)

This is Member E's limited acceptance-check simulation, not the full A/D research benchmark, independent tuning, shape-based comparison or scale study. Merge with the formal team versions. Real enrichment cannot replace these experiments.

## 9. Acceptance checks and reproduction

Environment: Python 3.13.14 on Windows, a fresh .venv installed from requirements.txt with exact versions in requirements-lock.txt. Tests cover hand-computed/boundary DTW, window0=Euclidean, symmetry, constant-series Pearson, duplicate/unequal-time interpolation, clustering ties, Fisher-hypergeometric equivalence and BH correction.

Acceptance record:

```json
{
  "status": "passed",
  "isolated_environment": true,
  "executable": "D:\\BMI\\project11\\.venv\\Scripts\\python.exe",
  "python": "3.13.14",
  "packages": {
    "numpy": "2.5.4",
    "pandas": "3.1.0",
    "scipy": "1.18.1",
    "matplotlib": "3.11.2",
    "scikit-learn": "1.9.1",
    "numba": "0.68.0"
  },
  "unit_tests_passed": 6,
  "real_genes": 6136,
  "matched_reference_genes": 784,
  "full_real_assignments_identical_across_environments": true,
  "simulated_ari": 0.7281215853779676,
  "simulated_nmi": 0.7846779270078093
}
```

Commands, exit codes and logs are in results/acceptance.json and results/acceptance_logs/. See [README.md](README.md) for original commands and contracts. The original real-data reproduction commands were:

```powershell
cd D:\BMI\project11
.\.venv\Scripts\python.exe main.py --input data/gse3635/gene_log10ratio_with_missing.csv --method dtw --k 3 --window 2 --output results/reproduce_dtw --seed 11
.\.venv\Scripts\python.exe biological_validation.py --assignments results/reproduce_dtw/assignments.csv --reference data/references/spellman800.csv --expression results/reproduce_dtw/processed_input.csv --output results/reproduce_dtw
```

## 10. Delivery checklist and remaining team integration

- [x] data/gse3635/: raw tar/GPR, official normalized matrix/SOFT, platform/samples, mapping/QC, unscaled/scaled matrices and source SHA256.
- [x] biological_validation.py: exact-ID matching, reference coverage, Fisher/BH, phase summary and observed peaks.
- [x] results/biological_validation/{dtw,euclidean,pearson}/: all assignments, medoids, curves, heatmaps, enrichment and configurations.
- [x] main.py, requirements, README, execution checks and source hashes.
- [x] Biological support is separated from simulated accuracy, with traceable sources and statistical tables.
- [ ] At the original delivery, actual A-D member names, source versions, commits and formal benchmark were not supplied; see the historical docs/integration_handover.md reference. These independent integration modules must not be labelled as submitted team-member results.

There are no biological replicates. Z-score removes amplitude; imputation and historical-ID mismatch affect results. Low separation, scan-date confounding, gene dependence and limited candidate settings constrain interpretation. Results are exploratory course analysis.

## 11. References and use

1. [GEO GSE3635](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE3635) and [GPL1914](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL1914): original experiment/platform metadata.
2. [Spellman et al. (1998), DOI 10.1091/mbc.9.12.3273](https://pmc.ncbi.nlm.nih.gov/articles/PMC25624/): original study of the approximately 800 periodic genes, not complete ground truth for every cluster.
3. [Bioconductor yeastCC v1.50.0](https://bioconductor.org/packages/3.22/data/experiment/html/yeastCC.html): actual downloaded list/phase-table source; package URL and SHA256 are in the manifest.
4. [Pramila et al. (2002), DOI 10.1101/gad.1034302](https://pmc.ncbi.nlm.nih.gov/articles/PMC187489/): optional ECB/Mcm1/Yox1/Yhp1 context, consistent with the GSE3635-associated paper.
5. [Aach & Church (2001), DOI 10.1093/bioinformatics/17.6.495](https://pubmed.ncbi.nlm.nih.gov/11395426/): time-series alignment background. Project DP/clustering code was written independently; the paper is not treated as a ready-made complete clustering program.

Source notice: retain original usage restrictions. CellCycle98 specifies noncommercial use; yeastCC uses Artistic-2.0. This delivery is for course research and grants no additional upstream redistribution rights.
