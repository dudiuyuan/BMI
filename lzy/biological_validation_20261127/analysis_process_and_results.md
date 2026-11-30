# Biological validation: expression clusters and functional labels

Date: 2026-11-27. All new methods, results and figures are in this directory. The user-approved balloon plot shows phi correlation between binary expression-cluster membership and functional-label indicators. GO enrichment bubble plots are also provided.

## 1. Data, mapping and scope

Reuses the 2026-11-24 centered.csv with all 6214 GSE3635 genes x 13 time points and seven distance matrices; K=5, n_init=5, max_iter=100. Distance parameters and K are not reselected. The primary display retains seed=42; stability uses the same 20 seeds 42-61 for every method.
Clustering uses expression distances only; Process, Function, phase and GO are joined afterward. The Numba array implementation preserves xqf random.Random initialization, summation order, ties and alternating updates, with exact checks on small original-source cases and all seven full 6214-gene seed42 results.

The original Spellman table yields 800 unique IDs: Process known 398, unknown 396, blank 6. The blank ORF for YEL077C is restored from agreeing YPD/SGD names and orf800, rather than reducing the list to 799.

Original Process and Function text is preserved. Only explicit (putative) is removed, with a separate putative flag; metbolism/acod typos are corrected. Semicolon-separated multiple labels are retained. Function is explanatory text for hit genes only.
Fourteen custom broad categories follow the guidance draft and explicit keyword rules; term-to-category mapping is saved in input/process_mapping.csv. Unclassified records are not treated as shared functions or tested. Mapping was not adjusted to cluster significance. Because expression/GO results had already been seen, this is exploratory, not independent blinded validation or preregistration.
Transcription and RNA processing includes the original RNA-processing terms; secretion includes Golgi, endocytosis and vacuole biogenesis. Multiple categories are allowed: a DNA-damage checkpoint can map to both repair and cell-cycle regulation. These are project-defined groups, not standard GO labels.

| Annotation system | Annotatable background genes |
|---|---:|
| Process_coarse | 367 |
| Process_fine | 398 |
| Phase | 793 |
| GO_all | 740 |

GO uses previously downloaded direct UniProt 2026_04 annotations for the Spellman list only. Unannotated expression genes are outside the background. No GO ancestors are propagated; computational evidence such as IEA is not called experimental. Process_coarse excludes records with no classifiable label; Process_fine requires known original Process only.

## 2. Statistical definitions and correction

Each cluster x label gives [[a,b],[c,d]] within its annotatable background: a=inside/labelled, b=inside/unlabelled, c=outside/labelled, d=outside/unlabelled. phi=(ad-bc)/sqrt((a+b)(c+d)(a+c)(b+d)), equal to Pearson correlation of two binary indicators. Positive values indicate co-occurrence; negative values indicate underrepresentation. Undefined values from constant margins remain blank, not zero.
Balloon area=abs(phi), color=phi; * denotes two-sided Fisher BH q_phi<0.05. This is not Pearson correlation of expression curves. The sign is descriptive association, not regulatory causality.
Enrichment uses one-sided Fisher greater, equivalent to the hypergeometric upper tail; fold=(a/n)/(K/N). Eligible terms have background frequency>=5 and are not universal. Zero-hit combinations enter BH. Significance requires q_enrichment<0.05, a>=3 and fold>1.
Each annotation system defines one BH family over seven methods x five clusters x all eligible labels. q_phi and q_enrichment are corrected separately. Systems address different questions; their significant counts are not a direct performance ranking.
Overall S is the proportion of within-cluster gene pairs sharing at least one label. It is pair-weighted, so large clusters contribute more. Shuffle cluster labels within the background, preserving cluster sizes, for 10000 permutations; p=(1+count(S_perm>=S))/10001, permutation seed 20261127. All 42 scenario x method p values receive joint BH correction. This tests label-cluster association, not biological replication.
The exact random expectation of S is the shared-label proportion among all background pairs, independent of cluster sizes provided within-cluster pairs exist. Save the empirical permutation mean as well, and report S/exact expectation. Mean +/- sample SD across 20 seeds measures initialization stability only, not 20 independent experiments; p values are not averaged.
Per-cluster S is descriptive, without additional per-cluster permutation significance claims. Label richness and granularity affect S, so Process_coarse and GO_BP are additionally compared on an identical gene intersection. Even then, S is not a universal biological accuracy score.

## 3. Primary balloon plots

![Process phi association balloon plot](figures/Process_coarse_phi_balloon.png)

![Phase phi association balloon plot](figures/Phase_phi_balloon.png)

## 4. Enrichment results

| Annotation system | Tests | Significant cluster-label combinations |
|---|---:|---:|
| Process_coarse | 490 | 17 |
| Process_fine | 525 | 11 |
| Phase | 175 | 42 |
| GO_all | 9625 | 110 |

The table lists the strongest custom Process category and GO term for each method. Per-cluster tables, hit genes and Function text are in tables/. Nonsignificance does not establish absence of function.

| Method | Top Process category: cluster, hits, fold, q | Top GO: cluster, hits, fold, q |
|---|---|---|
| standard | C3 Mating and pheromone; 7/25; fold=4.67; q=0.00933 | C4 negative regulation of transcription by RNA polymerase II; 17/291; fold=2.16; q=0.00747 |
| time | C0 DNA replication and repair; 35/155; fold=1.69; q=0.00075 | C0 telomere maintenance via recombination; 20/309; fold=2.28; q=0.000399 |
| time-dynamics | C3 Mating and pheromone; 11/44; fold=4.17; q=0.000705 | C0 telomere maintenance via recombination; 20/336; fold=2.10; q=0.00108 |
| diagonal-time-dynamics | C2 Mating and pheromone; 14/65; fold=3.59; q=0.000415 | C0 DNA repair; 28/345; fold=2.00; q=0.000172 |
| diagonal-time | C0 DNA replication and repair; 35/155; fold=1.69; q=0.00075 | C0 telomere maintenance via recombination; 20/310; fold=2.27; q=0.000399 |
| euclidean | C0 DNA replication and repair; 36/158; fold=1.71; q=0.000686 | C0 telomere maintenance via recombination; 20/313; fold=2.25; q=0.000414 |
| pearson | C2 Mating and pheromone; 9/27; fold=5.56; q=0.000686 | C1 DNA binding; 28/265; fold=2.30; q=0.000156 |

### GO biological processes: standard

![GO standard](figures/GO_BP_standard.png)

### GO biological processes: time

![GO time](figures/GO_BP_time.png)

### GO biological processes: time-dynamics

![GO time-dynamics](figures/GO_BP_time-dynamics.png)

### GO biological processes: diagonal-time-dynamics

![GO diagonal-time-dynamics](figures/GO_BP_diagonal-time-dynamics.png)

### GO biological processes: diagonal-time

![GO diagonal-time](figures/GO_BP_diagonal-time.png)

### GO biological processes: euclidean

![GO euclidean](figures/GO_BP_euclidean.png)

### GO biological processes: pearson

![GO pearson](figures/GO_BP_pearson.png)

## 5. Overall functional consistency and stability

![Stability across 20 initialization seeds](figures/seed_stability.png)

| Scenario | Method | Background N | Seed42 S ratio | Permutation q | 20-seed ratio mean +/- SD |
|---|---|---:|---:|---:|---:|
| Process_coarse | standard | 367 | 1.027 | 0.1739 | 1.113 ± 0.059 |
| Process_coarse | time | 367 | 1.177 | 0.0001615 | 1.151 ± 0.067 |
| Process_coarse | time-dynamics | 367 | 1.178 | 0.0001615 | 1.153 ± 0.059 |
| Process_coarse | diagonal-time-dynamics | 367 | 1.143 | 0.0008166 | 1.162 ± 0.058 |
| Process_coarse | diagonal-time | 367 | 1.177 | 0.0001615 | 1.156 ± 0.074 |
| Process_coarse | euclidean | 367 | 1.201 | 0.0001615 | 1.204 ± 0.062 |
| Process_coarse | pearson | 367 | 1.075 | 0.02207 | 1.168 ± 0.067 |
| Process_fine | standard | 398 | 1.143 | 0.004642 | 1.264 ± 0.086 |
| Process_fine | time | 398 | 1.228 | 0.0003706 | 1.252 ± 0.082 |
| Process_fine | time-dynamics | 398 | 1.201 | 0.001589 | 1.269 ± 0.067 |
| Process_fine | diagonal-time-dynamics | 398 | 1.246 | 0.00048 | 1.278 ± 0.068 |
| Process_fine | diagonal-time | 398 | 1.228 | 0.0003706 | 1.260 ± 0.082 |
| Process_fine | euclidean | 398 | 1.242 | 0.0003706 | 1.286 ± 0.067 |
| Process_fine | pearson | 398 | 1.283 | 0.0001615 | 1.315 ± 0.086 |
| Phase | standard | 793 | 1.232 | 0.0001615 | 1.263 ± 0.079 |
| Phase | time | 793 | 1.709 | 0.0001615 | 1.492 ± 0.155 |
| Phase | time-dynamics | 793 | 1.707 | 0.0001615 | 1.524 ± 0.136 |
| Phase | diagonal-time-dynamics | 793 | 1.691 | 0.0001615 | 1.526 ± 0.132 |
| Phase | diagonal-time | 793 | 1.702 | 0.0001615 | 1.504 ± 0.161 |
| Phase | euclidean | 793 | 1.716 | 0.0001615 | 1.568 ± 0.124 |
| Phase | pearson | 793 | 1.594 | 0.0001615 | 1.689 ± 0.141 |
| GO_BP | standard | 665 | 1.250 | 0.0001615 | 1.296 ± 0.057 |
| GO_BP | time | 665 | 1.352 | 0.0001615 | 1.288 ± 0.086 |
| GO_BP | time-dynamics | 665 | 1.303 | 0.0001615 | 1.314 ± 0.082 |
| GO_BP | diagonal-time-dynamics | 665 | 1.339 | 0.0001615 | 1.311 ± 0.082 |
| GO_BP | diagonal-time | 665 | 1.346 | 0.0001615 | 1.295 ± 0.090 |
| GO_BP | euclidean | 665 | 1.345 | 0.0001615 | 1.335 ± 0.078 |
| GO_BP | pearson | 665 | 1.430 | 0.0001615 | 1.378 ± 0.054 |
| common_Process_coarse | standard | 362 | 1.028 | 0.1697 | 1.116 ± 0.063 |
| common_Process_coarse | time | 362 | 1.176 | 0.00028 | 1.156 ± 0.071 |
| common_Process_coarse | time-dynamics | 362 | 1.179 | 0.00028 | 1.158 ± 0.063 |
| common_Process_coarse | diagonal-time-dynamics | 362 | 1.153 | 0.0003706 | 1.168 ± 0.061 |
| common_Process_coarse | diagonal-time | 362 | 1.176 | 0.00028 | 1.162 ± 0.078 |
| common_Process_coarse | euclidean | 362 | 1.200 | 0.00028 | 1.207 ± 0.062 |
| common_Process_coarse | pearson | 362 | 1.074 | 0.0273 | 1.169 ± 0.066 |
| common_GO_BP | standard | 362 | 1.255 | 0.0001615 | 1.322 ± 0.065 |
| common_GO_BP | time | 362 | 1.431 | 0.0001615 | 1.359 ± 0.111 |
| common_GO_BP | time-dynamics | 362 | 1.388 | 0.0001615 | 1.377 ± 0.098 |
| common_GO_BP | diagonal-time-dynamics | 362 | 1.424 | 0.0001615 | 1.380 ± 0.100 |
| common_GO_BP | diagonal-time | 362 | 1.431 | 0.0001615 | 1.374 ± 0.116 |
| common_GO_BP | euclidean | 362 | 1.411 | 0.0001615 | 1.422 ± 0.082 |
| common_GO_BP | pearson | 362 | 1.513 | 0.0001615 | 1.456 ± 0.087 |

## 6. Does GO provide stronger support?

GO offers broader coverage, standardized identifiers/terms and traceable evidence, making it suitable for primary functional interpretation. Broad Process categories offer concise visualization and supplementary checks. More GO tests or significant results alone do not establish superiority.
common_Process_coarse and common_GO_BP use exactly the same gene background for a fairer comparison. Custom broad groups and multilabel GO still differ in granularity. Assess coverage, label reliability, initialization stability and hit-gene interpretation together; none replaces simulated ARI/NMI.
The common background contains 362 genes. For the retained seed42 standard DTW, Process_coarse S ratio is approximately 1.028 with permutation BH q approximately 0.170, below the significance criterion; GO_BP ratio is approximately 1.255 with q approximately 0.000162. GO reveals association not detected by this coarse grouping. This neither makes GO ground truth nor establishes absence of consistency across all standard-DTW seeds; inspect the 20-seed distribution.
Given coverage of 740 annotatable genes, traceable standard terms and the common-background comparison, GO is recommended for primary functional interpretation and Process balloons as a concise supplement. Keep phase and cell-cycle-list validation separate. Relative method rankings differ across annotation systems; do not select the most favorable system to declare a winner.
The 2026-11-24 GO analysis required minimum background frequency 3; this analysis follows the guidance with 5. Significant GO counts may therefore differ without constituting a contradiction.

## 7. Supporting the biological-validation requirement

tables/Spellman_membership.csv tests cell-cycle-list enrichment among all 6214 input genes, including 793 Spellman matches, with BH across 35 tests. Phase balloons and enrichment use matched genes with phase annotations. These address whether genes are cell-cycle regulated and which phases are overrepresented; Process/GO address function. All provide supporting evidence; report simulated benchmarks separately.

## 8. Reproduction

Run in this directory:

```powershell
python -B run_seeds.py
python -B analyze.py
python -B verify.py
```

Dependencies: NumPy, SciPy, Numba and Matplotlib. Source inputs, distances and original team code are read only. See configuration.json and verification.json for hashes, settings, statistical checks and original file-protection records. seed_runs/ stores 20-seed results; permutations/ stores raw 10000-permutation arrays.
Process, GO and phase are external supporting labels. Historical annotation incompleteness, gene dependence, GO hierarchy, fixed K and lack of biological replicates remain limitations. Unknown does not mean negative; association is not causality; initialization SD is not biological uncertainty.

References: Spellman et al. (1998), https://doi.org/10.1091/mbc.9.12.3273; GO background selection: https://geneontology.org/docs/go-enrichment-analysis/; permutation p-value plus-one principle: https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.permutation_test.html
