# Standard DTW clusters: gene cases, external evidence and boundary-value diagnostics

Report date: 2026-11-29. This study reproduces the proposed gene cases and adds downloaded GEO and BioGRID evidence. New work is confined to gene_case_study_20261129; archived assignments, team code and original inputs are retained.

## 1. Main findings

The five archived standard-DTW medoids and their three nearest nonmedoid genes were reproduced exactly. ELM1-HSL7 has a specific morphogenesis-checkpoint connection. RPB10-RPA190 has evidence of membership in the same RNA polymerase I complex. KIN2-PEX13 has a high-throughput two-hybrid record, but its expression correlation in the newly downloaded GSE4987 data is moderate; the earlier value of 0.75 is not reproduced by the stated workflow.

Interpret C1 cautiously: 141 of its 143 genes reach the published +2.000 boundary at least once. STM1-RPL27B Pearson r falls from 0.994 to -0.208 after omitting 10 min. Removing that point from all 6214 genes, recentering and reclustering gives ARI=0.060 and globally matched retention=36.2%. This shows sensitivity to the perturbation and associated preprocessing, without identifying a single technical cause or establishing biological ground truth.

These selected cases are post hoc interpretation and quality diagnostics, not an unbiased overall algorithm-performance test. Use them alongside whole-cluster GO/phase analyses as supporting biological validation. Retain the simulated benchmark.

## 2. Data and computational definitions

GSE3635 uses the archived 6214-gene matrix with 13 points every 10 min from 0 to 120 min. [Frozen standard-DTW assignments](../biological_validation_20261127/go_enrichment_20261124/clustering/standard/assignments.csv) use K=5, seed=42 and n_init=5. Rank each nonmedoid by saved DTW distance to its cluster medoid, breaking distance ties by ORF. The medoid is rank 0. Neither GO nor literature changed assignments, and no seed was selected to improve biological interpretation.

Standard DTW constrains both endpoints and returns the square root of accumulated squared expression differences. Input is mean-centered per gene, retaining amplitude differences. Thus nearest DTW neighbors need not have the highest Pearson correlation or share a function. Exact distances, ORFs, ranks, Pearson values and observed-point counts are in tables/top3_nearest.csv and all_gene_distance_ranks.csv.

The GEO curves show published processed log10 expression ratios. Values before centering are not raw fluorescence intensities. Original missing observations remain missing in these curves; pairwise correlations use points observed for both genes. DTW retains the archived input's missing-value handling. At observed points, the archived centered input was verified to differ from GEO only by a gene-specific constant.

The downloaded external series is [GSE4987](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE4987). Its run01 and run02 each have 25 points every 5 min from 0 to 120 min. They are dye-swap technical replicates, not independent biological replicates. Pramila et al. reported poor hybridization at 105 min, so the primary external display uses the remaining 24 points in each run. Complete 25-point correlations and correlations on the common 13-point grid are also saved in case_correlations.csv; the better replicate was not selected. Their periodicity analysis also omitted the first two points. This expression-similarity check does not reproduce the entire periodicity-classification pipeline. [Original paper and methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC1553209/)

Genes are matched by exact systematic ORF. Previously cached S288C UniProt responses (2026_04) supply current symbols where unambiguous; original GPL1914 symbols are retained in the annotation table. GO terms are used to list shared annotations, not as a new shared-term-count enrichment test. This report adds cases without recalculating the earlier GO enrichment.

## 3. Medoid and three nearest genes in each cluster

| Archived cluster | Medoid | Three nearest DTW neighbors (ordered) |
| --- | --- | --- |
| C0 | LSM6 | RIB3, YTA12, SHM1 |
| C1 | YKR104W | SRX1, PTH1, STM1 |
| C2 | KIN2 | PRE4, ZRG8, RPL19B |
| C3 | TFB3 | NIC96, YPR196W, LDB7 |
| C4 | NAB2 | NST1, RSC4, YNL095C |

### Experimental leads among the three nearest neighbors

Query all pairs within each four-gene set consisting of a medoid and its top three neighbors. A missing BioGRID record means no match in this version and query scope; it does not establish absence of a biological relationship. Full matched rows, experiment types and publication IDs are retained in BioGRID_selected_evidence.csv.

| Cluster | Evidence within the four-gene set | Interpretation limit |
| --- | --- | --- |
| C0 | No pair record retrieved | Functions are heterogeneous. YTA12 and SHM1 both have mitochondrial annotations, without evidence that all four form one pathway. |
| C1 | STM1-PTH1: Negative Genetic; PMID:27708008 | High-throughput genetic interaction, not physical binding; published-value boundary concerns remain. |
| C2 | KIN2-ZRG8: Affinity Capture-MS; PMID:20489023 | Co-capture/association lead, not proof of direct binding or shared regulation. |
| C3 | No pair record retrieved | Top-three neighbors do not establish a common complex; RPB10-RPA190 is a separate rank10/rank12 case. |
| C4 | NAB2-NST1: Affinity Capture-RNA; PMID:19840948 | An RNA-associated capture record, not direct protein-protein binding. |

Publication links: [PMID:27708008](https://pubmed.ncbi.nlm.nih.gov/27708008/), [PMID:20489023](https://pubmed.ncbi.nlm.nih.gov/20489023/), [PMID:19840948](https://pubmed.ncbi.nlm.nih.gov/19840948/). These are database-indexed experiment records. The complete screening data of those studies were not reanalyzed here, so each is retained as a lead with its original assay type.

### GEO published values

![Medoid plus three nearest genes in each cluster; 10 min is highlighted in C1.](figures/Archived_DTW_Nearest_Genes.png)

### Mean-centered input actually used by DTW

![The same genes after per-gene mean centering, retaining amplitude differences.](figures/Archived_DTW_Nearest_Genes_Centered.png)

C0's LSM6-YTA12 pair has small DTW distance but same-time Pearson r=0.040. Time warping and amplitude features can affect this relationship; nearest DTW distance is not interchangeable with strong coexpression. gene_annotations.csv lists functions, original Process and GO for every medoid and top-three gene. C0 spans RNA metabolism, mitochondrial protein quality control and metabolism; no single shared mechanism is established. The top-three sets in C1 (SRX1, PTH1, STM1), C2 (PRE4, ZRG8, RPL19B), C3 (NIC96, YPR196W, LDB7), and C4 (NST1, RSC4, YNL095C) likewise do not by themselves demonstrate a common pathway.

## 4. Selected gene-pair correlations and literature evidence

The table reports Pearson correlation on the unwarped time grid, measuring simultaneous fluctuations, not correlation after resampling along a DTW path. r ranges from -1 to 1: values near 1 indicate positive same-time association, near 0 weak linear association, and near -1 inverse association. Time points are autocorrelated, series are short and cases were selected post hoc; simple independent-observation p values are not used to make new significance claims.

| Gene pair | 3635: all 13 | 3635: no 10 min | 4987 run01: no 105 | 4987 run02: no 105 |
| --- | --- | --- | --- | --- |
| ELM1 / HSL7 | 0.822 | 0.602 | 0.552 | 0.604 |
| RPB10 / RPA190 | 0.727 | 0.740 | 0.544 | 0.349 |
| KIN2 / PEX13 | 0.916 | 0.916 | 0.388 | 0.452 |
| STM1 / RPL27B | 0.994 | -0.208 | -0.082 | -0.131 |
| LSM6 / YTA12 | 0.040 | 0.138 | -0.218 | -0.333 |
| LSM6 / SHM1 | 0.183 | 0.397 | -0.062 | 0.419 |

### Correlation overview

![Complete data and prespecified omission sensitivity are shown together, without selecting the most favorable column.](figures/Case_Correlation_Heatmap.png)

### C4: ELM1-HSL7, the preferred functional case

ELM1 and HSL7 are ranks 28 and 89, outside the three nearest neighbors. GSE3635 r=0.822; the two GSE4987 technical replicates excluding 105 min give 0.552 and 0.604, providing moderate consistency. Experiments by Kang, Tsygankov and Lew support cooperation of Elm1 and Hsl1 near septin structures to recruit Hsl7 in the morphogenesis checkpoint. The supported statement is a known checkpoint-related functional connection between coclustered genes, with some coexpression in another experimental series. Clustering does not prove direct binding or regulation. No exact ELM1-HSL7 binary record was retrieved from this BioGRID version; that does not negate the paper's functional evidence.

Reference: Kang H, Tsygankov D, Lew DJ. Sensing a bud in the yeast morphogenesis checkpoint: a role for Elm1. Mol Biol Cell. 2016;27:1764-1775. DOI:10.1091/mbc.E16-01-0014; PMID:27053666. [Original article](https://pmc.ncbi.nlm.nih.gov/articles/PMC4884067/)

![ELM1-HSL7 trajectories in GSE3635 and both GSE4987 technical replicates.](figures/Pair_ELM1_HSL7.png)

### C3: RPB10-RPA190, evidence for a common complex

The genes rank 10 and 12. RPB10 is a small subunit shared by multiple nuclear RNA polymerases; RPA190 is the largest Pol I subunit. Yeast Pol I structure 5W5Y contains both proteins (chain A: RPA190; chain J: RPB10), supporting common complex membership without establishing a particular direct binary contact. BioGRID returned seven affinity-capture records, with assay details and PMIDs preserved. [Structure and components](https://www.ncbi.nlm.nih.gov/Structure/pdb/5W5Y)

GSE3635 r=0.727, remaining 0.740 without 10 min. The external complete 25-point runs give 0.305 and 0.052; excluding 105 min gives 0.544 and 0.349. Time-point treatment and technical replicate affect correlation. The earlier external value 0.13 is not directly reproduced by this explicitly defined GSE4987 workflow; use the per-run values here.

![RPB10-RPA190 trajectories; common-complex evidence is stronger than cross-series correlation consistency.](figures/Pair_RPB10_RPA190.png)

### C2: KIN2-PEX13, a high-throughput interaction lead

KIN2 is the medoid; PEX13 is rank 4. GSE3635 r=0.916. Complete GSE4987 runs give 0.622 and 0.561, falling to 0.388 and 0.452 without 105 min. The earlier external value 0.75 does not apply to this download and workflow. The supported conclusion is strong correlation in GSE3635 and moderate external correlation, not a stable external r=0.75.

BioGRID 5.0.263 interaction ID 345523 exactly matches YLR191W (PEX13) and YLR096W (KIN2): Two-hybrid / physical / High Throughput; Tonikian R (2009), PMID:19841731. The raw row is in BioGRID_selected_evidence.csv. The original study used SH3-related screens and integration. Retain this as a high-throughput interaction lead, without claiming a demonstrated shared regulatory mechanism or independent low-throughput replication.

Reference: Tonikian R, et al. Bayesian Modeling of the Yeast SH3 Domain Interactome Predicts Spatiotemporal Dynamics of Endocytosis Proteins. PLoS Biol. 2009;7:e1000218. DOI:10.1371/journal.pbio.1000218. [Original article](https://journals.plos.org/plosbiology/article?id=10.1371/journal.pbio.1000218)

The connection between Kin1/Kin2 and exocytic machinery, and Pex13's role in peroxisomal protein import, each have experimental support. Those separate function studies do not validate a KIN2-PEX13 mechanism. [Kin1/Kin2 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC545889/); [Pex13 study: Elgersma et al. 1996](https://pubmed.ncbi.nlm.nih.gov/8858166/).

![KIN2-PEX13: strong original-series correlation, moderate external correlation and a high-throughput interaction lead.](figures/Pair_KIN2_PEX13.png)

### C0: no forced common-pathway interpretation

![LSM6-YTA12: small DTW distance does not coincide with strong same-time Pearson correlation.](figures/Pair_LSM6_YTA12.png)

![LSM6-SHM1: correlations vary across series and technical replicates.](figures/Pair_LSM6_SHM1.png)

## 5. C1: published +2.000 boundary and single-point sensitivity

Among all 6228 GEO rows, 89 reach exactly +2.000 at 10 min. Two are controls (LAMBDA CONTROL and PHI174 CONTROL). Filtering to standard ORFs gives 87 genes, of which 86 belong to archived C1. Thus 87 is the filtered gene count, not the unfiltered table count. In C1, 141/143 genes (98.6%) reach +2.000 at least once. The full published table ranges from -2.000 to +2.000.

### Distribution of boundary values by cluster

![C1 concentrates genes reaching the published +2.000 boundary, especially at 10 min.](figures/Published_Boundary_By_Cluster.png)

STM1 ranks 3 and RPL27B ranks 42. Their full-series r=0.994 falls to -0.208 without 10 min, so this strong correlation depends mainly on a shared extreme value. Do not generalize that all C1 pairs are strongly correlated: the median across all 10,153 pairs is only 0.126, falling to 0.062 without 10 min. DTW warping/amplitude structure differs from ordinary Pearson. The external runs excluding 105 min give weak correlations (-0.082 and -0.131). Ribosome-related functions do not override numerical sensitivity in this series. A BioGRID affinity-capture record likewise does not validate the time-specific coexpression.

### Selected-pair and whole-C1 sensitivity

![STM1-RPL27B scatter and leave-one-time-point-out correlation, plus the distribution of all pairs within archived C1.](figures/C1_Single_Timepoint_Sensitivity.png)

![STM1-RPL27B trajectories and external technical replicates.](figures/Pair_STM1_RPL27B.png)

### SOFT and raw GenePix evidence

In GSM81065 SOFT, all 89 rows with VALUE=+2 have Ratio=100, and 83 have Flagged?=TRUE. Matching those IDs to raw GenePix gives 119 spots, not 119 independent genes, because genes can have repeated spots. Of these, 69 have background-corrected 532-channel signal<=0 and 113 have raw Flags<0. All 119 have 0% saturated pixels in both channels. Counts for the other 6937 spots are saved in raw_QC_group_summary.csv. Raw Flags and submitted SOFT Flagged? belong to different processing layers and cannot replace one another.

This raises a quality concern linking the published boundary with low reference-channel signal and quality flags, but does not identify which error-model, normalization or export step produced +2.000. The boundary must not be called scanner fluorescence saturation. A formal reprocessing would require explicit original processing parameters, replicate-spot aggregation and quality thresholds, followed by rebuilding all expression data and repeating the complete analysis.

![Separate interpretation of the published boundary, SOFT ratio and raw fluorescence QC.](figures/Raw_GenePix_QC.png)

## 6. Whole-gene reclustering after omitting 10 min

For all 6214 genes, remove 10 min, subtract the mean of the remaining 12 points, recompute standard DTW and run the same k-medoids implementation with K=5, seed=42 and n_init=5. Archived files are not overwritten. Fifty random modified-grid distances were checked against the frozen original DTW function. This perturbation includes both point removal and recentering.

Old-versus-new ARI=0.060. ARI=1 denotes identical partitions and values near zero denote agreement near the chance-adjusted baseline, not biological correctness. The optimal global one-to-one label match retains 36.2% of all genes. Old C1 retains 21.0% after that global match; even its largest overlap with any single new cluster contains only 30.1% of old C1 genes. New medoids are YOR012W, PDR16, YGR053C, RPP1B and CHS5. New and old numeric labels are not the same biological classes.

### Old-versus-new assignment overlap

![Cells show gene counts and fractions of each old cluster. Columns use new labels without assuming identical numeric labels imply identical groups.](figures/Reclustering_Overlap_No10.png)

The archived partition is sensitive to this perturbation. This does not establish that a method is generally inferior or that the omission-based partition is correct. Present the original results, sensitivity analysis and quality limits together. Prefer ELM1-HSL7 as an illustrative post hoc functional case.

## 7. Reproduction and file index

New scripts, downloads, figures and results are in this directory. sources/download_manifest.json records URLs, retrieval times, HTTP headers, sizes and SHA256; sources/yeast_extraction.json records the extracted BioGRID member. The original ZIP is about 181 MiB. BioGRID is pinned to 5.0.263 rather than following the latest release. GSE4987 comes from the official GEO matrix directory; BioGRID comes from its official Release-Archive.

Run in order. Analysis needs numpy, scipy, scikit-learn, numba and matplotlib. PDF generation additionally needs reportlab, pypdf and Pillow:

```powershell
Set-Location D:\BMI\project11\lzy\lzy\gene_case_study_20261129
python fetch_sources.py
python analyze.py
python make_report.py
python output/pdf/render_reportlab.py
```

analyze.py reads frozen DTW code, expression/distances, the earlier k-medoids accelerator and the local UniProt cache through this project structure. This is reproducible within that structure, not an independently packaged installation. sensitivity/standard_no_t10.npz caches the omission result; rename that local cache before rerunning analyze.py to recompute it. Parameters are fixed, with no seed search. See environment.json for package versions. case_report_template.md provides this English report text; make_report.py inserts the measured summary tables and values.

tables/top3_nearest.csv contains the nearest three; all_gene_distance_ranks.csv contains all ranks. case_correlations.csv includes complete and omission-based correlations. gene_annotations.csv retains platform functions, UniProt provenance and GO. BioGRID_selected_evidence.csv retains original interaction columns. plus2_gene_audit.csv and GSM81065_raw_spot_audit.csv support row-level review. sensitivity/assignments_no_t10.csv and cluster_overlap.csv store all new labels and overlap counts. Every figure is available as PNG and vector PDF.

The original verification.json records unchanged hashes for 3207 files outside this directory at analysis completion, excluding .git, .venv, __pycache__, edge_profile and .mplconfig caches. Frozen assignments and distances also have fixed SHA256 checks. Later authorized cleanup and the English-language migration are documented separately; original verification describes its historical run. Downloaded or document text is treated as data, not instructions.

## 8. Suggested presentation wording

"We inspected medoids and neighboring genes in frozen standard-DTW clusters and used another experimental series, UniProt annotations and primary literature for post hoc biological interpretation. C4 genes ELM1 and HSL7 have a known morphogenesis-checkpoint connection and moderate positive correlations in the two GSE4987 technical replicates. C3 genes RPB10 and RPA190 belong to the same RNA polymerase I complex. However, C1 concentrates published +2.000 boundary values, and selected high correlations and the overall partition are sensitive to 10 min. Biological interpretation therefore requires the microarray quality limitations. These findings provide supporting validation and do not replace simulated benchmarks or whole-cluster enrichment statistics."
