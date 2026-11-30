"""Translate Chinese-bearing lines while retaining existing numeric tables and code blocks."""
from pathlib import Path
import re
ROOT=Path(__file__).resolve().parents[1]
CJK=re.compile(r'[\u3400-\u9fff]')
def replace(relative,text):
    p=ROOT/relative;s=p.read_text(encoding='utf-8-sig')
    if not CJK.search(s):return
    lines=s.splitlines();positions=[i for i,l in enumerate(lines) if CJK.search(l)]
    translations=text.strip().splitlines()
    assert len(positions)==len(translations),(relative,len(positions),len(translations))
    for i,value in zip(positions,translations):lines[i]=value
    out='\n'.join(lines)+'\n';assert not CJK.search(out)
    if relative.startswith('go_annotation'):
        out=out.replace('D:\\BMI\\project11\\go_annotation','D:\\BMI\\project11\\lzy\\lzy\\go_annotation')
    else:
        note='> Historical archive of the 2026-10-26 delivery. Commands and completion claims below describe that original state; retired scripts are not restored by the English translation. Current analyses are in the dated sibling directories.\n\n'
        first,rest=out.split('\n',1);out=first+'\n\n'+note+rest.lstrip('\n')
        out=out.replace('](results/','](../results/')
    p.write_text(out,encoding='utf-8')

def main():
    replace('go_annotation/README.md',r'''
# UniProt GO long table for the Spellman 800 genes
This directory runs independently without altering existing expression analyses, clustering results or the user-provided GO.csv. It needs only the Python 3.10+ standard library, with no pip installation.
## Running the workflow
Run in PowerShell from any working directory:
The first run needs access to `https://rest.uniprot.org`. Later runs reuse SHA256-verified caches by default. For strict offline reconstruction:
Use a new output directory when obtaining a future database release, avoiding a mixture with the existing cache:
The default input is `../data/references/spellman800.csv`, relative to the script directory. The output includes an input snapshot, allowing reconstruction after moving the original project:
## Outputs
- `results/GO.csv`: the same four columns as the user example, `GO_id,entry_id,GO_meaning,GO_code`; one row per unique UniProt accession and GO term.
- `results/GO_long.csv`: the traceable primary table, one row per unique Spellman gene, UniProt accession and GO term. Adds gene_id, Spellman name/phase, GO aspect, evidence, references, matching fields, UniProt link and release to the four columns above.
- `results/gene_uniprot_mapping.csv`: all mappings, one row per gene-entry pair.
- `results/gene_audit.csv`: all 800 genes, one row each, distinguishing unmatched, matched_without_GO and matched_with_GO, and recording one-to-many mappings.
- `results/genes_needing_review.csv`: unmatched genes, genes without GO, multiple-entry mappings and historical genes sharing an entry. Header only if no cases require review.
- `results/raw/*.json`: original UniProt API response bytes; `*.meta.json` records request URL, response headers, retrieval time and SHA256.
- `results/manifest.json`: input/script/output hashes, queries, all requests, UniProt release and counts.
`GO_id` is a sequential row number matching the example; the actual GO identifier is `GO_code`. Do not join different outputs by row number; use gene_id, entry_id and GO_code.
## Transparent matching and annotation rules
1. Input must contain exactly 800 unique gene IDs, not just the 784 retained by the early GSE3635 cleaning workflow.
2. Download the S. cerevisiae S288C reference proteome UP000002311, taxon 559292. Follow server Link pagination, check total entries and accession uniqueness, and save every original response and its metadata.
3. Match Spellman ORFs exactly against geneName, synonyms, orderedLocusNames and orfNames. No fuzzy matching, case guessing, speculative historical aliases or cross-strain replacement.
4. For unmatched reference-proteome IDs, run strain-specific batched `gene_exact` queries, then verify exact returned gene-field matches again. Retain all matching entries; do not silently choose the first or call unreviewed entries Swiss-Prot.
5. Read GO from `uniProtKBCrossReferences`. C/F/P in `GoTerm` means cellular_component, molecular_function or biological_process; the remaining text becomes GO_meaning.
6. Retain all evidence types, including computational IEA and experimental evidence, without calling all GO experimentally validated. `GO_evidence` retains evidence-code:source; `ECO_codes` and `references` retain available evidence and citations. Blank means the API did not provide it; nothing is invented.
7. Merge duplicate evidence for the same gene, entry and GO ID; sort and join evidence with semicolons. Genes without GO do not get fabricated blank-GO rows; their status remains explicit in the 800-row audit.
8. Output only annotations returned by UniProt; do not propagate GO ancestors, run enrichment tests or derive GO from Spellman phase.
9. All responses must belong to one UniProt release and every cache file is verified. Sorting is fixed; CSV is UTF-8 BOM for Excel. Original API terms remain in English.
A UniProt entry can list multiple loci or historical ORFs. Exact mappings are retained; `spellman_genes_for_entry` lists all input genes sharing an entry, and `shared_entry` flags them in the audit. Protein-entry GO annotations are not independent experimental validation for each mapped gene. GO.csv deduplicates entry_id + GO_code, so it may have fewer rows than gene-specific GO_long.csv.
## Results and verification
The actual UniProt release is **2026_04**. Of 800 input genes, 743 have GO, 52 match without GO and 5 are unmatched. GO_long has 6753 rows; the entry/GO-deduplicated four-column table has 6684. Five shared entries involve 11 input genes and are explicitly flagged. Unmatched IDs are YCL060C, YCL062W, YCLX09W, YCRX05W and YML035C-A; no replacement IDs are guessed. Missing GO does not establish absence of function.
The verifier checks original UniProt responses, the original orf800 list, every input gene's outcome and byte-identical CSV SHA256 before/after offline reconstruction:
Verification is written to `results/verification.json`. These counts describe the supplied snapshot; a future update must use its new manifest.
Online queries may return updated data. For byte-identical reconstruction, use this input, script and complete raw cache with `--offline`. These are current UniProt annotations, not a snapshot of annotations available in 1998.
## Sources
- Actual gene-list source: orf800.txt and CellCycle98.txt in Bioconductor yeastCC 1.50.0. Original project references are in `../data/references/`; orf800.Rd traces the list to the original CellCycle98.xls. https://bioconductor.org/packages/3.22/data/experiment/html/yeastCC.html
- S288C reference proteome: https://www.uniprot.org/proteomes/UP000002311
The supplied `manifest.json` is authoritative for the database release, request URLs, retrieval times and hashes.
''')
    replace('previouswork_20261026/README.md',r'''
# Project 11: Member E runnable delivery
This directory implements GSE3635 source checks, cleaning, unsupervised clustering, biological enrichment validation and a generic CSV CLI. See [Member_E_summary.md](Member_E_summary.md) for results and methods.
## Quick start: Windows PowerShell
Python 3.13 was tested and is recommended for this archived delivery. Data are supplied, so rerunning does not require data downloads; installing dependencies initially requires network access.
The example `k=6, window=1` is a demonstration. Formal settings were selected by the predefined rule in `results/biological_validation/selected_parameters.json`. CLI options can change without editing source. Use `--method euclidean` or `--method pearson` for baselines and `--scaling none` to retain amplitude. `--window` is an index radius, 10 minutes per unit here; baselines ignore it.
## Full reconstruction from original files
# Skip downloading if the source files already exist in data.
The raw archive is also saved at `data/gse3635/raw/GSE3635_RAW.tar`; substitute this for `--archive` if the original location is unavailable. Formal analysis uses all retained genes. An NxN float32 matrix occupies approximately 144 MiB, with additional intermediates; allow several GB of memory. Initial Numba compilation adds startup time.
## Input/output contract
CSV begins with `gene_id`, followed by numeric time-column names such as `t0,t10,t20,...`. Rows are genes and columns are time points, sorted numerically; unequal intervals are allowed and at least two distinct times are required. Exclude true_cluster and annotation columns from expression. Missing values are blank/NaN; nonnumeric text raises an error; infinity is treated as missing. Harmonize IDs with references beforehand; the CLI preserves supplied IDs without guessing aliases.
`main.py` writes assignments.csv, medoids.csv, medoid_curves.png, heatmap.png, processed_input.csv, preprocessing_audit.csv and run_config.json. Duplicate IDs use per-time-point medians. Defaults remove genes with >20% missing or fewer than two valid points, interpolate on actual times with nearest-value endpoints, and use population SD (ddof=0) for z-score; constants become zero. Z-score removes amplitude and gene mean, so it does not support claims of amplitude recovery.
To validate assignments produced by another member separately:
## Code interfaces and team integration
| File | Interface / integration role |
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
''')
    replace('previouswork_20261026/Member_E_summary.md',r'''
# Project 11: Member E delivery summary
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
Scan dates in sample titles split 0-30 min and 40-120 min into two groups, suggesting possible technical batch/time confounding. Dates alone do not establish a batch effect, and without replicates the confounded batch should not simply be regressed out.
## 3. Cleaning and ID provenance
GEO has 6228 probe/summary-ID rows. GPL1914 ID-to-ORF mapping excludes 14 controls or invalid ORFs, giving 6214 unique genes. No duplicated mapped genes occur here; the generic duplicate/multiprobe rule remains a per-time-point median. Historical ORF, Gene and SGDID fields are retained without speculative old-to-current alias mapping.
Mask 1282 values with GEO Flagged?=TRUE. The table also has 172 original missing values, potentially overlapping flags, so counts are not simply additive. Remove genes with >20% missing or fewer than 2 valid points: 78 removed, 6136 retained. Interpolate 864 missing retained-gene values on actual minutes, using nearest observations at endpoints. Retention/removal is recorded in gene_filter_audit.csv.
Both expression_log10ratio.csv and expression_zscore.csv are supplied. Primary analysis uses gene-wise z-score to compare trajectory shape. It removes gene mean/amplitude and can amplify low-amplitude noise, so the result does not support absolute-expression or accurate amplitude-recovery claims. --scaling none provides amplitude-preserving comparison. Simulated and real inputs share preprocessing.py.
## 4. Algorithms and parameter selection
Self-written DTW DP uses squared local differences and the minimum accumulated up/left/diagonal cost, square-rooted at the endpoint without path-length normalization. Numba compiles it only. The index band is abs(i-j)<=w; w=0 equals Euclidean. Pearson distance is 1-r, defined as 1 for constant/nonconstant and 0 for two constants. K-medoids alternates assignment and within-cluster updates from 5 fixed-seed-derived starts for up to 100 iterations, without global-optimum guarantees.
Evaluate 18 combinations: window in {0,1,2}, k in {3,4,5,6,7,8}, using all 6136 genes. Compute silhouette on 800 genes sampled with seed=11. Require each cluster to contain at least ceil(1% of input), minimum 5; maximize score, breaking ties by smaller window then k. Score-sample IDs are in selection_score_genes.csv. **Tuning does not read Spellman membership, phase or enrichment scores.**
Selected sampled silhouette=0.1314 indicates weak separation. Windows change distance geometry, so cross-window silhouette is a descriptive heuristic, not proof of biological optimality. The limited k range and k=3 do not establish three true phases. Window 2 retains limited time elasticity without removing synchronization error or technical confounding.
The three distances use the same input, scaling, k, seed and optimizer:
Timings are measured on this machine and affected by compilation, parallel processes and system load; they are not a controlled performance comparison. Member D should conduct formal efficiency experiments. Each method directory contains all assignments, actual medoids, full heatmap and configuration.
Each trajectory panel displays at most 100 evenly selected gene curves and the actual medoid in red. Heatmaps show all genes. The 99th percentile of absolute values clips display colors only and does not change clustering values.
## 5. Spellman reference and statistical validation
The reference comes from vignettes/orf800.txt and CellCycle98.txt in official [Bioconductor yeastCC](https://bioconductor.org/packages/3.22/data/experiment/html/yeastCC.html) v1.50.0. Originals are retained; orf800.Rd traces the list to Spellman's CellCycle98.xls. It is a post-clustering reference, not training labels.
Parsing confirms 800 unique ORFs. YEL077C has a blank original ORF cell, but matching YPD and SGD cells both contain YEL077C and it occurs in orf800, so that consistent ID is restored. spellman800.csv records this mapping_rule. Untraceable historical aliases are not guessed.
Matches are 793/800 before cleaning and 784/800 afterward, coverage 98.00%; unmatched genes are in reference_not_in_input.csv. The enrichment background is **all genes actually clustered**, N=6136 with K=784 reference hits, not the full yeast genome or just the 800 genes.
For cluster size n and a hits, the 2x2 table is [[a,n-a],[K-a,N-n-K+a]]. Use one-sided Fisher exact for enrichment, followed by BH across all clusters of that method. Save raw p, q, fold enrichment, odds ratio and all contingency counts.
q<0.05 indicates reference-set enrichment relative to the input background, not clustering accuracy. Genes outside Spellman are not proven nonperiodic. Sampling assumptions apply at gene-set level and coexpressed genes are dependent, so p/q are exploratory support. Corrections are per method, with no claimed global cross-method FDR.
## 6. Phase validation and observed peak times
Retain the original five labels: G1=300, S=71, S/G2=121, G2/M=195, M/G1=113, **without replacing them with four G1/S/G2/M classes**. Labels come from historical CellCycle98 Peak; its numeric Phase and phase order are not GSE3635 minutes.
Phase enrichment uses the 784 input genes with Spellman phase labels. All cluster x phase tests form one BH family, keeping periodic-gene enrichment distinct from overrepresentation of a particular phase. Significant results:
peak_times.csv lists the time of each gene's global maximum in this series, taking the earliest tie. This is descriptive and may depend on imputation; it is not each cycle's true peak and does not identify, for example, 30 min automatically as S phase. DTW permits time warping, so mixed phases within clusters are possible and should be reported.
## 7. Optional mechanistic context
[Pramila et al. (2002)](https://pmc.ncbi.nlm.nih.gov/articles/PMC187489/) provides experimental context for Mcm1 and Yox1/Yhp1 in ECB and M/G1 transcriptional regulation. Here we show cluster membership and observed peaks only. Coclustering, correlation and peak order do not establish regulatory causality, and cited mechanisms do not mean clustering reproduced the experiments.
Some historical platform symbols differ from modern names; the table primarily retains downloaded symbols. YDR451C has blank platform Gene; YHP1 is separately confirmed and marked using the [SGD YDR451C entry](https://wiki.yeastgenome.org/index.php/YDR451C). This name does not change clustering or reference matching. mechanism_examples.csv retains the full traceable examples.
## 8. Supplementary simulated integration checks
Six classes: early peak, late peak, oscillation, transient increase, transient decrease and approximately flat noise; N=120, T=25, seeds=101,102,103. Vary noise, shift, amplitude, missing and stretch separately at three levels, keeping other defaults fixed. There are 216 method runs including unscaled amplitude comparisons. Full settings are in results/benchmarks/experiment_config.json. Report means/sample SD of ARI, NMI and runtime.
Default noise=0.1 is overridden by 0/0.15/0.4 in the noise sweep. Peaks use exp(-((u-c)/s)^2): early/late c=0.2/0.8, s=0.12; transient c=0.5, s=0.08 with opposite signs; oscillation sin(4*pi*u); flat template 0. Shift is uniform with endpoint clipping; amplitude is lognormal; stretch is monotone u**exp(U(-stretch,stretch)); missingness is independent. Truth is saved separately and not passed to clustering.
The truth is **phase-sensitive**. Early and late peaks have the same shifted shape, so DTW may consider them similar and reduce ARI; this does not automatically indicate a DP bug. DTW is not assumed superior to baselines. Example phase-perturbation results:
This is Member E's limited acceptance-check simulation, not the full A/D research benchmark, independent tuning, shape-based comparison or scale study. Merge with the formal team versions. Real enrichment cannot replace these experiments.
## 9. Acceptance checks and reproduction
Environment: Python 3.13.14 on Windows, a fresh .venv installed from requirements.txt with exact versions in requirements-lock.txt. Tests cover hand-computed/boundary DTW, window0=Euclidean, symmetry, constant-series Pearson, duplicate/unequal-time interpolation, clustering ties, Fisher-hypergeometric equivalence and BH correction.
Acceptance record:
Commands, exit codes and logs are in results/acceptance.json and results/acceptance_logs/. See [README.md](README.md) for original commands and contracts. The original real-data reproduction commands were:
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
''')
    print('Translated three standalone documentation files.')

if __name__=='__main__':main()
