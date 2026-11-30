# UniProt GO long table for the Spellman 800 genes

This directory runs independently without altering existing expression analyses, clustering results or the user-provided GO.csv. It needs only the Python 3.10+ standard library, with no pip installation.

## Running the workflow

Run in PowerShell from any working directory:

```powershell
python D:\BMI\project11\lzy\lzy\go_annotation\fetch_spellman_go.py
```

The first run needs access to `https://rest.uniprot.org`. Later runs reuse SHA256-verified caches by default. For strict offline reconstruction:

```powershell
python D:\BMI\project11\lzy\lzy\go_annotation\fetch_spellman_go.py --offline
```

Use a new output directory when obtaining a future database release, avoiding a mixture with the existing cache:

```powershell
python D:\BMI\project11\lzy\lzy\go_annotation\fetch_spellman_go.py --output D:\BMI\project11\lzy\lzy\go_annotation\results_new
```

The default input is `../data/references/spellman800.csv`, relative to the script directory. The output includes an input snapshot, allowing reconstruction after moving the original project:

```powershell
python fetch_spellman_go.py --input results/spellman800_input.csv --output results --offline
```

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

```powershell
python D:\BMI\project11\lzy\lzy\go_annotation\verify_go.py
```

Verification is written to `results/verification.json`. These counts describe the supplied snapshot; a future update must use its new manifest.

Online queries may return updated data. For byte-identical reconstruction, use this input, script and complete raw cache with `--offline`. These are current UniProt annotations, not a snapshot of annotations available in 1998.

## Sources

- Spellman PT, Sherlock G, Zhang MQ, et al. (1998). Comprehensive identification of cell cycle-regulated genes of the yeast Saccharomyces cerevisiae by microarray hybridization. Molecular Biology of the Cell 9(12):3273–3297. https://doi.org/10.1091/mbc.9.12.3273
- Actual gene-list source: orf800.txt and CellCycle98.txt in Bioconductor yeastCC 1.50.0. Original project references are in `../data/references/`; orf800.Rd traces the list to the original CellCycle98.xls. https://bioconductor.org/packages/3.22/data/experiment/html/yeastCC.html
- UniProt REST API: https://www.uniprot.org/help/api_queries
- S288C reference proteome: https://www.uniprot.org/proteomes/UP000002311

The supplied `manifest.json` is authoritative for the database release, request URLs, retrieval times and hashes.
