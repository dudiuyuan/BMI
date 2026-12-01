# Project 11: biological validation and archived analyses

The working materials in this directory are in English. The language migration on 2026-11-30 translated documentation and report-generation strings, renamed five reports, and regenerated the two report PDFs. Expression data, distances, assignments, GO tables, permutation arrays and sensitivity results were retained unchanged.

| Directory | Purpose | Main report or entry point |
| --- | --- | --- |
| `go_annotation/` | Traceable UniProt GO retrieval for the Spellman 800 list | `README.md`, `fetch_spellman_go.py`, `verify_go.py` |
| `biological_validation_20261127/` | Four-method biological validation: Process/phase phi balloons, GO enrichment, permutation tests and initialization stability | `run_validation.py`, `verify.py` |
| `biological_validation_20261127/go_enrichment_20261124/` | Archived 6214-gene input, distance matrices, clustering, source snapshot and GO enrichment from the seven-method analysis | `analysis_report.md`, `verify_results.py` |
| `gene_case_study_20261129/` | Nearest genes, literature/BioGRID evidence, GSE4987 correlations and boundary diagnostics | `gene_cases_and_boundary_diagnostics.md`, `analyze.py`, `make_report.py` |
| `data/` | Original GEO files, platform annotation and Spellman reference data | Source manifests and reference files |
| `results/` | Results from the retired independent Member E workflow | Historical results, not current team-code assignments |
| `previouswork_20261026/` | English translations of the original delivery documentation | Historical README and Member_E_summary.md |
| `language_migration_20261130/` | Migration scripts, original file hashes, rename map and verification | `migration_verification.json` |

## Current report PDFs

- [Functional and phase validation](biological_validation_20261127/output/pdf/analysis_process_and_results_with_figures.pdf)
- [Gene cases and boundary diagnostics](gene_case_study_20261129/output/pdf/gene_cases_and_boundary_diagnostics_with_figures.pdf)

## Rebuild the English reports from existing results

```powershell
python -B language_migration_20261130/rebuild_reports.py
```

This reads saved statistical tables and refreshes report text and gene-case figures without rerunning clustering, enrichment or permutations. PDF export needs reportlab, pypdf and Pillow:

```powershell
python -B biological_validation_20261127/output/pdf/export_pdf.py
python -B gene_case_study_20261129/output/pdf/render_reportlab.py
```

Run the current four-method validation with `python -B biological_validation_20261127/run_validation.py`. It reads the archived expression table and the four selected distance matrices from the nested GO-enrichment directory. The original per-analysis reproduction commands in the archived reports describe their historical runs. The two independent saved-result checkers are:

```powershell
python -B biological_validation_20261127/go_enrichment_20261124/verify_results.py
python -B biological_validation_20261127/verify.py
```

## Provenance and language conversion

Original verification files describe their original runs. Their hashes are not silently relabelled as hashes of translated code. `language_migration_20261130/before_hashes.json` and `migration_verification.json` document the transition. The source snapshot retains the original computational definitions; descriptions and reporting strings are translated.

The original language-migration audit and one-time translation scripts refer to the workspace layout as it existed during that migration.

Historical external paths containing non-English directory names are kept semantically exact using JSON/Python Unicode escapes. No other team member's directory was renamed. These are provenance/path values, not untranslated report prose. Internal report references use the new English names.

After authorized cleanup and translation, analysis scripts compare a fresh per-run protection baseline, saved with a `_current.json` suffix; original protection snapshots remain historical records. Parameter selection, distances, clustering and statistical methods are unchanged. The biological-validation configuration's upstream hash is refreshed only for the language-serialization change to the upstream JSON; the migration audit retains its prior hash.

Archived documentation may refer to retired scripts and deleted test inputs. It is labelled historical and is not the current execution interface. Biological validation remains supporting evidence and does not replace the simulated benchmark.
