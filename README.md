# OA01: anatomical transferability of cartilage zonal scores

Reproducibility materials for **Anatomical transferability of published cartilage zonal scores and consequences for catabolic transcript attribution**. Author: Yujia Wu, Wuhan University.

This is a **local release candidate (1.0.0-rc2)**. No public repository or archive DOI has been created. Original code is licensed under MIT and author-created derived results under CC BY 4.0; see LICENSE_DECISION.md for scope. Third-party licenses are included separately.

## What this package does

The pipeline recomputes the normal-cartilage microarray analysis, the Geo-seq QC-by-background branches, the two single-cell implementation checks, and the frozen seven-seed sensitivity analysis. It regenerates Figures 1–4 and Figure S1, their source tables, actual control-gene lists, and donor-level results. An automated comparison then checks these outputs against the frozen manuscript results.

Three data roles are kept separate:

| Data | Role | Independent units / processed observations |
|---|---|---|
| GSE39795 / GPL6244 | Normal human cartilage layers | 4 donors; 12 SZ/MZ/DZ microarrays |
| GSE254844 | Anatomically sampled cartilage tissue blocks | 4 OA donors; 6 complete regions and 18 region-layer summaries after the specified QC; one non-OA donor retained separately in output tables |
| GSE220243: GSM6797150, GSM6797157 | Paired scoring implementation checks | 2 selected libraries; 3,929 and 6,480 retained cells |

The anatomical evaluations use donors as independent units. Single-cell labels serve the implementation comparison. The tissue-block endpoint analyses describe transcript allocation on the stated expression scales.

## Quick start

Use Python **3.14.6** and the pinned scientific dependencies. Scrublet 0.2.3 is bundled with its MIT license; Scanpy's versioned scoring source and BSD license document the local scoring implementation.

From the package directory:

```text
python -m pip install -r requirements.txt
python fetch_inputs.py --dest ../oa01_inputs
python run.py --inputs ../oa01_inputs --output ../oa01_run
```

`run.py` can also be called by absolute path from another working directory. Output must be a new or empty directory; existing results are never overwritten. Keep the package's file names and directory structure intact. Chinese names in frozen records and intermediate tables preserve the original script dependencies; the runner creates those paths automatically.

`fetch_inputs.py` downloads the nine public files listed in `input_manifest.json`, verifies SHA-256 hashes, and skips files already verified. When an existing file or a new download differs from the frozen hash, it stops and identifies that file. It does not silently accept a changed annotation or matrix. GPL6244 is a live GEO annotation endpoint, so retain the exact annotation snapshot used in an archived run.

The local check reused the nine previously downloaded, hash-verified inputs. All nine download endpoints returned HTTP 200 in a HEAD check on 26 November 2026; the verified-file skip path was executed. Fresh downloading of all nine files was not repeated.

## Verification completed on 27 November 2026

The complete pipeline was run from outside the original project in a newly created output directory. Normal-array mapping, single-cell QC, all scoring branches, seven-seed results, and figures were calculated again from the processed public matrices.

- **78/78 comparisons passed:** 32 validation tables, 14 seven-seed CSV tables plus one score/label array archive, and 31 figure source tables.
- The maximum absolute numerical difference was **0.0**. The comparison permits absolute tolerance `1e-12`, relative tolerance `0`, and requires exact text, missingness, column order, and table shape.
- Figures 1–4 and S1 were regenerated in PNG, PDF, and editable SVG formats (15 files).
- All five regenerated PNG previews were pixel-identical to the frozen manuscript previews; see `verification/figure_pixel_comparison.json`.
- The nine computational/checking steps took approximately **135 seconds** on this machine, excluding input staging and subsequent packaging. Runtime will vary with hardware and environment.
- The run used the existing installed scientific Python environment. `verification/run_manifest.json` and `environment-lock.txt` record it. A fresh dependency installation and a second operating system have not been tested.

See `verification/summary.json` and `verification/table_comparison.csv`. These checks compare actual recomputed outputs with expected results; file copying or image byte identity is not the numerical verification criterion.

## Expected findings

| Check | Reproduced result |
|---|---|
| Normal donor-weighted matching | 33.3% before the LHFP alias correction; 41.7% after correction (seed 42 audit implementation) |
| OA matching across technical branches | 25.0% baseline; 25.0% QC-only; 20.8% background-only and QC-plus-background at seed 42 |
| Seven-seed paired MZ shifts | Direction changes across seeds; absolute mean/RMS ratios approximately 0.288, 0.382, and 0.123 for the normal library, OA library, and OA tissue comparison |
| OA SZ class availability | Absent for all four OA donors across seven seeds and both background specifications |
| OA surface contrasts | MMP13 and ADAMTS5 label-based SZ contrasts remain non-estimable (NE); anatomical comparisons are retained separately |

Missing categories produce NE contrasts, not numerical zero contrasts. Allocation shares and mean-expression differences are separate quantities. See the regenerated endpoint tables for scales and denominators.

## Files and execution order

| Path | Contents / use |
|---|---|
| `run.py` | Stages inputs in a new directory and executes the full analysis and verification |
| `fetch_inputs.py`, `input_manifest.json` | Input URLs, sizes, hashes, and download/skip logic |
| `code/` | Array, Geo-seq, single-cell, seven-seed, summary, plotting, and checking scripts |
| `metadata/` | Curated 124-column Geo-seq mapping and frozen identifier-reference records |
| `frozen/` | Original v1, v2, v2.1, and v3 plans/configurations; English index in `frozen/README.md` |
| `expected/` | Frozen comparison targets, kept separate from new calculation outputs |
| `third_party/` | Scrublet source; archived Scanpy scoring source; corresponding licenses |
| `reference_previews/` | Manuscript-version figure previews for orientation |
| `verification/` | Actual local verification reports and sanitized execution logs |
| `provenance/` | Packaging changes, original summary-script record, and endpoint checks |

The runner executes: pre-correction array mapping → corrected array mapping → single-cell QC/scoring → Geo-seq branches → seven-seed analysis → summaries → Figures 1, 2, 4 and S1 → multiseed Figure 3 → result comparison. The historical relative output directories are retained to preserve script behavior.

The original manuscript-copying section of the summary script has been replaced with exports from newly calculated controls and the frozen target-gene configuration. Numerical calculations and scientific assertions are unchanged. The documented alias-only comparison is reconstructed in its own directory with `aliases_addition={}`; it does not overwrite the frozen corrected configuration.

Two legacy prestudy files in `expected/prestudy/` support equality assertions in the Geo-seq script. They do not generate scores. Other expected outputs are read only by the final comparison. The metadata table's historical QC/endpoint columns are documented separately from the fresh matrix-derived calculations.

## Reading the generated results

Within the chosen run directory:

- `verification/summary.json`: overall pass/fail and manuscript-anchor checks.
- `verification/table_comparison.csv`: each compared file, dimensions, numerical difference, and any error.
- `outputs/OA01_论文修订_2026-11-20/analysis/`: seven-seed tables, actual controls, and score arrays.
- `outputs/OA01_论文修订_2026-11-20/source_tables/`: inputs underlying the figures.
- `outputs/OA01_论文修订_2026-11-20/figures/`: all regenerated figure files.
- `outputs/OA01_正式验证_v2_2026-11-18/`: regenerated validation/QC/identifier tables.
- `pre_identifier_correction/`: separately reconstructed pre-correction array results.
- `run_manifest.json`, `logs/`: environment, timings, and actual execution messages.

The frozen seeds are `0, 1, 2, 7, 42, 100, 20261118`. No additional seed, gene, threshold, or classifier selection is performed by this package.

## Sources and licensing

Public matrix and annotation sources, original data-generating studies, and software citations are listed in `DATA_SOURCES.md`. Input files total approximately 181 MiB. The full source matrices are downloaded separately; copyright-protected article PDFs and internal review correspondence are excluded.

Original code is licensed under MIT; author-created derived tables and results are licensed under CC BY 4.0. See LICENSE_DECISION.md for scope. Third-party source retains its included license. GEO/HGNC/GENCODE files retain their source terms and attribution. `CITATION.cff` describes this local candidate; add a genuine repository URL and archive DOI after publication. No placeholder DOI is presented as a real identifier.

## Manuscript v5 synchronization (27 November 2026)

Figure 1 uses descriptive labels instead of internal version identifiers. Figure 2B specifies mean log1p(CP10k) score. Figure code and reference previews are synchronized with manuscript v5. A complete independent-directory rerun passed all 78 comparisons against the unchanged numerical baseline; all five regenerated PNGs match their reference previews pixel for pixel. Input data, frozen plans, scoring rules and numerical targets are unchanged.
