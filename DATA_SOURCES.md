# Data and software provenance

## Public data

1. **Normal anatomical layers:** [GSE39795](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE39795), with [GPL6244](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL6244) probe annotation. Grogan SP et al. Zone-specific gene expression patterns in articular cartilage. *Arthritis Rheum*. 2013;65:418–428. https://doi.org/10.1002/art.37760
2. **Geo-seq tissue blocks:** [GSE254844](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE254844). Fan Y et al. Unveiling inflammatory and prehypertrophic cell populations as key contributors to knee cartilage degeneration in osteoarthritis using multi-omics data integration. *Ann Rheum Dis*. 2024;83:926–944. https://doi.org/10.1136/ard-2023-224420 . The curated sample table retains original region IDs; age/sex conflicts and unresolved WB/NWB direction are documented in `metadata/README.md`.
3. **Single-cell implementation libraries:** [GSE220243](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE220243), specifically GSM6797150 (CartNorm3) and GSM6797157 (CartOA4). Swahn H et al. Senescent cell population with ZEB1 transcription factor as its main regulator promotes osteoarthritis in cartilage and meniscus. *Ann Rheum Dis*. 2023;82:403–415. https://doi.org/10.1136/ard-2022-223227

Exact matrix/annotation URLs and SHA-256 hashes are recorded in `input_manifest.json`. The original files are public processed matrices; this package does not realign sequencing reads or recompute microarray RMA from CEL files.

## Published scoring and software

- Kim Y, Jung G, Han S. Single-Cell Transcriptomic Profiling Reveals Superficial Zone Chondrocytes as a Catabolic and Senescent Focus in Osteoarthritis Cartilage. *Cartilage*. 2026. https://doi.org/10.1177/19476035261481078 . The fixed target sets and documented implementation assumptions are in the frozen v2 records.
- Scanpy 1.11.5 `score_genes`: https://github.com/scverse/scanpy/blob/1.11.5/src/scanpy/tools/_score_genes.py . The archived implementation defines the binning/control logic reproduced locally. Source and BSD-3-Clause license are in `third_party/`.
- Wolock SL, Lopez R, Klein AM. Scrublet: Computational Identification of Cell Doublets in Single-Cell Transcriptomic Data. *Cell Syst*. 2019;8:281–291.e9. https://doi.org/10.1016/j.cels.2018.11.005 . Bundled implementation: Scrublet 0.2.3, MIT license, https://github.com/swolock/scrublet .
- HGNC identifier records: https://rest.genenames.org/fetch/symbol/LHFPL6 (and DKK1, BGLAP, SNORC); frozen responses are provided in `metadata/`.
- GENCODE v26lift37: https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_26/GRCh37_mapping/gencode.v26lift37.annotation.gtf.gz . Only the two necessary gene records are retained in `metadata/gencode_target_gene_records.txt`.

Please cite the original data-generating studies and software when reusing these materials. Source terms govern upstream data; a future license for original OA01 scripts/derived tables will not replace those terms.
