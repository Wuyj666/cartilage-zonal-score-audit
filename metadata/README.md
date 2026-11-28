# Input metadata

GeoSeq_sample_mapping.csv preserves the 124-column mapping from the frozen prestudy. Donor grouping is supported by Fan supplementary Table 1 and GSM titles. Original region identifiers are retained; WB/NWB direction remains unresolved. Age/sex discrepancies do not establish donor reassignment. Rep labels do not establish independent donors or identify the precise technical-repeat type. The pipeline aggregates within donor-region-layer and does not repair these labels from expression.

The table also contains historical library totals and endpoint summaries. Fresh matrix processing recomputes library QC and all scoring/endpoint outputs. These historical summary columns are not substitutes for matrix recomputation.

HGNC JSON files are dated frozen responses from https://rest.genenames.org/fetch/symbol/{symbol}. gencode_target_gene_records.txt contains the DKK1/BGLAP gene records extracted from GENCODE v26lift37: https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_26/GRCh37_mapping/gencode.v26lift37.annotation.gtf.gz . These small annotation snapshots are retained for deterministic identifier checks.
