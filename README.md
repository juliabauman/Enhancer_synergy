# Enhancer_synergy

Analysis code for the enhancer-synergy CRISPRi screens.

- `Screen1/` - JB_ST_001
- `Screen2/` - JB_ST_002 (not yet added)

## Screen1

`create_input_files.R` converts the snakemake pipeline's UMI count tables
(`combined_cDNA_counts.tsv`, `guide_counts.txt`, `guide_cDNA_counts.tsv`) into
SCEPTRE input files (`matrix.mtx`, `features.tsv`, `barcodes.tsv`,
`covariates.tsv`, `grna_target_data_frame.RDS`) for guide-positive cells
passing the knee/multiplet filters.

    Rscript Screen1/create_input_files.R [--final-cell-thresh N] [--output-dir DIR] ...

Paths default to the JB_ST_001/final_reprocess layout on Oak; run with `--help` for all flags.
