# Enhancer_synergy

Analysis code for Bauman et al, including CRISPRi screens, power analyses, enhancer MPRA, and ENCODE-rE2G modeling.

- `Screen1/`
- `Screen2/`
- `MPRA/`
- `ENCODE_rE2G/`: enhancer–enhancer contact features for ENCODE-rE2G (see `ENCODE_rE2G/README.md`)

Large data files (pipeline outputs, matrices) are not in this repo; scripts take
their locations as command-line flags (or a per-screen `config.yaml`). Small
reference inputs live in each screen's `reference/` folder.

## Screen1

Two steps, starting from the snakemake pipeline's count tables:

1. `create_input_files.R` converts the UMI count tables
   (`combined_cDNA_counts.tsv`, `guide_counts.txt`, `guide_cDNA_counts.tsv`) into
   SCEPTRE input files (`matrix.mtx`, `features.tsv`, `barcodes.tsv`,
   `covariates.tsv`, `grna_target_data_frame.RDS`) for guide-positive cells
   passing the knee/multiplet filters, plus `cell_knee_plot.pdf`.
2. `run_sceptre.R` runs the high-MOI cis analysis on those files, pooled by
   target (`cis/`) and per guide (`cis_singleton/`).

Reference inputs (`Screen1/reference/`):
- `design.csv` - sublibrary and bio-replicate barcode assignments
- `grna_target_data_frame_sceptre.csv` - gRNA -> target (enhancer / gene) table
- `gene_to_ensembl.RDS` - cached gene symbol -> Ensembl ID map (avoids a biomaRt query)

R packages: dplyr, tidyr, Matrix, ggplot2, biomaRt, optparse, yaml, sceptre.

Run:

    Rscript Screen1/create_input_files.R --input-dir COUNTS_DIR --output-dir MATRIX_DIR
    Rscript Screen1/run_sceptre.R --matrix-dir MATRIX_DIR --out-dir RESULTS_DIR

For `create_input_files.R`, the flags can instead go in `Screen1/config.yaml`
(`cp Screen1/config.example.yaml Screen1/config.yaml`), which is picked up
automatically (or pass `--config FILE`); flags override config values. Run either
script with `--help` for all flags.
