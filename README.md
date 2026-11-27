# Enhancer_synergy

Analysis code for the enhancer-synergy CRISPRi screens.

- `Screen1/` - JB_ST_001
- `Screen2/` - JB_ST_002 (not yet added)

Large data files (pipeline outputs, matrices) are not in this repo; scripts read
them from paths set in a per-screen `config.yaml`. Small reference inputs live in
each screen's `reference/` folder.

## Screen1

`create_input_files.R` converts the snakemake pipeline's UMI count tables
(`combined_cDNA_counts.tsv`, `guide_counts.txt`, `guide_cDNA_counts.tsv`) into
SCEPTRE input files (`matrix.mtx`, `features.tsv`, `barcodes.tsv`,
`covariates.tsv`, `grna_target_data_frame.RDS`) for guide-positive cells
passing the knee/multiplet filters, plus `cell_knee_plot.pdf`.

Reference inputs (`Screen1/reference/`):
- `design.csv` - sublibrary and bio-replicate barcode assignments
- `grna_target_data_frame_sceptre.csv` - gRNA -> target (enhancer / gene) table
- `gene_to_ensembl.RDS` - cached gene symbol -> Ensembl ID map (avoids a biomaRt query)

Setup:

    cp Screen1/config.example.yaml Screen1/config.yaml   # then set home_path etc.

Run:

    Rscript Screen1/create_input_files.R [--final-cell-thresh N] [--output-dir DIR] ...

`Screen1/config.yaml` is picked up automatically (or pass `--config FILE`);
flags override config values. Run with `--help` for all flags.
