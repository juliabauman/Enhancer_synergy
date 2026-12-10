#!/bin/bash

# Run with R/4.2.0

# Run from the root containing counts/ and reference/. SCRIPT_DIR is where
# these R scripts live (defaults to the run directory). Paths are made absolute
# so they don't depend on how each script resolves relative paths.
RUN_DIR=$(pwd)
SCRIPT_DIR=${SCRIPT_DIR:-$RUN_DIR}
OUT=$RUN_DIR/results

Rscript $SCRIPT_DIR/create_input_files.R \
       --home-path $RUN_DIR \
       --input-dir $RUN_DIR/counts \
       --output-dir $RUN_DIR/matrix_files \
       --plot-dir $RUN_DIR/plots \
       --design-file $RUN_DIR/reference/design.csv \
       --gene-to-ensembl-rds $RUN_DIR/reference/gene_to_ensembl.RDS \
       --grna-targets-file $RUN_DIR/reference/grna_target_data_frame.csv \
       --cell-thresh 750000

# Target level enhancer analysis: Used for single v dual perturbation effect size viz
Rscript $SCRIPT_DIR/int_term_LRT.R \
  --indir $RUN_DIR/matrix_files \
  --gene-map $RUN_DIR/reference/gene_to_ensembl.RDS \
  --out $OUT/target_level \
  --match-level element --skip-genes PIM1,MYC # PIM1 not captured; MYC cells are dropped from the matrix

# Guide level enhancer & interactions analysis: Used for main synergy results
Rscript $SCRIPT_DIR/int_term_LRT.R \
  --indir $RUN_DIR/matrix_files \
  --gene-map $RUN_DIR/reference/gene_to_ensembl.RDS \
  --out $OUT/guide_level \
  --match-level guide --skip-genes PIM1,MYC

# Observed vs additive/multiplicative expectations (element and guide level)
Rscript $SCRIPT_DIR/obs_vs_expected.R \
  --indir $RUN_DIR/matrix_files \
  --gene-map $RUN_DIR/reference/gene_to_ensembl.RDS \
  --out $OUT/obs_vs_expected \
  --match-level element --skip-genes PIM1,MYC

Rscript $SCRIPT_DIR/obs_vs_expected.R \
  --indir $RUN_DIR/matrix_files \
  --gene-map $RUN_DIR/reference/gene_to_ensembl.RDS \
  --out $OUT/obs_vs_expected/guide_level \
  --match-level guide --skip-genes PIM1,MYC

# Guide-level additive-vs-multiplicative AIC
Rscript $SCRIPT_DIR/addmult_aic.R \
  --indir $RUN_DIR/matrix_files \
  --gene-map $RUN_DIR/reference/gene_to_ensembl.RDS \
  --out $OUT/AIC/guide_level \
  --skip-genes PIM1,MYC

# Supp. plots - observed v expected under add/mult


# Figures
Rscript $SCRIPT_DIR/plots.R
