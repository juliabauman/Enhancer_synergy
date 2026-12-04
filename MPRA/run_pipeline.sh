#!/usr/bin/env bash
# Run the MPRA analysis from demultiplexed FASTQs to enhancer activity and plots.
# Run from the repository root, inside the conda environment from environment.yaml:
#   conda activate mpra
#   bash run_pipeline.sh [threads]
#
# Expects:
#   data/dictionary_fastqs/  dictionary run, <library>_S*_R1_001.fastq.gz and _R2_
#   data/count_fastqs/       count run, <promoter>_{gDNA,RNA}{1,2}_S*_R1_001.fastq.gz
# Writes results/{dictionary,counts,expression,plots}/.
set -euo pipefail

THREADS="${1:-4}"

echo "== 1. enhancer-barcode dictionary"
python scripts/01_dictionary/build_dictionary.py \
    --reference reference/enhancers_dictionary.csv \
    --fastq-dir data/dictionary_fastqs \
    --outdir results/dictionary \
    --threads "$THREADS"

echo "== 2. barcode counts"
bash scripts/02_counts/counts_bcs_fast.sh \
    data/count_fastqs results/dictionary/enh_bc_dict.tsv results/counts "$THREADS"

echo "== 3. expression and enhancer activity"
python scripts/03_expression/compute_expression.py \
    --counts-dir results/counts/counts_per_sample \
    --outdir results/expression

echo "== 4. plots"
Rscript scripts/04_plots/MPRA_plots.R results/expression results/plots

echo "Done."
