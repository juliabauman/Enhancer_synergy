#!/bin/bash
#SBATCH --job-name=screen1_snakemake
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=100G
#SBATCH --output=run_snakemake-%j.out
#
# Screen 1: raw FASTQs -> count tables (combined_cDNA_counts.tsv, guide_counts.txt,
# guide_cDNA_counts.tsv; the inputs to ../create_input_files.R), using the split-tap
# pipeline (https://github.com/juliabauman/split-tap).
#
#   1. Builds the STAR index for the 30-gene cDNA reference (ref_files/STAR/cDNA_genome),
#      if it doesn't exist yet.
#   2. Runs snakemake.
#
# One-time setup, from Screen1/snakemake/:
#   - git clone https://github.com/juliabauman/split-tap.git   (anywhere)
#     conda env create -f split-tap/environment.yml            (env "split-tap"; also needs snakemake)
#     split-pipe v1.1.1 must be installed in that env (request from Parse support)
#   - cp Screen1_snakemake_config.yaml config.yaml, then set data_dir, output_dir, genome_dir
#
# Run, from Screen1/snakemake/:
#   sbatch run_snakemake.sh /path/to/split-tap          # add -n as a 2nd arg for a dry run
#
# All rules run inside this one job (snakemake --cores = allocated CPUs). STAR and the
# pipeline's rules load Sherlock modules (ml star, ml samtools, ...).

set -euo pipefail

SPLIT_TAP=$(readlink -f "${1:?usage: sbatch run_snakemake.sh /path/to/split-tap [extra snakemake args]}")
shift
[[ -f $SPLIT_TAP/Snakefile ]] || { echo "No Snakefile in $SPLIT_TAP" >&2; exit 1; }

cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
[[ -f config.yaml ]] || {
    echo "Missing config.yaml here: cp Screen1_snakemake_config.yaml config.yaml and edit paths" >&2; exit 1; }

REF=ref_files/STAR
STAR_INDEX=$REF/cDNA_genome   # = star_genome_dir in Screen1_snakemake_config.yaml

## 1. STAR index (exact settings used for the published Screen 1 reprocessing)
if [[ ! -f $STAR_INDEX/SA ]]; then
    # The GTF must be tab-delimited, or STAR silently loads 0 transcripts.
    if awk -F'\t' 'NF != 9 { bad = 1 } END { exit !bad }' $REF/cDNA_REF.gtf; then
        echo "ERROR: $REF/cDNA_REF.gtf is not 9 tab-separated columns per line" >&2; exit 1
    fi

    ml purge
    ml biology star/2.7.10b
    mkdir -p $STAR_INDEX

    # --genomeSAindexNbases 5 = min(14, log2(5892)/2 - 1) for this 5,892 bp reference
    #   (the default 14 is for full genomes and gives a needlessly huge index).
    # --sjdbOverhang 149 = read length (150) - 1.
    STAR \
        --runMode genomeGenerate \
        --runThreadN "${SLURM_CPUS_PER_TASK:-2}" \
        --genomeDir $STAR_INDEX \
        --outFileNamePrefix $STAR_INDEX/ \
        --genomeFastaFiles $REF/cDNA_REF.fasta \
        --sjdbGTFfile $REF/cDNA_REF.gtf \
        --sjdbOverhang 149 \
        --genomeSAindexNbases 5

    echo "=== GTF parse check (expect 30 transcripts / 30 exons) ==="
    grep -A2 'found:' $STAR_INDEX/Log.out
    ml purge
else
    echo "Using existing STAR index: $STAR_INDEX"
fi

## 2. split-tap pipeline
ml R   # create_knee_plot.R

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate split-tap

# Relative paths in config.yaml (ref_files/...) resolve against this directory;
# the pipeline's own scripts are taken from the split-tap clone.
snakemake \
    --snakefile "$SPLIT_TAP/Snakefile" \
    --configfile config.yaml \
    --config scripts_dir="$SPLIT_TAP/Scripts" \
    --cores "${SLURM_CPUS_PER_TASK:-8}" \
    --rerun-incomplete \
    "$@"
