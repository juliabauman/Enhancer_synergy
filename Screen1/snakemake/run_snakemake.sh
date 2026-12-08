#!/bin/bash
#SBATCH --job-name=screen1_snakemake
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=100G
#
# Screen 1: raw FASTQs -> count tables, using split-tap (https://github.com/juliabauman/split-tap).
# Run from Screen1/snakemake/ after: cp Screen1_snakemake_config.yaml config.yaml (and edit paths).
#   sbatch run_snakemake.sh

SPLIT_TAP=/path/to/split-tap

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate split-tap

# STAR index for the 30-gene cDNA reference
mkdir -p ref_files/STAR/cDNA_genome
STAR --runMode genomeGenerate \
    --genomeDir ref_files/STAR/cDNA_genome \
    --outFileNamePrefix ref_files/STAR/cDNA_genome/ \
    --genomeFastaFiles ref_files/STAR/cDNA_REF.fasta \
    --sjdbGTFfile ref_files/STAR/cDNA_REF.gtf \
    --sjdbOverhang 149 \
    --genomeSAindexNbases 5

# split-tap pipeline
snakemake \
    --snakefile $SPLIT_TAP/Snakefile \
    --configfile config.yaml \
    --config scripts_dir=$SPLIT_TAP/Scripts \
    --cores 8 \
    --rerun-incomplete
