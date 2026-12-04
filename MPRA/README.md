# Enhancer–promoter MPRA: analysis code

Code and reference inputs to go from demultiplexed FASTQs to enhancer activity
estimates. Raw sequencing data are not included; they are on GEO (see "Input data").

## Quick start

```bash
conda env create -f environment.yaml
conda activate mpra
# place FASTQs as described under "Input data", then, from this directory:
bash run_pipeline.sh 4        # 4 = threads
```

All paths are relative to this directory. Outputs go to `results/`.

## Layout

```
run_pipeline.sh             runs steps 1-4 in order
environment.yaml            conda environment (environment.lock.txt: exact versions)
reference/
  enhancers_dictionary.csv          oligo library, used as the alignment reference
                                    (105 unique elements incl. neg_ctl_1-11, pos_ctl_1-2;
                                    SLC25A37_enh1-3 are listed twice, identical sequences)
scripts/
  01_dictionary/   build_dictionary.py
  02_counts/       counts_bcs_fast.sh
  03_expression/   compute_expression.py
  04_plots/        MPRA_plots.R
```

## Input data

```
data/dictionary_fastqs/   dictionary run: {FTH1,JUNB,minP,RPS9,ESM1,GTSF1}_S*_R1_001.fastq.gz and _R2_
data/count_fastqs/        count run: {ESM1,FTH1,GTSF,JUNB,minP,RPS9}_{gDNA,RNA}{1,2}_S*_R1_001.fastq.gz
```

Download the FASTQs from GEO (accession GSE358339) and place the dictionary-run
files (`*_R1_001.fastq.gz` + `*_R2_001.fastq.gz`, 6 libraries) in `data/dictionary_fastqs/`
and the count-run files (24 libraries) in `data/count_fastqs/`. File names are used as is:
they must start with the promoter (and, for counts, the library), as above.

## Pipeline

Six promoter pools (ESM1, FTH1, GTSF1/GTSF, JUNB, minP, RPS9), each cloned with the
same enhancer library and processed separately.

**1. Dictionary** — `build_dictionary.py` (MiSeq run 260306_M00653_0499).
R1 = barcode (16 nt) + `CTAGAGTCGG`; R2 = enhancer, read from the 3' end.
Per pool: aligns R2 to the enhancer inserts with bowtie2 `--very-sensitive-local`
(primary alignment), joins to R1[1:16] by read ID, clusters barcodes with UMI-tools
directional (edit distance 1), and assigns each cluster the enhancer supported by the
majority of its reads (ties dropped; representative barcode = most reads, then
alphabetical; output is reproducible run to run). Output: `results/dictionary/enh_bc_dict.tsv`
(barcode, enhancer_match, read_count, cluster_size, source) plus QC tables and plots.

**2. Counts** — `counts_bcs_fast.sh` (NextSeq run 260707_NB551514_0485).
Per FASTQ, the first 16 nt are matched to that pool's dictionary barcodes, exactly or at
Hamming distance 1. Output: `results/counts/counts_per_sample/`, `barcode_counts_gDNA_RNA.tsv`
(all samples combined), `unmatched_counts.tsv`. Samples that already have a counts file are skipped.

**3. Expression** — `compute_expression.py` (method in its docstring).
CPM normalisation, DNA ≥ 1 CPM filter, log2((RNA+0.1)/DNA) per barcode, per-pair median,
centred on minP × negative controls; pairs need ≥ 5 barcodes. neg_ctl_9 is excluded from
the baseline (rationale in the script). Output: `results/expression/`
(`pair_expression_{pooled,by_replicate}.tsv`: per promoter × enhancer pair;
`enhancer_activity_{pooled,by_replicate}.tsv`: per enhancer).

**4. Plots** — `MPRA_plots.R`. Output: `results/plots/`.

Each script can also be run on its own; see the usage line at the top of each
(`--help` for the Python scripts).
