#!/usr/bin/env bash
# Count barcodes in each gDNA/RNA FASTQ against the enhancer-barcode dictionary.
# Usage (from the repository root):
#   scripts/02_counts/counts_bcs_fast.sh [fastq_dir] [dictionary] [output_dir] [threads]
# Requires GNU awk (gawk), pigz and GNU parallel.
# Samples whose counts file already exists in <output_dir>/counts_per_sample are skipped.

set -euo pipefail

FASTQ_DIR="${1:-data/count_fastqs}"
export BARCODES_FILE="${2:-results/dictionary/enh_bc_dict.tsv}"
RESULTS_DIR="${3:-results/counts}"
THREADS="${4:-4}"
export OUTPUT_DIR="$RESULTS_DIR/counts_per_sample"
mkdir -p "$OUTPUT_DIR"

process_one() {
    fq="$1"
    filename=$(basename "$fq")
    sample=$(echo "$filename" | sed -E 's/_S[0-9]{1,2}_R[0-9]_001\.fastq\.gz//')

    echo "Processing $sample..."

    # pigz decompresses faster than zcat; the awk below does O(1) hash lookups.
    pigz -dc "$fq" | \
    awk -v barcodes_file="$BARCODES_FILE" -v sample="$sample" \
        -v outdir="$OUTPUT_DIR" '
    BEGIN {
        bases = "ACGT"
        split(sample, sp, "_")
        prefix = sp[1]                            # promoter/library this FASTQ belongs to
        first = 1
        nref = 0
        while ((getline line < barcodes_file) > 0) {
            if (first) { first = 0; continue }   # skip header
            n = split(line, a, "\t")
            src = a[5]
            if (src == "GTSF1") src = "GTSF"      # reference label vs sample label
            # source-aware: only this library'"'"'s barcodes are eligible. Barcodes are
            # not unique across libraries -- 20 collide with conflicting enhancer
            # assignments -- so a global map both mis-assigns them and lets reads
            # bleed between libraries.
            if (src != prefix) { foreign_bc[a[1]] = 1; continue }
            bc2enh[a[1]] = a[2]                   # exact-match hash: barcode -> enhancer
            nref++
        }
        close(barcodes_file)
        if (nref == 0) {
            printf "ERROR: no reference barcodes with source %s\n", prefix > "/dev/stderr"
            fatal = 1
            exit 1
        }
        unmatched = 0
        foreign = 0
    }
    # only the sequence line of each FASTQ record
    NR % 4 == 2 {
        seq = substr($0, 1, 16)

        # 1) exact match (the common case) -- single O(1) lookup
        if (seq in bc2enh) { counts[seq]++; next }

        # 2) Hamming distance == 1: probe the 48 single-base neighbors.
        #    Counts are attributed to the canonical reference barcode, so
        #    sequencing errors collapse onto the true barcode.
        matched = 0
        for (i = 1; i <= 16 && !matched; i++) {
            c   = substr(seq, i, 1)
            pre = substr(seq, 1, i - 1)
            suf = substr(seq, i + 1)
            for (j = 1; j <= 4; j++) {
                b = substr(bases, j, 1)
                if (b == c) continue
                v = pre b suf
                if (v in bc2enh) { counts[v]++; matched = 1; break }
            }
        }
        if (!matched) {
            unmatched++
            # exact hit on another library'"'"'s barcode: cross-library bleed-through,
            # tracked separately from genuine junk as a contamination readout.
            if (seq in foreign_bc) foreign++
        }
    }
    END {
        if (fatal) exit 1
        outfile = outdir "/" sample "_counts.tsv"
        if (length(counts) == 0) {
            print sample "\tEMPTY\tEMPTY\t0" > outfile
        } else {
            for (bc in counts)
                print sample "\t" bc "\t" bc2enh[bc] "\t" counts[bc] > outfile
        }
        print sample "\t" unmatched "\t" foreign > outdir "/" sample "_unmatched.tsv"
    }
    '
    echo "  Done: $sample"
}

export -f process_one

find "$FASTQ_DIR" -maxdepth 1 -name "*.fastq.gz" ! -name "Undetermined_*" | \
parallel --env process_one -j "$THREADS" \
    'sample=$(basename {} | sed -E "s/_S[0-9]{1,2}_R[0-9]_001\.fastq\.gz//")
     if [ ! -f '"$OUTPUT_DIR"'/${sample}_counts.tsv ]; then
         process_one {}
     else
         echo "Skipping $sample"
     fi'

# Combine
echo -e "sample\tbarcode\tenhancer_match\tcount" > "$RESULTS_DIR/barcode_counts_gDNA_RNA.tsv"
cat "$OUTPUT_DIR"/*_counts.tsv >> "$RESULTS_DIR/barcode_counts_gDNA_RNA.tsv"

echo -e "sample\tunmatched_reads\tforeign_library_reads" > "$RESULTS_DIR/unmatched_counts.tsv"
cat "$OUTPUT_DIR"/*_unmatched.tsv >> "$RESULTS_DIR/unmatched_counts.tsv"

echo "Done. Output in $RESULTS_DIR/barcode_counts_gDNA_RNA.tsv and $RESULTS_DIR/unmatched_counts.tsv"
