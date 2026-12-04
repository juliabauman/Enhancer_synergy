#!/usr/bin/env python3
"""
Build the enhancer-barcode dictionary for the MPRA from the dictionary-sequencing run.

Read structure (per library = per promoter pool, one FASTQ pair each):
  R1: barcode (positions 1-16) followed by constant CTAGAGTCGG
  R2: enhancer insert, read from the 3' end (reverse complement of the oligo)

Steps, per library:
  1. Align R2 to the enhancer inserts (`Enhancer` column of the reference CSV) with
     bowtie2 --very-sensitive-local; keep the primary alignment of each read.
  2. Join each aligned read to its barcode (R1[0:16]) by read ID.
  3. Count reads per barcode and cluster barcodes with UMI-tools' directional method
     (edit distance 1). The most abundant barcode represents its cluster.
  4. Assign each cluster the enhancer supported by the majority of its reads (over
     all member barcodes). Clusters whose top two enhancers tie are dropped and
     written to <library>_ties.tsv.

Outputs (in --outdir):
  <library>_mapped.tsv          read_id, barcode, enhancer_match (one row per aligned read)
  <library>_clustered.tsv       one row per cluster, with majority details
  <library>_ties.tsv            clusters dropped for a tied majority
  enh_bc_dict.tsv        barcode, enhancer_match, read_count, cluster_size, source
                                (the reference used by the counting pipeline)
  dictionary_qc.tsv             per-library summary
  dictionary_element_stats.tsv  per-library, per-element reads and barcodes
  dictionary_qc.pdf             reads and barcodes per element, per library
"""

import argparse
import csv
import gzip
import os
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from umi_tools import UMIClusterer

# Promoters (each one library)
LIBRARIES = ["FTH1", "JUNB", "minP", "RPS9", "ESM1", "GTSF1"]


def load_references(path):
    """Return {element name: insert sequence} from the reference CSV.

    Some elements appear on more than one row with the same sequence; they are
    collapsed. A name listed twice with different sequences is an error.
    """
    refs = {}
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            name = row["target_enh"].strip()
            seq = row["Enhancer"].strip().upper()
            if not name or not seq:
                continue
            if name in refs and refs[name] != seq:
                sys.exit(f"ERROR: {name} listed with two different sequences in {path}")
            refs[name] = seq
    return refs


def build_index(refs, workdir):
    fasta = workdir / "references.fa"
    with open(fasta, "w") as f:
        for name, seq in refs.items():
            f.write(f">{name}\n{seq}\n")
    prefix = str(workdir / "references")
    subprocess.run(["bowtie2-build", "-q", str(fasta), prefix], check=True)
    return prefix


def align(r2_path, index_prefix, threads):
    """Align R2 single-end; return ({read_id: element}, bowtie2 summary)."""
    cmd = ["bowtie2", "-x", index_prefix, "-U", str(r2_path), "-p", str(threads),
           "--no-unal", "--very-sensitive-local", "--no-hd"]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    hits = {}
    for line in proc.stdout:
        f = line.split("\t", 3)
        flag = int(f[1])
        if flag & (4 | 256 | 2048):  # unmapped, secondary, supplementary
            continue
        hits[f[0]] = f[2]
    summary = proc.stderr.read()
    if proc.wait() != 0:
        sys.exit(f"ERROR: bowtie2 failed on {r2_path}:\n{summary}")
    return hits, summary


def join_barcodes(r1_path, hits, bc_len):
    """Return a list of (read_id, barcode, element) for aligned reads."""
    rows = []
    with gzip.open(r1_path, "rt") as f:
        for i, line in enumerate(f):
            if i % 4 == 0:
                read_id = line[1:].split(None, 1)[0]
            elif i % 4 == 1 and read_id in hits:
                rows.append((read_id, line[:bc_len], hits[read_id]))
    return rows


def cluster(mapped):
    """Directional clustering + majority vote. Returns (clusters df, ties df)."""
    reads_per_bc = Counter(mapped["barcode"])
    elem_per_bc = defaultdict(Counter)
    for bc, elem in zip(mapped["barcode"], mapped["enhancer_match"]):
        elem_per_bc[bc][elem] += 1

    # deterministic input order: most reads first, then barcode
    umis = {bc.encode(): n for bc, n in
            sorted(reads_per_bc.items(), key=lambda x: (-x[1], x[0]))}
    clusters = UMIClusterer(cluster_method="directional")(umis, threshold=1)

    rows, ties = [], []
    for members in clusters:
        members = [m.decode() for m in members]
        votes = Counter()
        for bc in members:
            votes.update(elem_per_bc[bc])
        ranked = sorted(votes.items(), key=lambda x: (-x[1], x[0]))
        n_reads = sum(votes.values())
        rec = {
            # representative: most reads, ties broken alphabetically
            "barcode": min(members, key=lambda b: (-reads_per_bc[b], b)),
            "read_count": n_reads,
            "cluster_size": len(members),
            "n_enhancers": len(ranked),
            "majority_fraction": round(ranked[0][1] / n_reads, 4),
            "votes": ";".join(f"{e}:{n}" for e, n in ranked),
        }
        if len(ranked) > 1 and ranked[0][1] == ranked[1][1]:
            ties.append(rec)
        else:
            rows.append({"enhancer_match": ranked[0][0], **rec})
    cols = ["barcode", "enhancer_match", "read_count", "cluster_size",
            "n_enhancers", "majority_fraction", "votes"]
    clusters_df = pd.DataFrame(rows, columns=cols).sort_values("barcode", ignore_index=True)
    ties_df = pd.DataFrame(ties, columns=[c for c in cols if c != "enhancer_match"]).sort_values("barcode", ignore_index=True)
    return clusters_df, ties_df


def ninety_ten(values):
    return float(np.percentile(values, 90) / np.percentile(values, 10))


def plot_qc(stats, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    libs = list(dict.fromkeys(stats["library"]))
    fig, axes = plt.subplots(2, len(libs), figsize=(3 * len(libs), 6), squeeze=False)
    for j, lib in enumerate(libs):
        s = stats[stats["library"] == lib]
        axes[0, j].hist(s["reads"], bins=40)
        axes[0, j].set_title(lib)
        axes[1, j].hist(s["barcodes"], bins=40)
        axes[1, j].set_xlabel("per element")
    axes[0, 0].set_ylabel("elements\n(reads per element)")
    axes[1, 0].set_ylabel("elements\n(barcodes per element)")
    fig.tight_layout()
    fig.savefig(path)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--reference", default="reference/enhancers_dictionary.csv")
    p.add_argument("--fastq-dir", default="data/dictionary_fastqs",
                   help="directory with <library>_S*_R1/R2_001.fastq.gz")
    p.add_argument("--outdir", default="results/dictionary")
    p.add_argument("--libraries", nargs="+", default=LIBRARIES)
    p.add_argument("--barcode-length", type=int, default=16)
    p.add_argument("--threads", type=int, default=1, help="bowtie2 threads")
    args = p.parse_args()

    # UMI-tools iterates over sets of barcodes, whose order depends on Python's per-process
    # hash seed. Fix the seed so clustering is identical from run to run.
    if os.environ.get("PYTHONHASHSEED") != "0":
        os.environ["PYTHONHASHSEED"] = "0"
        os.execv(sys.executable, [sys.executable] + sys.argv)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    refs = load_references(args.reference)
    print(f"Loaded {len(refs)} unique elements from {args.reference}", flush=True)

    combined, qc, elem_stats = [], [], []
    with tempfile.TemporaryDirectory() as tmp:
        index = build_index(refs, Path(tmp))
        for lib in args.libraries:
            r1 = sorted(Path(args.fastq_dir).glob(f"{lib}_S*_R1_001.fastq.gz"))
            r2 = sorted(Path(args.fastq_dir).glob(f"{lib}_S*_R2_001.fastq.gz"))
            if len(r1) != 1 or len(r2) != 1:
                sys.exit(f"ERROR: expected one R1 and one R2 for {lib} in {args.fastq_dir}")
            print(f"\n== {lib}: {r2[0].name}", flush=True)

            hits, summary = align(r2[0], index, args.threads)
            print(summary.strip(), flush=True)
            n_reads = int(summary.split()[0])

            mapped = pd.DataFrame(join_barcodes(r1[0], hits, args.barcode_length),
                                  columns=["read_id", "barcode", "enhancer_match"])
            mapped.to_csv(outdir / f"{lib}_mapped.tsv", sep="\t", index=False)

            clusters, ties = cluster(mapped)
            clusters.to_csv(outdir / f"{lib}_clustered.tsv", sep="\t", index=False)
            ties.to_csv(outdir / f"{lib}_ties.tsv", sep="\t", index=False)
            combined.append(clusters[["barcode", "enhancer_match", "read_count", "cluster_size"]]
                            .assign(source=lib))

            reads_per_elem = mapped["enhancer_match"].value_counts()
            bcs_per_elem = clusters["enhancer_match"].value_counts()
            elem_stats.append(pd.DataFrame({
                "library": lib,
                "element": sorted(refs),
                "reads": [int(reads_per_elem.get(e, 0)) for e in sorted(refs)],
                "barcodes": [int(bcs_per_elem.get(e, 0)) for e in sorted(refs)],
            }))
            qc.append({
                "library": lib,
                "reads": n_reads,
                "aligned_reads": len(hits),
                "aligned_frac": round(len(hits) / n_reads, 4),
                "unique_barcodes": mapped["barcode"].nunique(),
                "clusters": len(clusters) + len(ties),
                "clusters_kept": len(clusters),
                "clusters_tied_dropped": len(ties),
                "clusters_multi_enhancer": int((clusters["n_enhancers"] > 1).sum()),
                "elements_detected": int((reads_per_elem > 0).sum()),
                "elements_total": len(refs),
                "min_reads_per_element": int(reads_per_elem.min()),
                "reads_90_10_ratio": round(ninety_ten(reads_per_elem.values), 3),
                "min_barcodes_per_element": int(bcs_per_elem.min()),
                "median_barcodes_per_element": float(bcs_per_elem.median()),
            })
            print(f"  {len(mapped)} reads with barcodes -> {qc[-1]['unique_barcodes']} unique barcodes "
                  f"-> {len(clusters)} clusters kept, {len(ties)} tied", flush=True)

    pd.concat(combined).to_csv(outdir / "enh_bc_dict.tsv", sep="\t", index=False)
    qc = pd.DataFrame(qc)
    qc.to_csv(outdir / "dictionary_qc.tsv", sep="\t", index=False)
    elem_stats = pd.concat(elem_stats)
    elem_stats.to_csv(outdir / "dictionary_element_stats.tsv", sep="\t", index=False)
    plot_qc(elem_stats[elem_stats["reads"] > 0], outdir / "dictionary_qc.pdf")
    print("\n" + qc.to_string(index=False))
    print(f"\nWrote {outdir / 'enh_bc_dict.tsv'}")


if __name__ == "__main__":
    main()
