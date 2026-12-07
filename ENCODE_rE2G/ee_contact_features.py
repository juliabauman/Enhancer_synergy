#!/usr/bin/env python3
"""
Enhancer-enhancer (E-E) Hi-C contact features for ENCODE-rE2G.

For every candidate element e of gene g (one row per element-gene pair, no score
filter), sum the Hi-C contact between e and its "partner" enhancers:

    ee_obs_p05_sum(e, g) = sum_{p in P(e,g)} contact(e, p)

Partners P(e,g) are the other candidate elements of g that
  * have an ENCODE-rE2G score >= --partner-threshold (default 0.5) for g,
  * are not promoter-class elements (--exclude-class, default "promoter"),
  * lie >= --exclude-partner-tss-dist bp (default 5000) from g's TSS, and
  * have midpoints >= --min-distance bp (default 5000) from e.
contact(e,p) is the observed Hi-C value (--norm, default SCALE) between the
--resolution bins (default 5 kb) containing the element midpoints; missing -> 0.

Optional modifiers (the variants used in the manuscript):
  --max-candidate-tss-dist N  only compute feature for e within N bp of g's TSS
  --max-partner-cand-dist N   only count partners within N bp of e
  --partners-any-gene         draw partners from every element predicted (score >=
                              --partner-threshold) for ANY gene, not only g
  --emit-abc                  also emit ee_abc_p05_sum = sum_p A(p) * C'(e,p), where
                              A = ABC activity (--abc-activity-col) and C' is contact
                              normalized as in ABC: observed / chromosome mean row sum,
                              power-law rescaled to a reference gamma. ABC's power-law
                              pseudocount is NOT added (the feature is a plain sum).

Output (TSV): chr start end TargetGene ee_obs_p05_sum [ee_abc_p05_sum]
The column suffix tracks --partner-threshold (0.5 -> "p05").

Inputs come from the base ENCODE-rE2G prediction run: encode_e2g_predictions.tsv.gz
(needs chr, start, end, TargetGene, class, distanceToTSS, TargetGeneTSS and the score
column) and, for --emit-abc (the activity-weighted version of the contact feature) only, 
ABC's Neighborhoods/EnhancerList.txt.
"""

import argparse
import os
import sys
from collections import defaultdict
import numpy as np
import pandas as pd
import hicstraw


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--predictions", required=True,
                   help="encode_e2g_predictions.tsv.gz from an ENCODE-rE2G prediction run.")
    p.add_argument("--hic-file", required=True, help="Path to the .hic file.")
    p.add_argument("--output", required=True, help="Output .tsv.")
    p.add_argument("--enhancer-list", default=None,
                   help="ABC Neighborhoods/EnhancerList.txt (required with --emit-abc).")
    p.add_argument("--resolution", type=int, default=5000,
                   help="Hi-C bin size in bp (default: 5000).")
    p.add_argument("--norm", default="SCALE", help="Hi-C normalization (default: SCALE).")
    p.add_argument("--score-col", default="ENCODE-rE2G.Score",
                   help="Prediction score column (default: ENCODE-rE2G.Score).")
    p.add_argument("--query-threshold", type=float, default=0.0,
                   help="Emit rows for candidates with score >= this (default: 0 = all).")
    p.add_argument("--partner-threshold", type=float, default=0.5,
                   help="Partners need score >= this (default: 0.5).")
    p.add_argument("--min-distance", type=int, default=5000,
                   help="Minimum candidate-partner midpoint distance in bp (default: 5000).")
    p.add_argument("--exclude-class", default="promoter",
                   help="Comma-separated 'class' values dropped as candidates and partners "
                        "(default: promoter; '' keeps all).")
    p.add_argument("--exclude-partner-tss-dist", type=int, default=5000,
                   help="Drop partners within this many bp of the target TSS "
                        "(default: 5000; 0 disables).")
    p.add_argument("--max-candidate-tss-dist", type=int, default=0,
                   help="Feature = 0 for candidates farther than this from the TSS (0 = off).")
    p.add_argument("--max-partner-cand-dist", type=int, default=0,
                   help="Only count partners within this many bp of the candidate (0 = off).")
    p.add_argument("--partners-any-gene", action="store_true",
                   help="Partners = elements with score >= --partner-threshold for any gene.")
    p.add_argument("--emit-abc", action="store_true",
                   help="Also emit the ABC-style activity x contact sum (ee_abc_p05_sum).")
    p.add_argument("--abc-activity-col", default="activity_base",
                   help="EnhancerList activity column for --emit-abc (default: activity_base).")
    p.add_argument("--hic-gamma", type=float, default=1.024238616787792,
                   help="Power-law gamma of the input Hi-C (ABC default).")
    p.add_argument("--hic-scale", type=float, default=5.9594510043736655,
                   help="Power-law scale of the input Hi-C (ABC default).")
    p.add_argument("--hic-gamma-reference", type=float, default=0.87,
                   help="Reference gamma for power-law rescaling (ABC default 0.87).")
    p.add_argument("--chrom", default=None, help="Restrict to one chromosome (testing).")
    a = p.parse_args()
    if a.emit_abc and not a.enhancer_list:
        p.error("--emit-abc requires --enhancer-list")
    if a.emit_abc and a.partners_any_gene:
        p.error("--emit-abc and --partners-any-gene cannot be combined")
    return a


def get_powerlaw_at_distance(distances, gamma, scale, min_distance=5000):
    """Copy of ABC workflow/scripts/hic.py:get_powerlaw_at_distance."""
    distances = np.clip(distances, min_distance, np.inf)
    return np.exp(scale + -1.0 * gamma * np.log(distances + 1))


def compute_row_mean(matrix_object, chrom_size, resolution, num_rows=8000):
    """Mean Hi-C row sum for one chromosome, computed as in ABC predictor.py
    (records straddling a chunk boundary are counted once)."""
    bin_sums = defaultdict(float)
    step_size = num_rows * resolution
    for start in range(0, chrom_size, step_size):
        end = start + step_size - resolution
        for r in matrix_object.getRecords(start, end, 0, chrom_size):
            value = r.counts
            if r.binX < start or r.binY > end:
                value /= 2.0
            bin_sums[r.binX] += value
            if r.binX != r.binY:
                bin_sums[r.binY] += value
    return float(np.mean(list(bin_sums.values())))


def submatrix(matrix, u_bins, pos):
    """Dense symmetric contact matrix over the sorted distinct bins u_bins."""
    D = np.zeros((len(u_bins), len(u_bins)), dtype=np.float64)
    lo, hi = int(u_bins[0]), int(u_bins[-1])
    for r in matrix.getRecords(lo, hi, lo, hi):
        ix, iy = pos.get(r.binX), pos.get(r.binY)
        if ix is not None and iy is not None:
            D[ix, iy] = r.counts
            D[iy, ix] = r.counts
    return D


def main():
    args = parse_args()
    res = args.resolution
    pt_tag = ("%g" % args.partner_threshold).replace("0.", "0")  # 0.5 -> "05"
    col_obs = f"ee_obs_p{pt_tag}_sum"
    col_abc = f"ee_abc_p{pt_tag}_sum"
    feature_cols = [col_obs] + ([col_abc] if args.emit_abc else [])
    hic_scale_reference = -4.80 + 11.63 * args.hic_gamma_reference

    # 1. candidate element-gene rows
    pred = pd.read_csv(args.predictions, sep="\t")
    need = ["chr", "start", "end", "TargetGene", args.score_col, "distanceToTSS"]
    if args.partners_any_gene:
        need.append("TargetGeneTSS")
    exclude = [c.strip() for c in args.exclude_class.split(",") if c.strip()]
    if exclude:
        need.append("class")
    missing = [c for c in need if c not in pred.columns]
    if missing:
        sys.exit(f"Predictions file lacks column(s): {missing}")
    if exclude:
        n0 = len(pred)
        pred = pred[~pred["class"].isin(exclude)]
        print(f"Excluded class {exclude}: dropped {n0 - len(pred)} of {n0} rows.", flush=True)
    keep = ["chr", "start", "end", "TargetGene", args.score_col, "distanceToTSS"]
    if args.partners_any_gene:
        keep.append("TargetGeneTSS")
    pred = pred[keep].copy()
    if args.chrom:
        pred = pred[pred["chr"] == args.chrom]

    if args.emit_abc:
        el = pd.read_csv(args.enhancer_list, sep="\t")
        if args.abc_activity_col not in el.columns:
            sys.exit(f"'{args.abc_activity_col}' not in EnhancerList.")
        el = (el[["chr", "start", "end", args.abc_activity_col]]
              .drop_duplicates(["chr", "start", "end"]))
        pred = pred.merge(el, on=["chr", "start", "end"], how="left")
        n_na = int(pred[args.abc_activity_col].isna().sum())
        if n_na:
            print(f"Warning: {n_na} rows had no activity in EnhancerList; set to 0.", flush=True)
        pred[args.abc_activity_col] = pred[args.abc_activity_col].fillna(0.0)

    pred["enh"] = (pred["chr"] + ":" + pred["start"].astype(str) + "-"
                   + pred["end"].astype(str))
    pred = pred.drop_duplicates(["TargetGene", "enh"]).reset_index(drop=True)
    pred["mid"] = (pred["start"] + pred["end"]) / 2.0
    pred["bin"] = (pred["mid"] // res * res).astype("int64")
    pred["is_query"] = pred[args.score_col] >= args.query_threshold
    pred["is_partner"] = pred[args.score_col] >= args.partner_threshold
    print(f"Candidate element-gene rows: {len(pred)} "
          f"(partners >= {args.partner_threshold}: {int(pred['is_partner'].sum())})", flush=True)

    partners_global = None
    if args.partners_any_gene:
        best = pred.groupby("enh")[args.score_col].max()
        is_any = pred["enh"].map(best) >= args.partner_threshold
        partners_global = (pred.loc[is_any, ["chr", "enh", "mid", "bin"]]
                           .drop_duplicates("enh").sort_values(["chr", "mid"])
                           .reset_index(drop=True))
        print(f"Any-gene partner set: {len(partners_global)} elements.", flush=True)

    # 2. stream gene by gene, one Hi-C fetch per gene
    hic = hicstraw.HiCFile(args.hic_file)
    chrom_sizes = {c.name: c.length for c in hic.getChromosomes()}
    print(f"Hi-C: observed, norm={args.norm}, {res} bp"
          + (f"; ABC-style term ON (gamma={args.hic_gamma}, scale={args.hic_scale}, "
             f"gamma_ref={args.hic_gamma_reference}, no pseudocount)" if args.emit_abc else ""),
          flush=True)
    out_frames = []
    for chrom, cpred in pred.groupby("chr", sort=False):
        print(f"  {chrom}: {cpred['TargetGene'].nunique()} genes, {len(cpred)} rows", flush=True)
        mat = hic.getMatrixZoomData(chrom, chrom, "observed", args.norm, "BP", res)
        if args.emit_abc:
            if chrom not in chrom_sizes:
                sys.exit(f"Chromosome '{chrom}' not in the Hi-C file.")
            row_mean = compute_row_mean(mat, chrom_sizes[chrom], res)
        if args.partners_any_gene:
            pg = partners_global[partners_global["chr"] == chrom]
            pg_mid, pg_bin, pg_enh = (pg["mid"].to_numpy(), pg["bin"].to_numpy(),
                                      pg["enh"].to_numpy())

        for gene, g in cpred.groupby("TargetGene", sort=False):
            bins, mids = g["bin"].to_numpy(), g["mid"].to_numpy()
            c = len(g)
            cols = {"chr": g["chr"].to_numpy(), "start": g["start"].to_numpy(),
                    "end": g["end"].to_numpy(), "TargetGene": gene}
            for fc in feature_cols:
                cols[fc] = np.zeros(c)

            if args.partners_any_gene:
                # rows = this gene's candidates; columns = any-gene partners in range
                if args.max_partner_cand_dist > 0 and len(pg_mid):
                    i0 = int(np.searchsorted(pg_mid, mids.min() - args.max_partner_cand_dist, "left"))
                    i1 = int(np.searchsorted(pg_mid, mids.max() + args.max_partner_cand_dist, "right"))
                else:
                    i0, i1 = 0, len(pg_mid)
                q_mid, q_bin, q_enh = pg_mid[i0:i1], pg_bin[i0:i1], pg_enh[i0:i1]
                if len(q_mid):
                    u_bins = np.unique(np.concatenate([bins, q_bin]))
                    pos = {int(b): i for i, b in enumerate(u_bins)}
                    D = submatrix(mat, u_bins, pos)
                    M = D[np.ix_(np.searchsorted(u_bins, bins), np.searchsorted(u_bins, q_bin))]
                    d = np.abs(mids[:, None] - q_mid[None, :])
                    valid = d >= args.min_distance
                    if args.max_partner_cand_dist > 0:
                        valid &= d <= args.max_partner_cand_dist
                    valid &= g["enh"].to_numpy()[:, None] != q_enh[None, :]   # not itself
                    if args.exclude_partner_tss_dist > 0:
                        # off-gene partners: distance to this gene's TSS coordinate
                        d_tss = np.abs(q_mid - float(g["TargetGeneTSS"].iloc[0]))
                        valid &= (d_tss >= args.exclude_partner_tss_dist)[None, :]
                    cols[col_obs] = (M * valid).sum(axis=1)
            elif c > 1:
                u_bins = np.unique(bins)
                pos = {int(b): i for i, b in enumerate(u_bins)}
                inv = np.searchsorted(u_bins, bins)
                M = submatrix(mat, u_bins, pos)[np.ix_(inv, inv)]
                dd = np.abs(mids[:, None] - mids[None, :])
                valid = dd >= args.min_distance
                np.fill_diagonal(valid, False)
                if args.max_partner_cand_dist > 0:
                    valid &= dd <= args.max_partner_cand_dist
                if args.exclude_partner_tss_dist > 0:
                    valid &= ~(np.abs(g["distanceToTSS"].to_numpy())
                               < args.exclude_partner_tss_dist)[None, :]
                W = valid & g["is_partner"].to_numpy()[None, :]
                cols[col_obs] = (M * W).sum(axis=1)
                if args.emit_abc:
                    pl = get_powerlaw_at_distance(dd, args.hic_gamma, args.hic_scale)
                    pl_ref = get_powerlaw_at_distance(dd, args.hic_gamma_reference,
                                                      hic_scale_reference)
                    contact = (M / row_mean) * (pl_ref / pl)
                    act = g[args.abc_activity_col].to_numpy(dtype=np.float64)
                    cols[col_abc] = (contact * W) @ act

            if args.max_candidate_tss_dist > 0:
                far = np.abs(g["distanceToTSS"].to_numpy()) > args.max_candidate_tss_dist
                for fc in feature_cols:
                    cols[fc] = np.where(far, 0.0, cols[fc])

            res_g = pd.DataFrame(cols)
            out_frames.append(res_g[g["is_query"].to_numpy()])

    out = pd.concat(out_frames, ignore_index=True)
    out = out[["chr", "start", "end", "TargetGene"] + feature_cols]
    out = out.sort_values(["chr", "start", "end", "TargetGene"])
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    out.to_csv(args.output, sep="\t", index=False)
    print(f"Wrote {len(out)} rows to {args.output} ({', '.join(feature_cols)})", flush=True)


if __name__ == "__main__":
    main()
