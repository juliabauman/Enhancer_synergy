#!/usr/bin/env python3
"""
Compute enhancer-promoter expression from MPRA barcode counts.

Method (replicating Tan et al):
  - Each per-sample counts file: cols = sample, barcode, enhancer, count. One
    row per barcode. "Promoter" = file prefix (ESM1, FTH1, GTSF, JUNB, minP, RPS9);
    "enhancer" = col3 element; the pair is (promoter, enhancer).
  - Normalize each library to CPM (count / library_total * 1e6).
  - Filter out barcodes with < 1 CPM in the DNA library.
  - Per-BC log-expression = log2( (RNA_CPM + 0.1) / DNA_CPM )   (0.1 CPM pseudocount on RNA only).
  - Per-BC unlogged expression = RNA_CPM / DNA_CPM               (no pseudocount, no log).
  - Per pair: median of per-BC scores across all BCs mapped to the pair.
  - Re-center: subtract an intercept = mean per-pair log-expression of
    (negative-control promoter = minP) x (negative-control enhancers = neg_ctl_*),
    computed within each library set. One intercept per library set.
  - Exclude pairs with < 5 barcodes for subsequent analysis (flagged, not dropped).

Two library-set schemes are produced:
  - pooled:  DNA = gDNA1+gDNA2 summed, RNA = RNA1+RNA2 summed, per promoter.
  - by replicate: matched pairs rep1 = (RNA1 / gDNA1), rep2 = (RNA2 / gDNA2).

Enhancer activity is summarised two ways. enhancer_activity_pooled.tsv averages
the enhancer effect over the six promoters. enhancer_activity_by_replicate.tsv
does NOT average: each promoter was its own cloning/transfection/sequencing
pool, so it keeps one row per (replicate, promoter, enhancer) and replicate
agreement is assessed within each pool.
"""

import argparse
import os
import sys
import numpy as np
import pandas as pd

# Defaults, relative to the repository root; override with --counts-dir / --outdir.
CDIR = "results/counts/counts_per_sample"
OUT_DIR = "results/expression"

PROMOTERS = ["ESM1", "FTH1", "GTSF", "JUNB", "minP", "RPS9"]
NEG_CTL_PROMOTER = "minP"           # negative-control promoter for re-centering
NEG_CTL_ENH_PREFIX = "neg_ctl"      # negative-control enhancers
MIN_DNA_CPM = 1.0                   # barcode DNA-CPM filter
RNA_PSEUDO_CPM = 0.1               # pseudocount (CPM) added to RNA for log-expression
MIN_BC = 5                          # minimum barcodes per pair for subsequent analysis

# Negative controls excluded from the baseline (intercept and per-promoter basal).
# neg_ctl_9 is a genuinely active element, not an artifact: its median RNA CPM is
# 2.5-24x its cohort's and it ranks 1/11 in all four transcriptionally live
# promoters, on mid-pack barcode coverage (95-206 BC) and high DNA CPM, with the
# lowest zero-RNA barcode fraction of any control and rep1-rep2 agreement of
# 0.006-0.26 against a 1-3 log2 effect. Leaving it in inflates basal and
# uniformly depresses every enhancer effect.
EXCLUDE_FROM_BASAL = ["neg_ctl_9"]


def load_sample(sample):
    """Return DataFrame[barcode, enh, count] for one sample; empty if missing."""
    f = os.path.join(CDIR, f"{sample}_counts.tsv")
    if not os.path.exists(f):
        return pd.DataFrame(columns=["barcode", "enh", "count"])
    df = pd.read_csv(f, sep="\t", header=None,
                     names=["sample", "barcode", "enh", "count"])
    return df[["barcode", "enh", "count"]]


def collapse_by_bc(df):
    """Sum counts per barcode (pooling replicate files); keep the (consistent) enhancer."""
    if df.empty:
        return df.assign(count=pd.Series(dtype="int64"))
    g = df.groupby("barcode", as_index=False).agg(
        enh=("enh", "first"), count=("count", "sum"))
    return g


def pairs_from_libraries(dna, rna, promoter):
    """Given collapsed DNA and RNA barcode tables, return per-pair expression."""
    dna = collapse_by_bc(dna)
    rna = collapse_by_bc(rna)

    tot_dna = dna["count"].sum()
    tot_rna = rna["count"].sum()

    dna = dna.copy()
    dna["dna_cpm"] = dna["count"] / tot_dna * 1e6
    dna = dna[dna["dna_cpm"] >= MIN_DNA_CPM].copy()   # DNA-CPM filter

    rna_cpm = (rna.set_index("barcode")["count"] / tot_rna * 1e6) if tot_rna > 0 else pd.Series(dtype=float)
    dna["rna_cpm"] = dna["barcode"].map(rna_cpm).fillna(0.0)

    dna["log_expr"] = np.log2((dna["rna_cpm"] + RNA_PSEUDO_CPM) / dna["dna_cpm"])
    dna["unlogged"] = dna["rna_cpm"] / dna["dna_cpm"]

    g = dna.groupby("enh")
    out = pd.DataFrame({
        "n_barcodes": g.size(),
        "log_expression": g["log_expr"].median(),
        "unlogged_expression": g["unlogged"].median(),
    }).reset_index().rename(columns={"enh": "enhancer"})
    out.insert(0, "promoter", promoter)
    return out


def is_baseline_ctl(tab):
    """Negative-control enhancers eligible to define the baseline."""
    return (tab["enhancer"].str.startswith(NEG_CTL_ENH_PREFIX)
            & ~tab["enhancer"].isin(EXCLUDE_FROM_BASAL))


def recenter(tab):
    """Subtract intercept = mean per-pair log-expression of minP x neg_ctl_* pairs (>=MIN_BC).

    Controls in EXCLUDE_FROM_BASAL do not contribute.
    """
    mask = (
        (tab["promoter"] == NEG_CTL_PROMOTER)
        & is_baseline_ctl(tab)
        & (tab["n_barcodes"] >= MIN_BC)
    )
    if not mask.any():   # fall back to all eligible neg pairs if none pass the BC filter
        mask = (tab["promoter"] == NEG_CTL_PROMOTER) & is_baseline_ctl(tab)
    intercept = tab.loc[mask, "log_expression"].mean()
    tab = tab.copy()
    tab["log_expression_recentered"] = tab["log_expression"] - intercept
    tab["pass_min5bc"] = tab["n_barcodes"] >= MIN_BC
    return tab, intercept


def add_effects(tab):
    """Add basal promoter activity, per-pair enhancer effect, and the neg-ctl flag.

    basal promoter activity = mean log-expression of that promoter's negative-control
      enhancer pairs (>=MIN_BC; falls back to all neg pairs for the promoter).
    enhancer effect = pair log-expression - basal promoter activity, defined only for
      enhancers not classified as negative controls (NaN otherwise). The re-centering
      intercept cancels in this difference, so it is computed from raw log-expression.
    """
    tab = tab.copy()
    tab["is_neg_ctl"] = tab["enhancer"].str.startswith(NEG_CTL_ENH_PREFIX)
    tab["used_for_basal"] = is_baseline_ctl(tab) & (tab["n_barcodes"] >= MIN_BC)

    negp = tab[tab["used_for_basal"]]
    basal = negp.groupby("promoter")["log_expression"].mean()
    basal_all = tab[is_baseline_ctl(tab)].groupby("promoter")["log_expression"].mean()
    basal = basal.reindex(sorted(tab["promoter"].unique())).fillna(basal_all)

    tab["basal_promoter_activity"] = tab["promoter"].map(basal)
    eff = tab["log_expression"] - tab["basal_promoter_activity"]
    # Defined for anything not absorbed into the baseline -- including excluded
    # controls, so their activity stays visible in the output.
    tab["enhancer_effect"] = eff.where(~tab["used_for_basal"])
    return tab, basal


def enhancer_activity_table(tab):
    """Enhancer activity = enhancer effect averaged across all promoters.

    Averaged over non-neg-ctl pairs that pass the >=MIN_BC filter.
    """
    sub = tab[(~tab["is_neg_ctl"]) & tab["pass_min5bc"]]
    act = (sub.groupby("enhancer")
              .agg(n_promoters=("promoter", "nunique"),
                   enhancer_activity=("enhancer_effect", "mean"))
              .reset_index()
              .sort_values("enhancer")
              .reset_index(drop=True))
    return act


def enhancer_activity_by_promoter_table(tab):
    """Per-promoter enhancer activity: one row per (promoter, enhancer).

    Each promoter library was cloned, transfected and sequenced as its own pool, so its
    replicates are only comparable within that pool -- averaging the effect
    across promoters (as enhancer_activity_table does) mixes six independent
    experiments. For replicate QC keep them separate: the activity here is just
    the pair's own enhancer effect, restricted to non-neg-ctl pairs passing the
    >=MIN_BC filter.
    """
    sub = tab[(~tab["is_neg_ctl"]) & tab["pass_min5bc"]]
    return (sub[["promoter", "enhancer", "n_barcodes", "enhancer_effect"]]
            .rename(columns={"enhancer_effect": "enhancer_activity"})
            .sort_values(["promoter", "enhancer"])
            .reset_index(drop=True))


COLS = ["promoter", "enhancer", "n_barcodes",
        "log_expression", "log_expression_recentered", "unlogged_expression",
        "basal_promoter_activity", "enhancer_effect", "is_neg_ctl",
        "used_for_basal", "pass_min5bc"]


def write_table(tab, path):
    tab = tab.sort_values(["promoter", "enhancer"]).reset_index(drop=True)
    tab.to_csv(path, sep="\t", index=False, float_format="%.6g")


def main():
    global CDIR, OUT_DIR
    ap = argparse.ArgumentParser(description="Compute enhancer-promoter expression from MPRA barcode counts.")
    ap.add_argument("--counts-dir", default=CDIR, help="directory of <sample>_counts.tsv files")
    ap.add_argument("--outdir", default=OUT_DIR, help="where to write the output tables")
    args = ap.parse_args()
    CDIR, OUT_DIR = args.counts_dir, args.outdir
    if not os.path.isdir(CDIR):
        sys.exit(f"ERROR: counts directory not found: {CDIR}")
    os.makedirs(OUT_DIR, exist_ok=True)

    if EXCLUDE_FROM_BASAL:
        print(f"[config] negative controls excluded from baseline: "
              f"{', '.join(EXCLUDE_FROM_BASAL)}")

    # ---- Pooled ----
    pooled = pd.concat(
        [pairs_from_libraries(
            pd.concat([load_sample(f"{p}_gDNA1"), load_sample(f"{p}_gDNA2")]),
            pd.concat([load_sample(f"{p}_RNA1"), load_sample(f"{p}_RNA2")]),
            p)
         for p in PROMOTERS],
        ignore_index=True)
    pooled, ic = recenter(pooled)
    pooled, _ = add_effects(pooled)
    write_table(pooled[COLS], os.path.join(OUT_DIR, "pair_expression_pooled.tsv"))
    act = enhancer_activity_table(pooled)
    act.to_csv(os.path.join(OUT_DIR, "enhancer_activity_pooled.tsv"),
               sep="\t", index=False, float_format="%.6g")
    print(f"[pooled] intercept (minP x neg_ctl mean log-expr) = {ic:.4f}")
    print(f"[pooled] pairs total={len(pooled)}, >=5 BC={int(pooled['pass_min5bc'].sum())}, "
          f"enhancers with activity={len(act)}")

    # ---- Per replicate (matched pairs) ----
    rep_tabs = []
    act_tabs = []
    for rep, (dna_suf, rna_suf) in {1: ("gDNA1", "RNA1"), 2: ("gDNA2", "RNA2")}.items():
        tab = pd.concat(
            [pairs_from_libraries(load_sample(f"{p}_{dna_suf}"),
                                  load_sample(f"{p}_{rna_suf}"), p)
             for p in PROMOTERS],
            ignore_index=True)
        tab, ic_r = recenter(tab)          # own intercept per replicate
        tab, _ = add_effects(tab)          # own basal per replicate
        # Per-promoter, not averaged across promoters: each promoter is its own
        # pool, so replicate agreement has to be assessed within a pool.
        act_r = enhancer_activity_by_promoter_table(tab)
        act_r.insert(0, "replicate", f"rep{rep}")
        tab.insert(0, "replicate", f"rep{rep}")
        rep_tabs.append(tab)
        act_tabs.append(act_r)
        print(f"[rep{rep}] intercept = {ic_r:.4f}, pairs={len(tab)}, "
              f">=5 BC={int(tab['pass_min5bc'].sum())}, "
              f"promoter x enhancer activities={len(act_r)} "
              f"({act_r['enhancer'].nunique()} enhancers)")
    byrep = pd.concat(rep_tabs, ignore_index=True)
    byrep = byrep.sort_values(["replicate", "promoter", "enhancer"]).reset_index(drop=True)
    byrep[["replicate"] + COLS].to_csv(
        os.path.join(OUT_DIR, "pair_expression_by_replicate.tsv"),
        sep="\t", index=False, float_format="%.6g")
    pd.concat(act_tabs, ignore_index=True).to_csv(
        os.path.join(OUT_DIR, "enhancer_activity_by_replicate.tsv"),
        sep="\t", index=False, float_format="%.6g")

    print("Wrote: pair_expression_pooled.tsv, pair_expression_by_replicate.tsv, "
          "enhancer_activity_pooled.tsv, enhancer_activity_by_replicate.tsv")


if __name__ == "__main__":
    main()
