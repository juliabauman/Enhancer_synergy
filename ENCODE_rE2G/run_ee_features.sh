#!/bin/bash
# Compute each of the E-E contact feature variants.
#   Usage: run_ee_features.sh <nocap|cap100kb|anygene|abc|megamap> [--chrom chrN]
# Paths come from configs/paths.sh (most inputs need to be downloaded/generated & paths entered).
# Genome-wide K562 runs take ~2.5 h and up to ~64 GB RAM; the megamap run takes considerably longer (~13 h).

set -euo pipefail
cd "$(dirname "$0")"   # run from the ENCODE_rE2G folder
VARIANT=${1:?usage: run_ee_features.sh <nocap|cap100kb|anygene|abc|megamap> [--chrom chrN]}
shift
[ -f configs/paths.sh ] || { echo "configs/paths.sh not found" >&2; exit 1; }
source configs/paths.sh
mkdir -p "$OUT_DIR"

# Paper settings are the script defaults: 5 kb SCALE observed contacts, partners with
# score >= 0.5, promoters excluded, partners >= 5 kb from the TSS and from the element.
CAPS=(--max-candidate-tss-dist 100000 --max-partner-cand-dist 100000)
case "$VARIANT" in
  nocap)    ARGS=(--predictions "$K562_PREDICTIONS" --hic-file "$K562_HIC") ;;
  cap100kb) ARGS=(--predictions "$K562_PREDICTIONS" --hic-file "$K562_HIC" "${CAPS[@]}") ;;
  anygene)  ARGS=(--predictions "$K562_PREDICTIONS" --hic-file "$K562_HIC" "${CAPS[@]}" --partners-any-gene) ;;
  abc)      ARGS=(--predictions "$K562_PREDICTIONS" --hic-file "$K562_HIC" "${CAPS[@]}"
                  --emit-abc --enhancer-list "$K562_ENHANCER_LIST") ;;
  megamap)  ARGS=(--predictions "$MEGAMAP_PREDICTIONS" --hic-file "$MEGAMAP_HIC" "${CAPS[@]}") ;;
  *) echo "unknown variant '$VARIANT'" >&2; exit 1 ;;
esac

python ee_contact_features.py "${ARGS[@]}" "$@" --output "$OUT_DIR/ee_${VARIANT}.tsv"
