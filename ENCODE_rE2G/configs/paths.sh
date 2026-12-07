# Edit with actual paths to inputs. Sourced by scripts/run_ee_features.sh.

# --- K562 (DNase + H3K27ac + intact Hi-C) ---------------------------------------
# From an ENCODE-rE2G prediction run on K562 (packaged dhs_h3k27ac_intact_hic model):
K562_PREDICTIONS=/path/to/results/K562/dhs_h3k27ac_intact_hic/encode_e2g_predictions.tsv.gz
K562_ENHANCER_LIST=/path/to/results/K562/Neighborhoods/EnhancerList.txt   # ABC variant only
K562_HIC=/path/to/ENCFF621AIY.hic                                          # ENCODE K562 intact Hi-C

# --- megamap (DNase-seq activity + averaged Hi-C) -------------------------------
# Predictions from a DNase + megamap base model trained with ENCODE-rE2G and applied genome-wide:
MEGAMAP_PREDICTIONS=/path/to/results/K562_DNaseOnly_megamap/dnaseOnly_megamap/encode_e2g_predictions.tsv.gz
MEGAMAP_HIC=/path/to/tissues.hic

# --- output ---------------------------------------------------------------------
OUT_DIR=./ee_features
