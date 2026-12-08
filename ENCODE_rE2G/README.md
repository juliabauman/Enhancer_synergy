# ENCODE_rE2G: enhancer–enhancer contact features

Code and configuration to compute the enhancer–enhancer (E-E) Hi-C contact features and add
them to [ENCODE-rE2G](https://github.com/EngreitzLab/ENCODE_rE2G) models.

## The feature

For each candidate element *e* of a gene *g* (every element–gene pair ENCODE-rE2G scores), the
feature is the sum of Hi-C contacts between *e* and its **partners**: the other candidate
elements of *g* that the base ENCODE-rE2G model predicts to be enhancers. A partner must:

1. have an ENCODE-rE2G score ≥ 0.5 for *g*;
2. not be a promoter-class element;
3. lie ≥ 5 kb from the TSS of *g*;
4. lie ≥ 5 kb from *e*.

Contact is the observed, SCALE-normalized Hi-C value at 5 kb resolution between the bins
containing the two element midpoints (0 if absent). These are the script's defaults.

| Variant (`run_ee_features.sh` argument) | Change | Feature table |
|---|---|---|
| `nocap` | none | `…_eeOBSsum_noProm_ptss5kb_md5000.tsv` |
| `cap100kb` | two 100 kb caps: (1) elements > 100 kb from the TSS get a feature of 0; (2) only partners within 100 kb of *e* are counted | `…_eeOBSsum_noProm_ptss5kb_md5000_bothMax100kb.tsv` |
| `cap100kb` | as above, replacing `sumNearbyEnhancers` | `…_eeReplaceSumNearby_bothMax100kb.tsv` |
| `anygene` | 100 kb caps; partners can be predicted (≥ 0.5) for *any* gene; replaces `sumNearbyEnhancers` | `…_eeAnyGene_replaceSumNearby.tsv` |
| `abc` | 100 kb caps; sums partner ABC activity × ABC-normalized contact (no pseudocount) | `…_eeABCp05NoPC_bothMax100kb.tsv` |
| `megamap` | 100 kb caps, using the megamap Hi-C and megamap base-model predictions | `…_megamap_bothMax100kb.tsv` |

`final_feature_set_DNase_hic.tsv` is the base model (also used for the megamap base model).

## Files

```
ee_contact_features.py        computes the E-E feature (python ee_contact_features.py --help)
run_ee_features.sh            runs one variant with the paper's settings
envs/environment.yml          environment for ee_contact_features.py
configs/paths.sh              input paths for run_ee_features.sh (edit)
configs/base_encode_e2g_config.yaml, configs/config_biosamples_K562.tsv
                              ENCODE-rE2G config for the base K562 predictions (step 1)
configs/megamap/              ENCODE-rE2G configs for the megamap base model (step 2)
configs/feature_tables/       one feature table per model
configs/external_features.example.tsv
                              connects the E-E outputs to the feature tables (step 4)
```

## Requirements

- ENCODE-rE2G at commit `39527a1` (ABC submodule `ba9a790`), run with Snakemake 7.32.4 and its
  own conda environments.
- A separate small environment for the E-E script:
  `conda env create -f envs/environment.yml && conda activate ee-contact`.

Clone this repo and ENCODE-rE2G into the same folder:

```
some_folder/
├── ENCODE_rE2G/          # ENCODE-rE2G (run snakemake here)
└── Enhancer_synergy/     # this repo
```

ENCODE-rE2G reads every path relative to its own folder, so the configs here point to each
other as `../Enhancer_synergy/ENCODE_rE2G/configs/...`. If you put the repos elsewhere, change
those paths. Replace the remaining `/path/to/` entries (input data) with real paths.

## Inputs (hg38)

- DNase-seq: ENCODE ENCFF860XAE (BAM)
- H3K27ac ChIP-seq: ENCFF232RQF, ENCFF704LGA, ENCFF600THN (BAMs)
- K562 intact Hi-C: ENCFF621AIY (`.hic`)
- Megamap Hi-C: `tissues.hic` (303 GB), from
  `https://s3.us-central-1.wasabisys.com/aiden-encode-hic-mirror/bifocals_iter2/tissues.hic`.
  All Hi-C files need SCALE normalization at 5 kb res.

## 1. Base K562 predictions

From the ENCODE_rE2G directory:

```bash
snakemake -s workflow/Snakefile --configfile ../Enhancer_synergy/ENCODE_rE2G/configs/base_encode_e2g_config.yaml \
    --use-conda --cores <n> --resources mem_mb=60000
```

This applies the packaged `dhs_h3k27ac_intact_hic` model and writes
`results/K562/dhs_h3k27ac_intact_hic/encode_e2g_predictions.tsv.gz` (partner scores) and
`results/K562/Neighborhoods/EnhancerList.txt` (element activity; `abc` variant only).

## 2. Megamap base predictions (megamap variant only)

The megamap partners come from a DNase + megamap base model trained here, not a packaged model.

1. Train it:
   ```bash
   snakemake -s workflow/Snakefile_training \
       --configfile ../Enhancer_synergy/ENCODE_rE2G/configs/megamap/config_training_megamap_base.yaml --use-conda -j1
   ```
2. Make a model folder (the path in the `model_dir` column of
   `configs/megamap/config_biosamples_megamap_predict.tsv`) containing:
   - `model.pkl`: a copy of `results_megamap/K562_DNaseOnly_megamap/dnaseOnly_megamap/model/model_full.pkl`;
   - `feature_table.tsv`: a copy of `configs/feature_tables/final_feature_set_DNase_hic.tsv`;
   - the `threshold_*` file from ENCODE-rE2G's `models/dhs_megamap/`. The workflow requires one,
     but it only affects the thresholded output, which is not used here.
3. Predict genome-wide:
   ```bash
   snakemake -s workflow/Snakefile --configfile ../Enhancer_synergy/ENCODE_rE2G/configs/megamap/config_predict_megamap.yaml \
       --use-conda --cores <n> --resources mem_mb=60000
   ```
   Output: `results_megamap/K562_DNaseOnly_megamap/dnaseOnly_megamap/encode_e2g_predictions.tsv.gz`.

## 3. Compute the E-E features

Fill in `configs/paths.sh` with the outputs above and the `.hic` files, then:

```bash
./run_ee_features.sh cap100kb      # writes ee_features/ee_cap100kb.tsv
```

Variants: `nocap`, `cap100kb`, `anygene`, `abc`, `megamap`. Extra options are passed to the
script, e.g. `./run_ee_features.sh cap100kb --chrom chr22` for a quick test. A genome-wide K562
run took ~2.5 h and up to ~64 GB RAM; the megamap run took ~13 h.

## 4. Train models with the E-E features

1. Edit `source_file` in `configs/external_features.example.tsv` to point at the step 3 outputs.
   `source_col` is the script's output column; `input_col` is the name the feature tables use.
2. Add a column `external_features_config` to the biosample sheet (`config_biosamples_K562.tsv`,
   or `megamap/config_biosamples_megamap.tsv`) with the path to that file (relative to the ENCODE_rE2G folder, as above). For megamap,
   use only the megamap row.
3. Write a model sheet (format of ENCODE-rE2G's `config/config_models.tsv`) with one row per
   model, `feature_table` pointing at a table in `configs/feature_tables/`. For example:
   ```
   model	dataset	ABC_directory	feature_table	polynomial	override_params
   dhs_h3k27ac_intact_hic	K562		../Enhancer_synergy/ENCODE_rE2G/configs/feature_tables/final_feature_set_DNase_hic.tsv	False
   dhs_h3k27ac_intact_hic_eeOBSsum_noProm_ptss5kb_md5000_bothMax100kb	K562		../Enhancer_synergy/ENCODE_rE2G/configs/feature_tables/final_feature_set_DNase_hic_eeOBSsum_noProm_ptss5kb_md5000_bothMax100kb.tsv	False
   ```
4. Run `workflow/Snakefile_training` with ENCODE-rE2G's `config/config_training.yaml`, setting
   `model_config` and `dataset_config` to these sheets.

If step 1 already wrote `external_features_config.tsv` and
`ActivityOnly_plus_external_features.tsv.gz` in the biosample's results folder, delete both
before training. ENCODE-rE2G does not notice changes to the external-features file and would
reuse the old versions without the E-E columns.

## Evaluation

Training writes `results/<biosample>/<model>/model/training_predictions.tsv`. Its
`ENCODE-rE2G.Score` column holds held-out predictions (leave-one-chromosome-out), which were
compared with the base model against the CRISPR benchmark using
[CRISPR_comparison](https://github.com/EngreitzLab/CRISPR_comparison) (commit `5058742`).
