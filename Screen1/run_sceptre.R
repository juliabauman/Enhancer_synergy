# Screen1 (JB_ST_001): high-MOI SCEPTRE cis analysis, pooled by target and per guide (singleton).
#
# Usage:
#   Rscript run_sceptre.R --matrix-dir DIR --out-dir DIR
#
# Input (matrix-dir): output_dir of create_input_files.R (matrix.mtx, features.tsv,
#   barcodes.tsv, covariates.tsv, grna_target_data_frame.RDS)
# Outputs (out-dir): cis/, cis_singleton/, cisAnalysis_sceptre_object.rds

suppressPackageStartupMessages({
  library(sceptre)
  library(dplyr)
  library(optparse)
})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--matrix-dir", type = "character", dest = "matrix_dir",
              help = "Folder of SCEPTRE input files from create_input_files.R (required)"),
  make_option("--out-dir", type = "character", dest = "out_dir",
              help = "Where SCEPTRE results are written (required)")
)))
if (is.null(opt$matrix_dir) || is.null(opt$out_dir))
  stop("Both --matrix-dir and --out-dir are required. Run with --help for usage.")
matrix_dir <- path.expand(opt$matrix_dir)
out_dir    <- path.expand(opt$out_dir)

# reference/ ships next to this script
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
code_dir   <- dirname(normalizePath(sub("^--file=", "", script_arg[1])))

# Genes with near-zero avg UMI/cell; results for them as response genes won't be trustworthy
bad_resp_genes  <- c("FN1", "ATF7IP2", "ARL4A", "SSR3")
gene_to_ensembl <- readRDS(file.path(code_dir, "reference", "gene_to_ensembl.RDS"))
bad_resp <- unname(gene_to_ensembl[bad_resp_genes])
stopifnot(!anyNA(bad_resp))


## Analyze
# Read in files
extra_covariates <- read.table(file.path(matrix_dir, "covariates.tsv"), sep = '', header = TRUE)
grna_target_data_frame <- readRDS(file.path(matrix_dir, "grna_target_data_frame.RDS"))

# Setup SCEPTRE object
sceptre_object <- import_data_from_cellranger(
  directories = matrix_dir,
  grna_target_data_frame = grna_target_data_frame,
  moi = "high",
  extra_covariates = extra_covariates
)

# Define grna-target pairs (cis + positive control only; trans pairs not needed)
pc_pairs  <- construct_positive_control_pairs(sceptre_object)
cis_pairs <- construct_cis_pairs(sceptre_object, positive_control_pairs = pc_pairs, distance_threshold = 3e6)

pc_pairs  <- pc_pairs[!pc_pairs$response_id %in% bad_resp, ]
cis_pairs <- cis_pairs[!cis_pairs$response_id %in% bad_resp, ]

#Run cis analysis
sceptre_object <- sceptre_object |>
  set_analysis_parameters(
    discovery_pairs = cis_pairs,
    control_group="complement",
    positive_control_pairs = pc_pairs,
    side = "left",
    formula_object = formula(~ log(response_n_nonzero) + log(response_n_umis) + bio_rep + sublib)
  ) |>
  assign_grnas(method = "thresholding", threshold = 3) |>
  run_qc(n_nonzero_trt_thresh = 15L,
         n_nonzero_cntrl_thresh = 15L,
         response_n_umis_range = c(0.05, 0.95)) |>
  run_power_check() |>
  run_discovery_analysis()

write_outputs_to_directory(sceptre_object, file.path(out_dir, "cis"))
saveRDS(sceptre_object, file.path(out_dir, "cisAnalysis_sceptre_object.rds"))


# Run cis analysis per guide (singleton): each gRNA tested individually
sceptre_object <- sceptre_object |>
  set_analysis_parameters(
    discovery_pairs = cis_pairs,
    control_group="complement",
    positive_control_pairs = pc_pairs,
    side = "left",
    grna_integration_strategy = "singleton",
    formula_object = formula(~ log(response_n_nonzero) + log(response_n_umis) + bio_rep + sublib)
  ) |>
  assign_grnas(method = "thresholding", threshold = 3) |>
  run_qc(n_nonzero_trt_thresh = 7L,   # sceptre default; single guides have many fewer cells than pooled targets
         n_nonzero_cntrl_thresh = 7L,
         response_n_umis_range = c(0.05, 0.95)) |>
  run_discovery_analysis()

write_outputs_to_directory(sceptre_object, file.path(out_dir, "cis_singleton"))
