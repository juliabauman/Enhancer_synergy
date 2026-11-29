library(sceptre)
library(dplyr)

home_path <- "" # name of run dir, should contain matrix file folder ("matrix_files")
out_dir <- file.path(home_path, "sceptre_outputs")

## Functions
#Some genes barely captured, exclude from testing as response gene
drop_response_ids <- function(df, drop_ids) {
  if (is.null(df) || nrow(df) == 0) return(df)

  # handle likely column names across sceptre versions
  cols <- intersect(names(df), c("response_id", "response_gene", "gene_id", "gene", "y", "outcome"))
  if (length(cols) == 0) {
    warning("No recognizable response-id column found in a pair table; leaving unchanged.")
    return(df)
  }

  # drop rows where ANY of those columns matches drop_ids
  keep <- rep(TRUE, nrow(df))
  for (cc in cols) {
    keep <- keep & !(df[[cc]] %in% drop_ids)
  }
  df[keep, , drop = FALSE]
}


## Analyze
# Read in files
extra_covariates <- read.table(file.path(home_path,"matrix_files/covariates.tsv"),sep='',header=TRUE)
grna_target_data_frame_highmoi <- readRDS(file.path(home_path,"matrix_files/grna_target_data_frame.RDS"))

# Setup SCEPTRE object
sceptre_object <- import_data_from_cellranger(
  directories = file.path(home_path, "matrix_files"),
  grna_target_data_frame = grna_target_data_frame_highmoi,
  moi = "high",
  extra_covariates = extra_covariates
)

# Define grna-target pairs (cis + positive control only; trans pairs not needed)
pc_pairs  <- construct_positive_control_pairs(sceptre_object)
cis_pairs <- construct_cis_pairs(sceptre_object, positive_control_pairs = pc_pairs, distance_threshold = 3e6)

# Dropping genes with near-zero avg UMI/cell (FN1, ATF7IP2, ARL4A, SSR3), results won't be trustworthy
bad_resp  <- c("ENSG00000115414", "ENSG00000166669", "ENSG00000122644", "ENSG00000114850")
cis_pairs <- drop_response_ids(cis_pairs, bad_resp)
pc_pairs  <- drop_response_ids(pc_pairs, bad_resp)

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
saveRDS(sceptre_object, file.path(home_path, "sceptre_outputs", "highMOI_cisAnalysis_sceptre_object.rds"))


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
