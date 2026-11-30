# Screen1 (JB_ST_001): build SCEPTRE input files from the snakemake pipeline's
# UMI count tables.
#
# Outputs (output_dir): matrix.mtx, features.tsv, barcodes.tsv, covariates.tsv,
#   grna_target_data_frame.RDS (+ gene_to_ensembl.RDS if built from biomaRt)
# Plot (plot_dir): cell_knee_plot.pdf
#
# Cells kept: top final_cell_thresh cells by cDNA UMIs, minus per-sublib
# suspected multiplets, restricted to cells with a guide detected.

suppressPackageStartupMessages({
  library(dplyr)
  library(Matrix)
  library(biomaRt)
  library(tidyr)
  library(ggplot2)
})


############# ========== Section: CONFIGS ========= ###############

# Built-in defaults. Machine-specific paths are NOT set here: input_dir and
# output_dir must come from a YAML config (see config.example.yaml) or flags.
# Relative paths resolve as follows:
#   input_dir, output_dir, plot_dir -> against the directory you run Rscript from
#   CODE_RELATIVE_KEYS  -> against this script's directory (reference/ files
#                          shipped with the repo)
#   input table names (cdna_data_file, guides_file, input_counts_file)
#                       -> against input_dir
CODE_RELATIVE_KEYS <- c("design_file", "grna_targets_file", "gene_to_ensembl_rds")

# Placeholder gRNA labels written by the snakemake pipeline (process_guides_new.py)
# for guide reads that didn't resolve to a library guide.
NO_GUIDE_LABELS <- "No match found|No spacer found"

get_config <- function() {

  cfg <- list(
    input_dir  = NULL,   # required: folder with the snakemake count tables
    output_dir = NULL,   # required: where SCEPTRE input files are written
    plot_dir   = NULL,   # defaults to output_dir

    # Input files
    cdna_data_file    = "combined_cDNA_counts.tsv",   # cell / gene / count (cDNA only)
    guides_file       = "guide_counts.txt",           # gRNA_name / cell / count
    input_counts_file = "guide_cDNA_counts.tsv",      # cell / gene / count (guides + cDNA)
    grna_targets_file = file.path("reference", "grna_target_data_frame_sceptre.csv"),

    # Experimental design CSV (barcode,barcode_type,label). 'sublib' rows map the
    # index barcode (cell bc field 4) to a sublibrary and double as the
    # expected-barcode list (unlisted -> cell dropped); 'bio_rep' rows map the RT
    # barcode (field 1) to a biological replicate.
    design_file = file.path("reference", "design.csv"),
    sublib_bc_field = 4,
    rt_bc_field = 1,

    # Target genes: symbol -> Ensembl ID for features.tsv and gRNA targets.
    targ_genes = c('AKIRIN1','ANXA1','APH1A','ARIH2','ARL4A','ATF7IP2','ATP2A3','BEX2',
                   'CTSL','DDIT4','EIF2A','FN1','HHEX','IARS2','KHDRBS1','MACF1','MFGE8',
                   'MRPL19','MTX1','NET1','PIM1','PRKAR2B','PRKCB','PRPF38A','RHAG','RPA2',
                   'SLC25A37','SS18L2','SSR3','XPO1'),
    # Cached symbol -> Ensembl map. If NULL or the file doesn't exist,
    # output_dir/gene_to_ensembl.RDS is used when present; otherwise biomaRt is
    # queried and the result saved there.
    gene_to_ensembl_rds = file.path("reference", "gene_to_ensembl.RDS"),

    # Features matching this are CRISPR guides (enhancer and TSS guides);
    # everything else is a gene.
    guide_pattern = "enh|TSS",

    # split-pipe allows assignment of these 1st bcs, they are not in my library. Drop them
    error_bcs = c(
      "TGGTCTCC","TCAATCTC","ACTGTGGG","ATTTTGCC","ATCTTCTG","CATCATTT","TCATGTGC",
      "CAATTCTC","CAATTTCC","ATTCTCTG","TATATTCC","GTGCTTGA","ATCTTCAT","ACTCATTT",
      "GTTGTCTC","GATGTTTC","GCTATCTC","TCATATTC","ATGGTGTT","CTTAATTC","TCACTTGC",
      "GCAAATTC","TTACATTC","TTGTCATC","AATCTTTC","GTGGGTTC","GTGTCTCC","GTCCATCT",
      "GTCCTTCA","TATGCTTC","TGCTGCTC","CATCATCC","CCATCTTG","TCATGTTG","GTATTTCC",
      "TCATTCGC","CCTCTGTG","TCTGTGCC","TCCATTAT","GCTGCATG","TCTGATCC","TATTCCTG",
      "GTGTGTGT","GTGCCTTC","TCCATGTC","ATGTTTCC","GTTTGTGA","CTGTCTGC","GTGTCCTC",
      "GCTTATAG","TCTTAATC","TCTGGCTC","GTCCTCTG","GTCTCTGC","CCTGTCTG","ATTCTGTC",
      "TATGTGTC","GCTCTTTA","TTTGGTCA","TTGCATCC","ATTTCCTG","TTGCTCAT","CGTGGTTG",
      "TTAGCTTC","TTCCTGTG","GCTGCTTC","TACTGTCT","AGTCTTGG","TTTGCATC","GTCATCTC",
      "TCCATTTG","GGTTCTTC","AGTCTCTT","TGTCATTC","GAGGTTGA","GAATAATG","CTTCTGTA",
      "TCTCTTGG","GTGCTTCC","GTCTGCTC","CGTTGTCT","TGCATTTC","ATATTGGC","TTGTTGCC",
      "CTGCTTTG","TCTTGTCA","TTCTGTCA","TGGCCTCT","TGGCTTCC","ATGTGTTG","ATCTTGTC",
      "TTCATCGC","TGTGTATG","AGGTAATA","TGTTTGCC","TATCCGGG","TAGTTTCC","CTAAGGGA",
      "GTCATATG","AGGATTAA","GAAATTAG","ACGGACTC"),

    # Potential multiplet trim: in each sublib, remove the top ceil(multiplet_top_frac * k)
    # cells by UMI count, where k is that sublib's knee rank. Sublibs can really differ by
    # depth so better to do this per-SL than globally.
    knee_window      = 1000,
    knee_min_rank    = 5000,
    knee_max_rank    = 60000,
    knee_pre_frac    = 0.25,
    knee_min_umi_pre = 25,
    multiplet_top_frac = 0.001,

    # Global cell-rank cutoff on the combined knee plot
    final_cell_thresh = 120000L
  )

  cfg
}

# Overlay a named list of overrides onto cfg. Uses `[<-` so explicit NULLs
# (YAML `null`) are kept as NULL entries rather than deleting the key.
apply_overrides <- function(cfg, override, source) {
  unknown <- setdiff(names(override), names(cfg))
  if (length(unknown))
    warning("Unknown config key(s) in ", source, ": ", paste(unknown, collapse = ", "))
  cfg[names(override)] <- override
  cfg
}

# Read a config file (.yaml/.yml, or a legacy .rds holding a named list).
read_config_file <- function(path) {
  if (grepl("\\.rds$", path, ignore.case = TRUE)) readRDS(path)
  else yaml::read_yaml(path)
}

# Check input_dir/output_dir are set and make CODE_RELATIVE_KEYS absolute.
# code_dir is the directory holding this script (and reference/).
finalize_config <- function(cfg, code_dir) {
  for (k in c("input_dir", "output_dir")) {
    if (is.null(cfg[[k]]) || !nzchar(cfg[[k]]))
      stop(k, " is not set. Put it in config.yaml or pass --", gsub("_", "-", k), ".")
  }
  if (is.null(cfg$plot_dir)) cfg$plot_dir <- cfg$output_dir
  for (k in c("input_dir", "output_dir", "plot_dir")) cfg[[k]] <- path.expand(cfg[[k]])
  for (k in CODE_RELATIVE_KEYS) {
    if (!is.null(cfg[[k]])) cfg[k] <- list(resolve_path(cfg[[k]], code_dir))
  }
  cfg
}

# Interactive helper: cfg <- load_config("Screen1/config.yaml"); main(cfg)
# Assumes the config sits next to this script (code_dir defaults to its folder).
load_config <- function(path, code_dir = dirname(normalizePath(path))) {
  finalize_config(apply_overrides(get_config(), read_config_file(path), path), code_dir)
}


############ ======== Section: Functions ========= ############

# Resolve a possibly-relative filename against a base dir.
resolve_path <- function(f, base_dir) {
  if (is.null(f) || is.na(f)) return(NA_character_)
  if (grepl("^(/|~)", f)) f else file.path(base_dir, f)
}

# Build (or load) the gene symbol -> ensembl id map.
build_gene_mapping <- function(targ_genes, cache_rds = NULL, save_rds = NULL) {
  if (!is.null(cache_rds) && file.exists(cache_rds)) {
    message("Loading gene_to_ensembl from cache: ", cache_rds)
    gene_to_ensembl <- readRDS(cache_rds)
    gene_mapping <- data.frame(hgnc_symbol = names(gene_to_ensembl),
                               ensembl_gene_id = unname(gene_to_ensembl),
                               stringsAsFactors = FALSE)
  } else {
    ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
    gene_mapping <- getBM(attributes = c("hgnc_symbol", "ensembl_gene_id"),
                          filters = "hgnc_symbol",
                          values  = targ_genes,
                          mart    = ensembl)
    gene_to_ensembl <- setNames(gene_mapping$ensembl_gene_id, gene_mapping$hgnc_symbol)
    if (!is.null(save_rds)) {
      dir.create(dirname(save_rds), recursive = TRUE, showWarnings = FALSE)
      saveRDS(gene_to_ensembl, save_rds)
      message("Saved gene_to_ensembl to: ", save_rds)
    }
  }
  list(gene_mapping = gene_mapping, gene_to_ensembl = gene_to_ensembl)
}

# Write matrix.mtx / features.tsv / barcodes.tsv for the given cells
# Returns the feature names and cell barcodes in matrix order.
write_input_files <- function(input_file, output_dir, cell_filter, gene_to_ensembl,
                              guide_pattern) {

  # TSS guides are named [gene]_# in the raw counts, rename to [gene]_TSS# so
  # they match grna_target_data_frame_sceptre & are classified as guides
  is_tss <- grepl("^[A-Za-z0-9]+_[0-9]+$", input_file$gene)
  input_file$gene[is_tss] <- sub("_([0-9]+)$", "_TSS\\1", input_file$gene[is_tss])

  df_filtered <- input_file %>%
    filter(cell %in% cell_filter) %>%
    filter(!grepl(NO_GUIDE_LABELS, gene))

  # Genes -> Ensembl IDs
  is_gene <- !grepl(guide_pattern, df_filtered$gene)
  ens <- gene_to_ensembl[df_filtered$gene[is_gene]]
  df_filtered$gene[is_gene] <- ifelse(is.na(ens), df_filtered$gene[is_gene], ens)

  features  <- unique(df_filtered$gene)
  df_filtered$cell <- trimws(as.character(df_filtered$cell))
  cells     <- unique(df_filtered$cell)

  # sceptre's import_data_from_cellranger() assumes each modality occupies a
  # CONTIGUOUS block of rows (non-contiguous blocks give a corrupt matrix and
  # segfault in compute_cell_covariates_cpp). Put genes first, then guides.
  is_guide <- grepl(guide_pattern, features)
  features <- c(features[!is_guide], features[is_guide])
  is_guide <- grepl(guide_pattern, features)

  mat <- sparseMatrix(
    i = match(df_filtered$gene, features),
    j = match(df_filtered$cell, cells),
    x = df_filtered$count,
    dims = c(length(features), length(cells))
  )

  features_df <- data.frame(
    V1 = features,
    V2 = features,
    V3 = ifelse(is_guide, "CRISPR Guide Capture", "Gene Expression"),
    stringsAsFactors = FALSE
  )

  writeMM(mat, file.path(output_dir, "matrix.mtx"))
  write.table(features_df, file.path(output_dir, "features.tsv"),
              quote = FALSE, sep = "\t", col.names = FALSE, row.names = FALSE)
  write.table(cells, file.path(output_dir, "barcodes.tsv"),
              quote = FALSE, sep = "\t", col.names = FALSE, row.names = FALSE)

  list(features = features, cells = cells)
}

# Load the design CSV into two lookups:
#   $sublib_map : index barcode -> sublib label (also the expected-barcode list)
#   $biorep_map : RT barcode    -> bio_rep label
read_design <- function(design_file) {
  d <- read.csv(design_file, stringsAsFactors = FALSE)
  req <- c("barcode", "barcode_type", "label")
  if (!all(req %in% names(d)))
    stop("design_file must have columns: ", paste(req, collapse = ", "))
  sub <- d[d$barcode_type == "sublib", ]
  br  <- d[d$barcode_type == "bio_rep", ]
  list(sublib_map = setNames(sub$label, sub$barcode),
       biorep_map = setNames(br$label,  br$barcode))
}

# Field `bc_field` of each underscore-split cell barcode
bc_part <- function(cells, bc_field) {
  vapply(strsplit(cells, "_"), `[`, character(1), bc_field)
}

# gRNA -> target table for guides present in the matrix, with gene-symbol
# targets converted to Ensembl IDs.
prep_grna_targets <- function(grna_targets_file, features, gene_mapping) {
  grna_targets <- read.csv(grna_targets_file)
  grna_targets <- grna_targets[!duplicated(grna_targets), ]
  grna_targets %>%
    filter(grna_id %in% features) %>%
    left_join(gene_mapping, by = c("grna_target" = "hgnc_symbol")) %>%
    mutate(grna_target = ifelse(!is.na(ensembl_gene_id), ensembl_gene_id, grna_target)) %>%
    dplyr::select(-ensembl_gene_id)
}

# Knee-point detection on a per-sublib UMI-rank curve. Returns the cell rank at
# the detected knee, pushed earlier while the pre-knee point has too few UMIs.
get_knee_rank <- function(total_count, window, min_rank, max_rank, pre_frac, min_umi_pre) {
  total_count <- sort(total_count, decreasing = TRUE)
  n <- length(total_count)
  if (n <= window + min_rank) return(NA_integer_)

  y <- log10(total_count + 1)
  idx_start <- 1:(n - window)
  drop      <- y[idx_start] - y[idx_start + window]

  valid <- (idx_start >= min_rank) & (idx_start <= min(max_rank, n - window))
  if (!any(valid)) return(NA_integer_)

  i_max <- idx_start[valid][which.max(drop[valid])]
  repeat {
    pre_rank <- as.integer(i_max * (1 - pre_frac))
    if (pre_rank < min_rank) break
    pre_umi <- total_count[pre_rank]
    if (!is.na(pre_umi) && pre_umi < min_umi_pre) i_max <- pre_rank else break
  }
  as.integer(i_max * (1 - pre_frac))
}


####### ================================  MAIN  ===================================== #######

main <- function(cfg) {

  if (is.null(cfg$final_cell_thresh) || is.na(cfg$final_cell_thresh))
    stop("final_cell_thresh is not set. Pass --final-cell-thresh <N> (a cell RANK cutoff).")

  dir.create(cfg$plot_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)

  # ---- Read inputs -------------------------------------------------------
  cdna_data  <- read.csv(resolve_path(cfg$cdna_data_file, cfg$input_dir), sep = "\t")
  guides     <- read.table(resolve_path(cfg$guides_file, cfg$input_dir),
                           header = TRUE, sep = "\t")
  input_file <- read.csv(resolve_path(cfg$input_counts_file, cfg$input_dir),
                         sep = "\t", header = TRUE)

  # First existing of: configured map, output_dir cache; else biomaRt (saved to output_dir)
  gene_rds <- file.path(cfg$output_dir, "gene_to_ensembl.RDS")
  gm <- build_gene_mapping(
    cfg$targ_genes,
    cache_rds = Filter(file.exists, c(cfg$gene_to_ensembl_rds, gene_rds))[1],
    save_rds  = gene_rds
  )

  design     <- read_design(cfg$design_file)
  sublib_map <- design$sublib_map
  wells      <- unique(unname(sublib_map))

  # ---- Per-cell cDNA UMI totals, sublib assignment -----------------------
  cdna_summ <- cdna_data %>%
    filter(!sub("_.*", "", cell) %in% cfg$error_bcs) %>%
    group_by(cell) %>%
    summarize(total_count = sum(count), .groups = "drop") %>%
    mutate(sublib = unname(sublib_map[bc_part(cell, cfg$sublib_bc_field)])) %>%
    drop_na(sublib)

  # ---- Per-sublib multiplet trim -----------------------------------------
  # Per sublib: find knee rank k, then flag the top ceil(multiplet_top_frac * k)
  # cells by UMI count as suspected multiplets.
  knee_ranks <- sapply(wells, function(sl) {
    tc <- cdna_summ$total_count[cdna_summ$sublib == sl]
    if (!length(tc)) return(0L)
    get_knee_rank(tc, cfg$knee_window, cfg$knee_min_rank, cfg$knee_max_rank,
                  cfg$knee_pre_frac, cfg$knee_min_umi_pre)
  })

  cells_to_remove <- cdna_summ %>%
    group_by(sublib) %>%
    arrange(desc(total_count), .by_group = TRUE) %>%
    mutate(rank   = row_number(),
           keep_lo = !is.na(knee_ranks[sublib]) & rank <= knee_ranks[sublib],
           n_trim = ceiling(cfg$multiplet_top_frac * sum(keep_lo))) %>%
    ungroup() %>%
    filter(keep_lo & rank <= n_trim) %>%
    pull(cell)

  # ---- Global cell threshold + knee plot ---------------------------------
  thresh <- cfg$final_cell_thresh
  cdna_sort <- cdna_summ %>% arrange(desc(total_count))

  plot_df <- cdna_sort %>% filter(!cell %in% cells_to_remove)
  knee_plot <- ggplot(plot_df, aes(x = seq_len(nrow(plot_df)), y = total_count)) +
    geom_line() + scale_x_log10() + scale_y_log10() +
    labs(title = "Knee Plot of Summed Counts",
         x = "Ranked Cells (log scale)", y = "Total UMIs (log scale)") +
    theme_minimal() +
    geom_vline(xintercept = thresh, linetype = "dashed", color = "red") +
    annotate("text", x = thresh, y = max(plot_df$total_count),
             label = paste0(thresh, " cells"), color = "red", vjust = -0.5)
  ggsave(file.path(cfg$plot_dir, "cell_knee_plot.pdf"), knee_plot,
         width = 8, height = 6, dpi = 300)

  cells_above_knee <- head(cdna_sort$cell, thresh)
  cells_above_knee <- cells_above_knee[!cells_above_knee %in% cells_to_remove]

  # Keep only cells with a guide detected
  guide_cells <- unique(guides$cell[guides$cell %in% cells_above_knee &
                                    !grepl(NO_GUIDE_LABELS, guides$gRNA_name)])
  message("# cells above threshold: ", length(cells_above_knee),
          "; with guide: ", length(guide_cells))

  # ---- Write SCEPTRE input files -----------------------------------------
  out <- write_input_files(input_file, cfg$output_dir, guide_cells,
                           gm$gene_to_ensembl, cfg$guide_pattern)

  covariates <- data.frame(
    bio_rep = unname(design$biorep_map[bc_part(out$cells, cfg$rt_bc_field)]),
    sublib  = unname(sublib_map[bc_part(out$cells, cfg$sublib_bc_field)])
  )
  if (anyNA(covariates))
    stop(sum(!complete.cases(covariates)), " cells have a barcode not listed in design_file ",
         "(NA bio_rep/sublib). Add it to ", cfg$design_file, ".")
  write.table(covariates, file.path(cfg$output_dir, "covariates.tsv"))

  grna_targets <- prep_grna_targets(cfg$grna_targets_file, out$features, gm$gene_mapping)
  saveRDS(grna_targets, file.path(cfg$output_dir, "grna_target_data_frame.RDS"))

  message("Done. Outputs written to: ", cfg$output_dir)
  invisible(cfg$output_dir)
}


# =============================================================================
# Entry point. Sourcing this file defines everything but does NOT run main().
#
# Command-line usage:
#   Rscript create_input_files.R [--config config.yaml] [--final-cell-thresh N] ...
#
# If --config is omitted, config.yaml next to this script is used when present.
# Precedence (low -> high): built-in defaults < config file < individual flags.
#
# Interactive:  source("create_input_files.R"); cfg <- load_config("config.yaml"); main(cfg)
# =============================================================================
if (sys.nframe() == 0) {
  suppressPackageStartupMessages(library(optparse))

  option_list <- list(
    make_option("--config",            type = "character", default = NULL,
                help = "YAML config file. Default: config.yaml next to this script"),
    make_option("--input-dir",         type = "character", default = NULL,
                dest = "input_dir",     help = "Directory holding the snakemake count tables (required)"),
    make_option("--output-dir",        type = "character", default = NULL,
                dest = "output_dir",    help = "Where SCEPTRE input files are written (required)"),
    make_option("--plot-dir",          type = "character", default = NULL,
                dest = "plot_dir",      help = "Where cell_knee_plot.pdf is written. Default: output_dir"),
    make_option("--design-file",       type = "character", default = NULL,
                dest = "design_file",   help = "Barcode design CSV"),
    make_option("--grna-targets-file", type = "character", default = NULL,
                dest = "grna_targets_file"),
    make_option("--gene-to-ensembl-rds", type = "character", default = NULL,
                dest = "gene_to_ensembl_rds",
                help = "Prebuilt gene->ensembl RDS; skips the biomaRt call"),
    make_option("--final-cell-thresh", type = "integer", default = NULL,
                dest = "final_cell_thresh",
                help = "Global cell RANK cutoff on the combined knee plot")
  )

  opt <- parse_args(OptionParser(option_list = option_list))

  cfg <- get_config()

  script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  code_dir   <- dirname(normalizePath(sub("^--file=", "", script_arg[1])))

  # Config file: explicit --config, else config.yaml beside the script
  config_path <- opt$config
  if (is.null(config_path) && file.exists(file.path(code_dir, "config.yaml")))
    config_path <- file.path(code_dir, "config.yaml")
  if (!is.null(config_path)) {
    cfg <- apply_overrides(cfg, read_config_file(config_path), config_path)
    message("Applied config from: ", config_path)
  }

  # Individual flags override the config file
  opt$config <- NULL
  opt$help   <- NULL
  for (k in names(opt)) {
    if (!is.null(opt[[k]])) cfg[[k]] <- opt[[k]]
  }

  main(finalize_config(cfg, code_dir))
}
