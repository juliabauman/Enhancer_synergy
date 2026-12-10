library(dplyr)
library(stringr)
library(Matrix)
library(data.table)
library(tidyr)
library(ggplot2)


############# ========== Section: CONFIGS ========= ###############

get_config <- function() {
  
  # Directories
  home_path <- getwd()
  
  cfg <- list(home_path  = home_path,
    input_dir  = file.path(home_path, "counts"),
    output_dir = file.path(home_path, "matrix_files"),
    plot_dir   = file.path(home_path, "plots"),
    
    # Required input files
    cdna_data_file    = "combined_cDNA_counts.tsv",
    guides_file       = "guide_counts.txt",
    input_counts_file = "guide_cDNA_counts.tsv",   # the guide+cDNA long table
    grna_targets_file = file.path(home_path, "reference", "grna_target_data_frame.csv"),
    trnas             = "tRNA_assignments.txt",
    
    # Gene symbol --> ensembl ID mapping (named character vector, required)
    gene_to_ensembl_rds = file.path(home_path, "reference", "gene_to_ensembl.RDS"),
    
    # Experimental design file (mapping bc parts to biorep & sublibrary)
    design_file = file.path(home_path, "reference", "design.csv"),
    
    # Which field of the underscore-split cell bc holds covariate info:
    sublib_bc_field = 4,
    rt_bc_field = 1,
    
    # split-pipe allows these 1st round bcs which are not in my library, drop any instances of them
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
    
    # Guide-name regex pattern
    # A feature whose name matches this is named as "CRISPR Guide Capture" in features, everything else is a gene
    guide_pattern = "enh|_prom|TSS|DMC|safeTarg",
    
    # Knee-detection params (per-sublib)
    knee_window      = 1000,
    knee_min_rank    = 5000,
    knee_max_rank    = 60000,
    knee_pre_frac    = 0.25,
    knee_min_umi_pre = 25,
    multiplet_top_frac = 0.001,   # trim top 0.1% per SL as suspected multiplets
    
    # Final global cell threshold (cell RANK on the global knee plot).
    # Must be supplied at run time via --cell-thresh; the script runs
    # straight through and errors early if it is left NA.
    cell_thresh = NA_integer_,
    
    # Sublibs to drop entirely (set after viewing per-SL knee plots)
    bad_sls = character(0),

    # MYC-targeting cells are dropped from the matrix: the MYC sub-library was
    # cultured separately but pooled with the main library before split-pool barcoding;
    # drop any cell assignable to a MYC guide pair at >= myc_drop_min_umi UMIs (same as assg threhsold)
    myc_guide_pattern = "MYC",
    myc_drop_min_umi  = 3L
  )
  
  cfg
}



############ ======== Section: Functions ========= ############

# Resolve a possibly-relative filename against a base dir.
resolve_path <- function(f, base_dir) {
  if (is.null(f) || is.na(f)) return(NA_character_)
  if (grepl("^(/|~)", f)) f else file.path(base_dir, f)
}

# Load the gene symbol --> ensembl id map (named vector: names = symbols)
load_gene_mapping <- function(rds) {
  if (!file.exists(rds)) stop("gene_to_ensembl RDS not found: ", rds)
  gene_to_ensembl <- readRDS(rds)
  list(gene_mapping = data.frame(hgnc_symbol = names(gene_to_ensembl),
                                 ensembl_gene_id = unname(gene_to_ensembl),
                                 stringsAsFactors = FALSE),
       gene_to_ensembl = gene_to_ensembl)
}

##Write matrix.mtx file for a given subset of cells (cell_filter)
write_input_files <- function(input_file, output_dir, cell_filter, gene_to_ensembl) {
  
  # Filter cells by given criterion
  df_filtered <- input_file %>% filter(cell %in% cell_filter)
  
  # Replace genes with Ensembl ID, excluding guides
  df_filtered$gene <- sapply(df_filtered$gene, function(gene) {
    if (grepl("enh|_prom|DMC|safeTarg", gene)) {
      return(gene)  # keep orig name if it's a guide
    }
    gene_base <- as.character(gene)
    new_name <- gene_to_ensembl[gene_base]
    if (is.na(new_name)) return(gene_base)
    return(new_name)
  })

  # Guide pairs should be joined with "-"; normalize any "&" so the matrix,
  # features.tsv and grna targets all use the same names
  df_filtered$gene <- gsub("&", "-", df_filtered$gene)

  # Construct name correction: the ATP2A3_enh3_R DMC guides should be named "enh4_R"
  df_filtered$gene <- gsub("ATP2A3_enh3_R", "ATP2A3_enh4_R", df_filtered$gene, fixed = TRUE)

  # Recreate sparse matrix
  genes_filtered <- unique(df_filtered$gene)
  df_filtered$cell <- trimws(as.character(df_filtered$cell))
  cells_filtered <- unique(df_filtered$cell)
  
  gene_to_idx <- match(df_filtered$gene, genes_filtered)
  cell_to_idx <- match(df_filtered$cell, cells_filtered)
  
  matrix_filtered <- sparseMatrix(
    i = gene_to_idx,
    j = cell_to_idx,
    x = df_filtered$count,
    dims = c(length(genes_filtered), length(cells_filtered))
  )
  
  # Build features.tsv with 3 columns
  features_df <- data.frame(
    V1 = genes_filtered,
    V2 = genes_filtered,
    V3 = sapply(genes_filtered, function(gene) {
      if (grepl("enh|TSS|safeTarg", gene)) {
        return("CRISPR Guide Capture")
      }
      return("Gene Expression")
    }),
    stringsAsFactors = FALSE
  )
  
  # Write output files
  writeMM(matrix_filtered, file.path(output_dir, "matrix.mtx"))
  write.table(features_df, file.path(output_dir, "features.tsv"),
              quote = FALSE, sep = "\t", col.names = FALSE, row.names = FALSE)
  write.table(cells_filtered, file.path(output_dir, "barcodes.tsv"),
              quote = FALSE, sep = "\t", col.names = FALSE, row.names = FALSE)
}

# split-pipe allows some r1 barcodes which were not present in the primer plate, filter these out 
# (they're rare & pretty sure no cells with these bcs would pass, but just to be safe)
filter_bad_bcs <- function(input_file, cell_bc_col, error_bcs) {
  input_file %>%
    mutate(.part1 = sub("_.*", "", {{ cell_bc_col }})) %>%
    filter(!.part1 %in% error_bcs) %>%
    dplyr::select(-.part1)
}


#Load the per-run design file and build two named lookup vectors:
  #   $sublib_map : index barcode -> sublib label
  #   $biorep_map : RT barcode    -> bio_rep label
  read_design <- function(design_file) {
    d <- read.csv(design_file, stringsAsFactors = FALSE)
    req <- c("barcode", "barcode_type", "label")
    if (!all(req %in% names(d)))
      stop("design_file must have columns: ", paste(req, collapse = ", "))
    
    dup <- d$barcode[duplicated(paste(d$barcode_type, d$barcode))]
    if (length(dup))
      warning("Duplicate barcode(s) within a type in design_file: ",
              paste(unique(dup), collapse = ", "))
    
    sub <- d[d$barcode_type == "sublib", ]
    br  <- d[d$barcode_type == "bio_rep", ]
    list(
      sublib_map = setNames(sub$label, sub$barcode),
      biorep_map = setNames(br$label,  br$barcode)
    )
  }

# Assign bcs to corresponding covar
assign_from_barcode <- function(barcodes_df, map, bc_field) {
  bc <- vapply(strsplit(barcodes_df$V1, "_"), `[`, character(1), bc_field)
  data.frame(barcode = barcodes_df$V1, bc = bc,
             label = unname(map[bc]), stringsAsFactors = FALSE)
}


prep_grna_targets_file <- function(working_dir, gene_map, input_file) {
  
  grna_targets <- read.csv(input_file)
  grna_targets <- grna_targets[!duplicated(grna_targets), ]
  
  features <- read.table(file.path(working_dir, "features.tsv"),
                         sep = "\t",
                         header = FALSE,
                         quote = "",
                         fill = TRUE,
                         stringsAsFactors = FALSE)
  genes_filtered <- features$V1
  
  # Filter to guides actually present in matrix
  grna_targets <- grna_targets %>%
    filter(grna_id %in% genes_filtered)
  
  # Format promoter-targeting guides for Ensembl mapping
  grna_targets$grna_target <- gsub("_prom$", "", grna_targets$grna_target)
  
  grna_targets <- grna_targets %>%
    left_join(gene_map, by = c("grna_target" = "hgnc_symbol")) %>%
    mutate(grna_target = ifelse(!is.na(ensembl_gene_id), ensembl_gene_id, grna_target)) %>%
    dplyr::select(-ensembl_gene_id)
  
  return(grna_targets)
}


# Knee-point detection on a per-sublib UMI-rank curve. Returns the cell rank
# (and raw UMI cutoff) at the detected knee, pushing it earlier if the pre-knee
# point still has too few UMIs. 
get_knee_window <- function(df, window, min_rank, max_rank, pre_frac, min_umi_pre) {
  df <- df %>% arrange(desc(total_count))
  n  <- nrow(df)
  if (n <= window + min_rank)
    return(list(knee_rank = NA_integer_, umi_thresh = NA_real_))
  
  y <- log10(df$total_count + 1)
  idx_start <- 1:(n - window)
  idx_end   <- (1 + window):n
  drop      <- y[idx_start] - y[idx_end]
  
  valid <- (idx_start >= min_rank) & (idx_start <= min(max_rank, n - window))
  if (!any(valid))
    return(list(knee_rank = NA_integer_, umi_thresh = NA_real_))
  
  i_max <- idx_start[valid][which.max(drop[valid])]
  
  repeat {
    pre_rank <- as.integer(i_max * (1 - pre_frac))
    if (pre_rank < min_rank) break
    pre_umi <- df$total_count[pre_rank]
    if (!is.na(pre_umi) && pre_umi < min_umi_pre) i_max <- pre_rank else break
  }
  
  list(knee_rank  = as.integer(i_max * (1 - pre_frac)),
       umi_thresh = df$total_count[i_max])
}



####### ================================  MAIN  ===================================== #######


main <- function(cfg) {

  # Threshold must be supplied up front (--cell-thresh)
  if (is.na(cfg$cell_thresh)) {
    stop("cell_thresh is not set. Pass --cell-thresh <N> (a cell RANK cutoff).")
  }

  dir.create(cfg$plot_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)
  
  # ---- Read inputs -------------------------------------------------------
  cdna_data  <- read.csv(resolve_path(cfg$cdna_data_file, cfg$input_dir), sep = "\t")
  guides     <- read.table(resolve_path(cfg$guides_file, cfg$input_dir),
                           header = TRUE, sep = "\t")
  # CROP_counts.txt ships columns: cell / Guide1-Guide2_Name / UMI_Count, but the
  # QC code below expects `gene` (guide name) and `count`. Normalize the names.
  if (!"gene" %in% names(guides)) {
    guide_name_col <- grep("Guide.*Name", names(guides), value = TRUE)[1]
    if (!is.na(guide_name_col))
      names(guides)[names(guides) == guide_name_col] <- "gene"
  }
  if (!"count" %in% names(guides) && "UMI_Count" %in% names(guides))
    names(guides)[names(guides) == "UMI_Count"] <- "count"
  input_file <- read.csv(resolve_path(cfg$input_counts_file, cfg$input_dir),
                         sep = "\t", header = TRUE)

  # Per-cell tRNA assignment (one tRNA per cell). Not used in the main analysis,
  # carried through only as a QC covariate. Large file -> read with fread and
  # keep just the two columns we need.
  trnas <- fread(resolve_path(cfg$trnas, cfg$input_dir),
                 sep = "\t", header = TRUE,
                 select = c("cell", "tRNA"), data.table = FALSE)

  # ---- Gene mapping ------------------------------------------------------
  gm <- load_gene_mapping(cfg$gene_to_ensembl_rds)
  gene_mapping    <- gm$gene_mapping
  gene_to_ensembl <- gm$gene_to_ensembl
  
  # ---- Experimental design (per-run barcode assignments) -----------------
  design     <- read_design(resolve_path(cfg$design_file, cfg$input_dir))
  sublib_map <- design$sublib_map
  biorep_map <- design$biorep_map
  wells      <- unique(unname(sublib_map))
  
  # ---- Pre-processing ----------------------------------------------------
  cdna_data <- filter_bad_bcs(cdna_data, cell, cfg$error_bcs)
  
  # ---- Sublib assignment & per-SL summary --------------------------------
  cdna_data_summ <- cdna_data %>%
    group_by(cell) %>%
    summarize(total_count = sum(count), .groups = "drop") %>%
    mutate(index  = vapply(strsplit(cell, "_"), `[`, character(1), cfg$sublib_bc_field),
           sublib = unname(sublib_map[index])) %>%
    dplyr::select(cell, sublib, total_count)
  
  n_na <- sum(is.na(cdna_data_summ$sublib))
  message("# cells with unmapped sublib (dropped): ", n_na)
  cdna_data_summ <- drop_na(cdna_data_summ)
  
  # ---- Per-SL knee plots -------------------------------------------------
  # For QC (can drop any SLs that don't have a clear knee/otherwise look funny)
  knee_ranks <- setNames(numeric(length(wells)), wells)
  
  for (sl in wells) {
    sub_df <- cdna_data_summ %>%
      filter(sublib == sl) %>%
      arrange(desc(total_count)) %>%
      mutate(rank = row_number())
    if (nrow(sub_df) == 0) { message("No cells for sublib ", sl, "; skipping."); next }
    
    #Auto detect per-SL knee point
    knee_ranks[sl] <- get_knee_window(sub_df, cfg$knee_window, cfg$knee_min_rank,
                                      cfg$knee_max_rank, cfg$knee_pre_frac,
                                      cfg$knee_min_umi_pre)$knee_rank
  }
  
  # All SL knee plots in one plot
  plot_df <- cdna_data_summ %>%
    filter(sublib %in% wells) %>%
    group_by(sublib) %>%
    arrange(desc(total_count), .by_group = TRUE) %>%
    mutate(rank = row_number()) %>%
    ungroup()
  
  p_all <- ggplot(plot_df, aes(rank, total_count)) +
    geom_line() +
    geom_vline(data = tibble(sublib = names(knee_ranks),
                             knee_rank = as.integer(knee_ranks)),
               aes(xintercept = knee_rank), linetype = "dashed", color = "red") +
    scale_x_log10() + scale_y_log10() +
    facet_wrap(~ sublib, scales = "free_x") +
    labs(title = "Knee plots across all sublibraries",
         x = "Cell rank (descending UMIs)", y = "Total UMIs") +
    theme_minimal()
  ggsave(file.path(cfg$plot_dir, "knee_all_sublibs.pdf"), p_all,
         width = 12, height = 9, dpi = 300)
  
  # ---- Drop bad SLs (if any, none in Screen 2) + trim per-SL possible multiplets ----------------------
  cdna_data_summ <- cdna_data_summ %>% filter(!sublib %in% cfg$bad_sls)
  
  # The per-SL knee is used only to size the possible multiplet trim: in each SL, there's often a tiny 2nd knee at the top,
  # so we remove top n UMI/cell cells per SL as suspected multiplets
  knee_df <- tibble(sublib = names(knee_ranks), knee_rank = as.integer(knee_ranks))
  ranked <- plot_df %>%
    left_join(knee_df, by = "sublib") %>%
    mutate(above_knee = !is.na(knee_rank) & rank <= knee_rank)

  trimmed <- ranked %>%
    group_by(sublib) %>%
    mutate(n_above_knee = sum(above_knee),
           n_trim       = ceiling(cfg$multiplet_top_frac * n_above_knee),
           is_multiplet = above_knee & rank <= n_trim) %>%
    ungroup()

  cells_to_remove <- trimmed$cell[trimmed$is_multiplet]
  
  
  # ---- Global knee plot for cell set selection -------------------------------
  cdna_sort <- cdna_data_summ %>%
    filter(!cell %in% cells_to_remove) %>%
    arrange(desc(total_count))
  
  test_thresh <- cfg$cell_thresh
  knee_plot <- ggplot(cdna_sort, aes(x = seq_len(nrow(cdna_sort)), y = total_count)) +
    geom_line() + scale_x_log10() + scale_y_log10() +
    labs(title = "Knee Plot of Summed Counts",
         x = "Ranked Cells (log scale)", y = "Total UMIs (log scale)") +
    theme_minimal() +
    geom_vline(xintercept = test_thresh, linetype = "dashed", color = "red") +
    annotate("text", x = test_thresh, y = max(cdna_sort$total_count),
             label = paste0(test_thresh, " cells"), color = "red", vjust = -0.5)
  ggsave(file.path(cfg$plot_dir, "cell_knee_plot.pdf"), knee_plot,
         width = 8, height = 6, dpi = 300)
  
  # ---- Final cell filtering + QC -----------------------------------------
  cdna_data <- cdna_data %>% filter(cell %in% cdna_data_summ$cell)  # kept SLs only
  
  cell_umi_counts <- cdna_data %>%
    group_by(cell) %>% summarize(total_umi = sum(count), .groups = "drop") %>%
    arrange(desc(total_umi))
  
  cells_above_knee <- cell_umi_counts %>% slice_head(n = cfg$cell_thresh) %>% pull(cell)
  cells_above_knee <- cells_above_knee[!cells_above_knee %in% cells_to_remove]
  message("# retained cells: ", length(cells_above_knee))
  
  # QC stats
  subs_cdna  <- cdna_data %>% filter(cell %in% cells_above_knee)
  umi_p_cell <- subs_cdna %>% group_by(cell) %>%
    summarise(total_count = sum(count, na.rm = TRUE), .groups = "drop")
  message("Average cDNA UMIs/cell: ", mean(umi_p_cell$total_count))
  
  guides <- guides %>% filter(cell %in% cells_above_knee) %>%
    filter(!grepl("No match found", gene))
  crop_p_cell <- guides %>% group_by(cell) %>%
    summarise(total_count = sum(count, na.rm = TRUE), .groups = "drop")
  message("Average CROP UMIs/cell: ", mean(crop_p_cell$total_count))
  
  guides_p_cell <- guides %>% group_by(cell) %>% summarise(n_guides = n(), .groups = "drop")
  message("Average n guides/cell: ", mean(guides_p_cell$n_guides))
  message("% of 'good' cells with guide detected: ",
          length(unique(guides$cell)) / length(unique(subs_cdna$cell)) * 100, " %")
  
  # Only keep cells that have at least one gRNA pair detected
  cells_above_knee_wGuide <- unique(guides$cell)

  # Drop MYC-targeting cells (see get_config()); list written for provenance
  myc_hit   <- grepl(cfg$myc_guide_pattern, guides$gene) & guides$count >= cfg$myc_drop_min_umi
  myc_cells <- unique(guides$cell[myc_hit])
  message("# dropping ", length(myc_cells), " of ", length(cells_above_knee_wGuide),
          " guide+ cells carrying a MYC guide pair at >= ", cfg$myc_drop_min_umi, " UMI")
  cells_above_knee_wGuide <- setdiff(cells_above_knee_wGuide, myc_cells)
  writeLines(myc_cells, file.path(cfg$output_dir, "dropped_MYC_cells.txt"))
  
  # ---- Write input files -----------------
  write_input_files(input_file, cfg$output_dir, cells_above_knee_wGuide, gene_to_ensembl)
  
  # Covariates
  barcodes_file <- read.table(file.path(cfg$output_dir, "barcodes.tsv"),
                              header = FALSE, sep = "\t")
  sl_df <- assign_from_barcode(barcodes_file, sublib_map, cfg$sublib_bc_field)
  br_df <- assign_from_barcode(barcodes_file, biorep_map, cfg$rt_bc_field)
  # tRNA covariate: look each cell's full barcode up in the assignment table.
  # Cells with no tRNA call get NA (QC-only column, not part of main analysis).
  trna_map <- setNames(trnas$tRNA, trnas$cell)
  extra_covariates <- data.frame(bio_rep = br_df$label,
                                 sublib  = sl_df$label,
                                 tRNA    = unname(trna_map[barcodes_file$V1]))
  write.table(extra_covariates, file.path(cfg$output_dir, "covariates.tsv"))

  # Per-sublib QC summary on the final cell set
  sublib_summ <- data.frame(cell = barcodes_file$V1, sublib = sl_df$label) %>%
    left_join(dplyr::rename(umi_p_cell,  cdna_umis = total_count), by = "cell") %>%
    left_join(dplyr::rename(crop_p_cell, crop_umis = total_count), by = "cell") %>%
    left_join(guides_p_cell, by = "cell") %>%
    group_by(sublib) %>%
    summarise(n_cells       = n(),
              avg_cdna_umis = mean(cdna_umis),
              avg_crop_umis = mean(crop_umis),
              avg_n_guides  = mean(n_guides),
              .groups = "drop")
  #write.csv(sublib_summ, file.path(cfg$plot_dir, "sublib_qc_summary.csv"), row.names = FALSE)
  
  # grna targets
  grna_targets <- prep_grna_targets_file(cfg$output_dir, gene_mapping,
                                         resolve_path(cfg$grna_targets_file, cfg$input_dir))
  saveRDS(grna_targets, file.path(cfg$output_dir, "grna_target_data_frame.RDS"))
  
  message("\nDone. Outputs written to: ", cfg$output_dir)
  invisible(cfg$output_dir)
}


# =============================================================================
# Entry point; sourcing this file defines everything but does NOT run main()
#
# Command-line usage:
#   Rscript create_input_files.R \
#       --home-path /path/to/run \
#       --input-dir /path/to/run/counts \
#       --output-dir /path/to/run/matrix_files \
#       --plot-dir /path/to/run/plots \
#       --design-file /path/to/run/design.csv \
#       --cell-thresh n
#
# Unset flags fall back to get_config() defaults.
# Precedence (low -> high): built-in defaults < --config RDS < individual flags.
# Paths given as bare file names still resolve against --input-dir at read time.
#
# Interactive:  source("create_input_files.R"); cfg <- get_config(); main(cfg)
# =============================================================================
if (sys.nframe() == 0) {
  suppressPackageStartupMessages(library(optparse))
  
  option_list <- list(
    make_option("--config",            type = "character", default = NULL,
                help = "Path to an RDS file holding a named list of config overrides"),
    make_option("--home-path",         type = "character", default = NULL,
                dest = "home_path",     help = "Run root directory"),
    make_option("--input-dir",         type = "character", default = NULL,
                dest = "input_dir",     help = "Directory bare input filenames resolve against"),
    make_option("--output-dir",        type = "character", default = NULL,
                dest = "output_dir",    help = "Where input files are written"),
    make_option("--plot-dir",          type = "character", default = NULL,
                dest = "plot_dir",      help = "Where knee plots are written"),
    make_option("--design-file",       type = "character", default = NULL,
                dest = "design_file",   help = "Per-run barcode design CSV"),
    make_option("--cdna-data-file",    type = "character", default = NULL,
                dest = "cdna_data_file"),
    make_option("--guides-file",       type = "character", default = NULL,
                dest = "guides_file"),
    make_option("--input-counts-file", type = "character", default = NULL,
                dest = "input_counts_file"),
    make_option("--trnas-file",        type = "character", default = NULL,
                dest = "trnas"),
    make_option("--grna-targets-file", type = "character", default = NULL,
                dest = "grna_targets_file"),
    make_option("--gene-to-ensembl-rds", type = "character", default = NULL,
                dest = "gene_to_ensembl_rds",
                help = "Gene symbol -> ensembl ID RDS (default: <home>/reference/gene_to_ensembl.RDS)"),
    # Set this to test thresholds on the cell knee plot, & use for final cell filtering when decided
    make_option("--cell-thresh", type = "integer", default = NULL,
                dest = "cell_thresh",
                help = "Global cell RANK cutoff on the combined knee plot. Required."),
    make_option("--bad-sls",           type = "character", default = NULL,
                dest = "bad_sls",
                help = "Comma-separated sublib labels to drop entirely (e.g. c9,d11)")
  )
  
  opt <- parse_args(OptionParser(option_list = option_list))
  
  # Start from defaults
  cfg <- get_config()
  
  # Layer 1: RDS override file (if provided)
  if (!is.null(opt$config) && nzchar(opt$config)) {
    override <- readRDS(opt$config)
    cfg[names(override)] <- override
    message("Applied config overrides from: ", opt$config)
  }
  
  # Layer 2: individual CLI flags (highest precedence). Only non-NULL flags apply.
  opt$config <- NULL                      # not a cfg field
  if (!is.null(opt$bad_sls)) {            # split comma list into a character vector
    cfg$bad_sls <- trimws(strsplit(opt$bad_sls, ",")[[1]])
    opt$bad_sls <- NULL
  }
  
  # If --home-path changed but a dependent dir wasn't explicitly set (by flag or
  # RDS), re-derive it so the whole tree moves with home_path.
  hp_changed <- !is.null(opt$home_path) && opt$home_path != cfg$home_path
  derived <- list(
    input_dir  = function(hp) file.path(hp, "counts"),
    output_dir = function(hp) file.path(hp, "matrix_files"),
    plot_dir   = function(hp) file.path(hp, "plots")
  )
  
  for (k in names(opt)) {
    if (k == "help") next
    if (!is.null(opt[[k]])) cfg[[k]] <- opt[[k]]
  }
  if (hp_changed) {
    for (d in names(derived)) {
      # only re-derive if the user did NOT set this dir explicitly via flag
      if (is.null(opt[[d]])) cfg[[d]] <- derived[[d]](cfg$home_path)
    }
  }
  
  main(cfg)
}
