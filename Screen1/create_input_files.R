library(dplyr)
library(stringr)
library(Matrix)
library(data.table)
library(biomaRt)
library(tidyr)
library(ggplot2)



############# ========== Section: CONFIGS ========= ###############

# Built-in defaults. Machine-specific paths are NOT set here: they come from a
# YAML config (see config.example.yaml) and/or command-line flags.
# Keys in HOME_RELATIVE_KEYS may be relative paths; they resolve against
# home_path. The input table names (cdna_data_file, guides_file,
# input_counts_file, trnas) resolve against input_dir at read time.
HOME_RELATIVE_KEYS <- c("input_dir", "output_dir", "plot_dir", "design_file",
                        "all_guides_file", "grna_targets_file", "gene_to_ensembl_rds")

get_config <- function() {

  cfg <- list(home_path  = NULL,   # required: run root directory (config.yaml or --home-path)
    input_dir  = "outputs",
    output_dir = file.path("final_analysis", "matrix_files"),
    plot_dir   = file.path("final_analysis", "plots"),

    # Required input files (live under input_dir = Data/, matching create_sceptre_files.R)
    all_guides_file   = "all_spacer_pairs_rc.csv",
    cdna_data_file    = "combined_cDNA_counts.tsv",
    guides_file       = "guide_counts.txt",
    input_counts_file = "guide_cDNA_counts.tsv",   # the guide+cDNA long table
    grna_targets_file = "grna_target_data_frame_sceptre.csv",
    trnas             = NULL,   # no per-cell tRNA assignment for this run; QC-only covariate skipped

    # Gene / ensembl ID mapping (the `genes` list from create_sceptre_files.R)
    targ_genes = c('AKIRIN1','ANXA1','APH1A','ARIH2','ARL4A','ATF7IP2','ATP2A3','BEX2',
                   'CTSL','DDIT4','EIF2A','FN1','HHEX','IARS2','KHDRBS1','MACF1','MFGE8',
                   'MRPL19','MTX1','NET1','PIM1','PRKAR2B','PRKCB','PRPF38A','RHAG','RPA2',
                   'SLC25A37','SS18L2','SSR3','XPO1'),
    # If a prebuilt mapping exists, set this to its path to skip the biomaRt call.
    gene_to_ensembl_rds = NULL,   # path
    
    # Experimental design file (per-run barcode assignments)
    # A CSV describing which barcodes are expected & what they mean for covars. Long format:
    #   barcode,barcode_type,label
    #   AAGTAGAG,sublib,AAGTAGAG      # label may just repeat the barcode...
    #   ACACGATC,sublib,ACACGATC     # ...or be a friendly name if you want one
    #   CATTCCTA,bio_rep,BR1
    #   CATGTCTC,bio_rep,BR2
    #   ...
    # 'sublib' rows double as the expected-barcode list: any index barcode NOT
    # listed here yields NA sublib and its cells are dropped. 'bio_rep' rows map
    # the RT barcode (field 1) to a replicate label. This is the SINGLE SOURCE
    # OF TRUTH for both, and it differs per run.
    design_file = "design.csv",
    
    # Which field of the underscore-split cell bc holds covariate info:
    sublib_bc_field = 4,
    rt_bc_field = 1,
    
    # ---- split-pipe spurious first-barcodes to drop -----------------------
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
    
    # Guide-name pattern (SINGLE regex used everywhere)
    # A feature whose name matches this is treated as a CRISPR guide (kept as-is,
    # classified as "CRISPR Guide Capture"); everything else is a gene.
    guide_pattern = "enh|_prom|TSS|DMC|NT|safeTarg",
    
    # Knee-detection params (per-sublib)
    knee_window      = 1000,
    knee_min_rank    = 5000,
    knee_max_rank    = 60000,
    knee_pre_frac    = 0.25,
    knee_min_umi_pre = 25,
    multiplet_top_frac = 0.001,   # trim top 0.1% per SL as suspected multiplets
    
    # Final global cell threshold (cell RANK on the global knee plot).
    # Set to the value used in create_sceptre_files.R (120000). Override at run
    # time with --final-cell-thresh after inspecting the knee plots if needed.
    final_cell_thresh = 120000L,
    
    # Sublibs to drop entirely (set after viewing per-SL knee plots)
    bad_sls = character(0)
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

# Check home_path is set and make HOME_RELATIVE_KEYS absolute.
finalize_config <- function(cfg) {
  if (is.null(cfg$home_path) || !nzchar(cfg$home_path))
    stop("home_path is not set. Put it in config.yaml or pass --home-path.")
  cfg$home_path <- path.expand(cfg$home_path)
  for (k in HOME_RELATIVE_KEYS) {
    if (!is.null(cfg[[k]])) cfg[k] <- list(resolve_path(cfg[[k]], cfg$home_path))
  }
  cfg
}

# Interactive helper: cfg <- load_config("Screen1/config.yaml"); main(cfg)
load_config <- function(path) {
  finalize_config(apply_overrides(get_config(), read_config_file(path), path))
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
  list(gene_mapping = gene_mapping,
       gene_to_ensembl = gene_to_ensembl,
       ensembl_to_gene = setNames(names(gene_to_ensembl), gene_to_ensembl))
}

##Write new matrix.mtx file for a given subset of cells (requires list of cells --> "cell_filter")
write_input_files <- function(input_file, output_dir, cell_filter, gene_to_ensembl) {

  # TSS guides are named [gene]_# in the raw counts; rename to [gene]_TSS# (as in
  # Scripts/archive/create_sceptre_files.R) so they match grna_target_data_frame_sceptre.csv
  # and are classified as guides rather than genes below
  is_tss <- grepl("^[A-Za-z0-9]+_[0-9]+$", input_file$gene) &
    !grepl("^(NT|safeTarg|DMC)_", input_file$gene)
  input_file$gene[is_tss] <- sub("_([0-9]+)$", "_TSS\\1", input_file$gene[is_tss])

  # Filter cells by given criterion
  df_filtered <- input_file %>% filter(cell %in% cell_filter)
  
  #Remove "No match/spacer found" guide rows
  df_filtered <- df_filtered %>% filter(!grepl("No match found", gene))
  df_filtered <- df_filtered %>% filter(!grepl("No spacer found", gene))
  
  # Replace genes with Ensembl ID, excluding guides
  df_filtered$gene <- sapply(df_filtered$gene, function(gene) {
    if (grepl("enh|_prom|TSS|DMC|safeTarg", gene)) {
      return(gene)  # keep original name if it's a guide
    }
    gene_base <- as.character(gene)
    new_name <- gene_to_ensembl[gene_base]
    if (is.na(new_name)) return(gene_base)
    return(new_name)
  })
  
  # Recreate sparse matrix
  genes_filtered <- unique(df_filtered$gene)
  df_filtered$cell <- trimws(as.character(df_filtered$cell))
  cells_filtered <- unique(df_filtered$cell)

  # sceptre's import_data_from_cellranger() remaps each modality's rows by
  # subtracting the modality's MIN row index (a pure shift), which is only valid
  # if every modality occupies a CONTIGUOUS block of rows. `unique()` above
  # orders features by first appearance, interleaving genes and guides -> the
  # non-contiguous Gene Expression block produces a corrupt sparse matrix
  # (row indices > nrow) and segfaults in compute_cell_covariates_cpp. Group the
  # features into contiguous modality blocks (genes first, then guides), matching
  # the V3 modality rule used below.
  is_guide <- grepl("enh|TSS|NT|safeTarg", genes_filtered)
  genes_filtered <- c(genes_filtered[!is_guide], genes_filtered[is_guide])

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
      if (grepl("enh|TSS|NT|safeTarg", gene)) {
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

# split-pipe calls a small # of barcodes which were not present in the primer plate; filter these out
filter_bad_bcs <- function(input_file, cell_bc_col, error_bcs) {
  input_file %>%
    mutate(.part1 = sub("_.*", "", {{ cell_bc_col }})) %>%
    filter(!.part1 %in% error_bcs) %>%
    dplyr::select(-.part1)
}


#Load the per-run design file and build two named lookup vectors:
  #   $sublib_map : index barcode -> sublib label (also the expected-barcode list)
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

# Generic: assign a label to each barcode by splitting on "_" and looking up
# the given field in a named map. Unmapped barcodes -> NA.
assign_from_barcode <- function(barcodes_df, map, bc_field) {
  bc <- vapply(strsplit(barcodes_df$V1, "_"), `[`, character(1), bc_field)
  data.frame(barcode = barcodes_df$V1, bc = bc,
             label = unname(map[bc]), stringsAsFactors = FALSE)
}


prep_grna_targets_file <- function(working_dir, gene_map, input_file) {
  
  grna_targets <- read.csv(input_file)
  
  grna_targets <- grna_targets[!duplicated(grna_targets), ] #there were some duplicate rows previously
  
  features <- read.table(file.path(working_dir, "features.tsv"),
                         sep = "\t",
                         header = FALSE,
                         quote = "",         # disables quote handling
                         fill = TRUE,        # fills missing columns with NA
                         stringsAsFactors = FALSE)
  genes_filtered <- gsub("&", "-", features$V1)
  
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

  # Threshold must be supplied up front (--final-cell-thresh). The script runs
  # straight through; there is no longer a stop-after-knee-plot first pass.
  if (is.na(cfg$final_cell_thresh)) {
    stop("final_cell_thresh is not set. Pass --final-cell-thresh <N> (a cell RANK cutoff).")
  }

  dir.create(cfg$plot_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(cfg$plot_dir, "SL_knee_plots"), recursive = TRUE, showWarnings = FALSE)
  dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)
  
  # ---- Read inputs -------------------------------------------------------
  cdna_data  <- read.csv(resolve_path(cfg$cdna_data_file, cfg$input_dir), sep = "\t")
  guides     <- read.table(resolve_path(cfg$guides_file, cfg$input_dir),
                           header = TRUE, sep = "\t")
  # CROP_counts.txt ships columns: cell / Guide1-Guide2_Name / UMI_Count, but the
  # QC code below expects `gene` (guide name) and `count`. Normalize the names.
  if (!"gene" %in% names(guides)) {
    guide_name_col <- grep("Guide.*Name|gRNA_?name", names(guides),
                           value = TRUE, ignore.case = TRUE)[1]
    if (!is.na(guide_name_col))
      names(guides)[names(guides) == guide_name_col] <- "gene"
  }
  if (!"count" %in% names(guides) && "UMI_Count" %in% names(guides))
    names(guides)[names(guides) == "UMI_Count"] <- "count"
  input_file <- read.csv(resolve_path(cfg$input_counts_file, cfg$input_dir),
                         sep = "\t", header = TRUE)

  # Per-cell tRNA assignment (one tRNA per cell). Not used in the main analysis,
  # carried through only as a QC covariate. Large file -> read with fread and
  # keep just the two columns we need. Optional: if cfg$trnas is NULL the tRNA
  # covariate is skipped entirely (as in create_sceptre_files.R).
  trnas <- if (!is.null(cfg$trnas)) {
    fread(resolve_path(cfg$trnas, cfg$input_dir),
          sep = "\t", header = TRUE,
          select = c("cell", "tRNA"), data.table = FALSE)
  } else NULL

  # ---- Gene mapping ------------------------------------------------------
  # Reuse a previously saved mapping to skip the (sometimes hanging) biomaRt
  # call. An explicit --gene-to-ensembl-rds wins; otherwise fall back to the
  # RDS this script itself saves under output_dir, which build_gene_mapping
  # only loads if it already exists (so the first run still builds it).
  gene_rds <- file.path(cfg$output_dir, "gene_to_ensembl.RDS")
  gm <- build_gene_mapping(
    cfg$targ_genes,
    cache_rds = if (!is.null(cfg$gene_to_ensembl_rds)) cfg$gene_to_ensembl_rds else gene_rds,
    save_rds  = gene_rds
  )
  gene_mapping    <- gm$gene_mapping
  gene_to_ensembl <- gm$gene_to_ensembl
  
  # ---- Experimental design (per-run barcode assignments) -----------------
  design     <- read_design(resolve_path(cfg$design_file, cfg$input_dir))
  sublib_map <- design$sublib_map
  biorep_map <- design$biorep_map
  wells      <- unique(unname(sublib_map))
  
  # ---- Pre-processing ----------------------------------------------------
  cdna_data <- filter_bad_bcs(cdna_data, cell, cfg$error_bcs)
  
  # ---- Per-SL summary + sublib assignment --------------------------------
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
  knee_ranks <- setNames(numeric(length(wells)), wells)
  
  for (sl in wells) {
    sub_df <- cdna_data_summ %>%
      filter(sublib == sl) %>%
      arrange(desc(total_count)) %>%
      mutate(rank = row_number())
    if (nrow(sub_df) == 0) { message("No cells for sublib ", sl, "; skipping."); next }
    
    threshold <- get_knee_window(sub_df, cfg$knee_window, cfg$knee_min_rank,
                                 cfg$knee_max_rank, cfg$knee_pre_frac,
                                 cfg$knee_min_umi_pre)$knee_rank
    knee_ranks[sl] <- threshold
    
    p <- ggplot(sub_df, aes(rank, total_count)) +
      geom_line() + scale_x_log10() + scale_y_log10() +
      labs(title = paste0("Knee Plot - Sublib ", sl),
           x = "Cells (log)", y = "Total UMIs (log scale)") +
      theme_minimal() +
      geom_vline(xintercept = threshold, linetype = "dashed", color = "red")
    ggsave(file.path(cfg$plot_dir, "SL_knee_plots", paste0("knee_", sl, ".pdf")),
           p, width = 6, height = 5, dpi = 300)
  }
  
  # Combined per-SL plot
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
  
  # ---- Drop bad SLs + trim per-SL multiplets -----------------------------
  cdna_data_summ <- cdna_data_summ %>% filter(!sublib %in% cfg$bad_sls)
  
  knee_df <- tibble(sublib = names(knee_ranks), knee_rank = as.integer(knee_ranks))
  ranked <- plot_df %>%
    left_join(knee_df, by = "sublib") %>%
    mutate(keep_lo = !is.na(knee_rank) & rank <= knee_rank)
  
  trimmed <- ranked %>%
    group_by(sublib) %>%
    mutate(N_kept  = sum(keep_lo),
           n_trim  = ceiling(cfg$multiplet_top_frac * N_kept),
           rank_hi = if_else(keep_lo, rank(-total_count, ties.method = "first"),
                             NA_integer_),
           keep_hi = if_else(keep_lo, rank_hi > n_trim, FALSE)) %>%
    ungroup()
  
  # Cells to REMOVE: below-knee AND in the top fraction (suspected multiplets)
  cells_to_remove <- (trimmed %>% filter(keep_hi == FALSE & keep_lo == TRUE))$cell
  
  # ---- Global knee plot --------------------------------------------------
  cdna_sort <- cdna_data_summ %>%
    filter(!cell %in% cells_to_remove) %>%
    arrange(desc(total_count))
  
  test_thresh <- cfg$final_cell_thresh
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
  thresh <- cfg$final_cell_thresh
  cdna_data <- cdna_data %>% filter(cell %in% cdna_data_summ$cell)  # kept SLs only
  
  cell_umi_counts <- cdna_data %>%
    group_by(cell) %>% summarize(total_umi = sum(count), .groups = "drop") %>%
    arrange(desc(total_umi))
  
  cells_above_knee <- cell_umi_counts %>% slice_head(n = thresh) %>% pull(cell)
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
  
  # Per-sublib QC
  umi_p_cell <- umi_p_cell %>%
    mutate(index  = vapply(strsplit(cell, "_"), `[`, character(1), cfg$sublib_bc_field),
           sublib = sublib_map[index])
  crop_p_cell <- crop_p_cell %>%
    mutate(index  = vapply(strsplit(cell, "_"), `[`, character(1), cfg$sublib_bc_field),
           sublib = sublib_map[index])
  avg_by_sublib   <- umi_p_cell  %>% group_by(sublib) %>%
    summarise(avg_cdna_count = mean(total_count), .groups = "drop")
  avg_crop_sublib <- crop_p_cell %>% group_by(sublib) %>%
    summarise(avg_crop_count = mean(total_count), .groups = "drop")
  avg_p_sublib_summ <- merge(avg_crop_sublib, avg_by_sublib, by = "sublib")
  
  # Only keep cells that actually have a guide detected
  cells_above_knee_wGuide <- unique(guides$cell)
  
  # ---- Write SCEPTRE input files (all to ONE output_dir) -----------------
  write_input_files(input_file, cfg$output_dir, cells_above_knee_wGuide,
                    gene_to_ensembl)
  
  # Strip ampersands from the features file we just wrote (same dir!)
  feats_path <- file.path(cfg$output_dir, "features.tsv")
  feats <- read.table(feats_path, header = FALSE, sep = "\t",
                      quote = "", comment.char = "", fill = TRUE,
                      stringsAsFactors = FALSE)
  feats$V1 <- gsub("&", "-", feats$V1)
  feats$V2 <- gsub("&", "-", feats$V2)
  write.table(feats, feats_path, quote = FALSE, sep = "\t",
              row.names = FALSE, col.names = FALSE)
  
  # Covariates
  barcodes_file <- read.table(file.path(cfg$output_dir, "barcodes.tsv"),
                              header = FALSE, sep = "\t")
  sl_df <- assign_from_barcode(barcodes_file, sublib_map, cfg$sublib_bc_field)
  br_df <- assign_from_barcode(barcodes_file, biorep_map, cfg$rt_bc_field)
  # tRNA covariate: look each cell's full barcode up in the assignment table.
  # Cells with no tRNA call get NA (QC-only column, not the main analysis).
  # Skipped when no tRNA file was supplied.
  extra_covariates <- data.frame(bio_rep = br_df$label,
                                 sublib  = sl_df$label)
  if (!is.null(trnas)) {
    trna_map <- setNames(trnas$tRNA, trnas$cell)
    extra_covariates$tRNA <- unname(trna_map[barcodes_file$V1])
  }
  write.table(extra_covariates, file.path(cfg$output_dir, "covariates.tsv"))
  
  # grna targets
  grna_targets <- prep_grna_targets_file(cfg$output_dir, gene_mapping,
                                         resolve_path(cfg$grna_targets_file, cfg$input_dir))
  saveRDS(grna_targets, file.path(cfg$output_dir, "grna_target_data_frame.RDS"))
  
  message("\nDone. Outputs written to: ", cfg$output_dir)
  invisible(cfg$output_dir)
}


# =============================================================================
# Entry point. Sourcing this file defines everything but does NOT run main().
#
# Command-line usage:
#   Rscript create_input_files.R --config config.yaml [--final-cell-thresh N] ...
#
# If --config is omitted, config.yaml next to this script is used when present.
# Precedence (low -> high): built-in defaults < config file < individual flags.
# home_path is required (config or --home-path). Relative paths for the keys in
# HOME_RELATIVE_KEYS resolve against home_path; bare input table names resolve
# against input_dir at read time.
#
# Interactive:  source("create_input_files.R"); cfg <- load_config("config.yaml"); main(cfg)
# =============================================================================
if (sys.nframe() == 0) {
  suppressPackageStartupMessages(library(optparse))
  
  option_list <- list(
    make_option("--config",            type = "character", default = NULL,
                help = "YAML config file (or legacy .rds named list). Default: config.yaml next to this script"),
    make_option("--home-path",         type = "character", default = NULL,
                dest = "home_path",     help = "Run root directory"),
    make_option("--input-dir",         type = "character", default = NULL,
                dest = "input_dir",     help = "Directory bare input filenames resolve against"),
    make_option("--output-dir",        type = "character", default = NULL,
                dest = "output_dir",    help = "Where SCEPTRE input files are written"),
    make_option("--plot-dir",          type = "character", default = NULL,
                dest = "plot_dir",      help = "Where knee plots are written"),
    make_option("--design-file",       type = "character", default = NULL,
                dest = "design_file",   help = "Per-run barcode design CSV"),
    make_option("--all-guides-file",   type = "character", default = NULL,
                dest = "all_guides_file"),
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
                help = "Prebuilt gene->ensembl RDS; skips the biomaRt call"),
    make_option("--final-cell-thresh", type = "integer", default = NULL,
                dest = "final_cell_thresh",
                help = "Global cell RANK cutoff on the combined knee plot"),
    make_option("--bad-sls",           type = "character", default = NULL,
                dest = "bad_sls",
                help = "Comma-separated sublib labels to drop entirely (e.g. c9,d11)")
  )
  
  opt <- parse_args(OptionParser(option_list = option_list))
  
  # Start from defaults
  cfg <- get_config()
  
  # Layer 1: config file (explicit --config, else config.yaml beside the script)
  config_path <- opt$config
  if (is.null(config_path)) {
    script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
    if (length(script_arg)) {
      default_cfg <- file.path(dirname(sub("^--file=", "", script_arg[1])), "config.yaml")
      if (file.exists(default_cfg)) config_path <- default_cfg
    }
  }
  if (!is.null(config_path)) {
    cfg <- apply_overrides(cfg, read_config_file(config_path), config_path)
    message("Applied config from: ", config_path)
  }
  
  # Layer 2: individual CLI flags (highest precedence). Only non-NULL flags apply.
  opt$config <- NULL                      # not a cfg field
  opt$help   <- NULL
  if (!is.null(opt$bad_sls)) {            # split comma list into a character vector
    cfg$bad_sls <- trimws(strsplit(opt$bad_sls, ",")[[1]])
    opt$bad_sls <- NULL
  }
  for (k in names(opt)) {
    if (!is.null(opt[[k]])) cfg[[k]] <- opt[[k]]
  }
  
  main(finalize_config(cfg))
}
