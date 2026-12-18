library(tidyverse)
library(dplyr)
library(biomaRt)

# Usage:
#   Rscript power_simulations.R --gasp-dir /path/to/gasperini [--run-dir .] [--model-script int_term_LRT.R]
#     --run-dir     run root (default: cwd)
#     --out         output dir: dispersion table, power table, plots (default: <run-dir>/power_simulations)
#     --target-level  target-level int_term_LRT.R output dir, for single/dual cell numbers
#                   (default: <run-dir>/results/target_level, as in run_all.sh)
#     --gasp-dir    Gasperini et al. 2019 dir: covariates.tsv + matrix files;
#                   cached gasperini_gene_dispersion_offset.csv (read if present)
#     --model-script path to int_term_LRT.R (default: this script's dir, then its parent dir)
#     --cores       parallel workers (default: 1)
#     --dispersion-only  stop after building/reading both dispersion tables
#   Memory: refitting either dispersion table loads a full matrix (~60 GB peak).
#   Screen2 per-gene dispersion table:
#     --indir       pool dir (default: <run-dir>/matrix_files)
#     --gene-map    gene -> ENSG .RDS/.csv (default: <run-dir>/reference/gene_to_ensembl.RDS)
#     --refit-dispersion  recompute the table even if the cached CSV exists
.args <- commandArgs(trailingOnly = TRUE)
.getopt <- function(flag, default = NULL) {
  i <- match(flag, .args)
  if (is.na(i) || i == length(.args)) default else .args[i + 1]
}
.this_dir <- {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else getwd()
}

# Interaction LRT (lrt_interaction / fit_nb / nb_formula) from int_term_LRT.R, the
# script that produced the synergy results (its CLI block is skipped when sourced).
model_script <- .getopt("--model-script")
if (is.null(model_script)) {
  cand <- file.path(c(.this_dir, dirname(.this_dir)), "int_term_LRT.R")
  model_script <- cand[file.exists(cand)][1]
  if (is.na(model_script)) stop("could not find int_term_LRT.R; pass --model-script /path/to/it")
}
source(model_script)

home_path <- normalizePath(.getopt("--run-dir", getwd()))
out_dir   <- .getopt("--out", file.path(home_path, "power_simulations"))
target_level_dir <- .getopt("--target-level", file.path(home_path, "results/target_level"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
n_cores <- as.integer(.getopt("--cores", "1"))


# ---------------------------------------------------------------------------
# STEP 1: Screen2 per-gene NB dispersion + baseline expression table
# Dispersion is computed exactly as estimate_dispersion()
# ---------------------------------------------------------------------------

## one gene: dispersion (as estimate_dispersion) + expression summaries
gene_dispersion_row <- function(P, EP, cfg, G, resp_ensg) {
  ri <- match(resp_ensg, P$genes)
  anycis    <- cis_present(EP, P$gene2elems, G)
  has_guide <- P$npairs > 0
  noG <- control_cells(EP, has_guide, anycis)   # same control as int_term_LRT.R

  # same design/formula/fallback as estimate_dispersion()
  dd <- disp_design(P, ri, anycis)
  method <- "glm.nb"
  fit <- suppressWarnings(MASS::glm.nb(dd$formula, data = dd$d))
  if (!is.finite(fit$theta) || fit$theta <= 0) stop("glm.nb dispersion estimate failed")
  alpha <- 1 / fit$theta; theta_se <- fit$SE.theta

  # raw UMI/cell summaries on the same cells the models use (sf > 0)
  y  <- as.numeric(P$GE[ri, ]); sf <- P$tot - y
  infit <- sf > 0; ctrl <- noG & infit
  message(sprintf("  %s: alpha=%.4f (%s) | mean UMI/cell all=%.3f, ctrl=%.3f (n_ctrl=%d)",
                  G, alpha, method, mean(y[infit]), mean(y[ctrl]), sum(ctrl)))
  data.frame(pool = P$pool, gene = G, response = resp_ensg,
             alpha = alpha, theta = 1 / alpha, theta_se = theta_se, dispersion_method = method,
             n_cells_fit = sum(infit), mean_umi_all = mean(y[infit]), var_umi_all = var(y[infit]),
             n_ctrl = sum(ctrl), mean_umi_ctrl = mean(y[ctrl]), var_umi_ctrl = var(y[ctrl]),
             mean_libsize_ctrl = mean(sf[ctrl]), median_libsize_ctrl = median(sf[ctrl]),
             stringsAsFactors = FALSE)
}

## all candidate genes of one pool (pool object is local, freed on return)
gene_dispersion_table <- function(indir, gene_map_path = NULL, skip_genes = character(0)) {
  gene_map <- list()
  if (!is.null(gene_map_path) && file.exists(gene_map_path)) {
    if (grepl("\\.rds$", gene_map_path, ignore.case = TRUE)) {
      obj <- readRDS(gene_map_path)
      gene_map <- if (is.data.frame(obj)) setNames(as.list(obj[[3]]), obj[[2]]) else as.list(obj)
    } else {
      gm <- read.csv(gene_map_path, stringsAsFactors = FALSE); gene_map <- setNames(as.list(gm[[3]]), gm[[2]])
    }
  }
  sym2ensg <- function(s) { e <- gene_map[[s]]; if (is.null(e)) { v <- BUILTIN_GENE_MAP[s]; e <- if (is.na(v)) NULL else unname(v) }; e }

  # guide assignment happens inside load_pool_dual() & matches synergy pipeline
  cfg <- DEFAULTS
  P  <- load_pool_dual(indir, cfg)
  EP <- build_presence(P, cfg$threshold)
  has_pairable <- function(elems) { enh <- sum(grepl(ENH_MARKER, elems, ignore.case = TRUE)); enh >= 2 || (enh >= 1 && (length(elems) - enh) >= 1) }
  skip_genes   <- unique(trimws(skip_genes))
  target_genes <- setdiff(names(P$gene2elems)[vapply(P$gene2elems, has_pairable, logical(1))], skip_genes)
  message("Pool: ", P$pool, " | per-gene dispersion | ", length(target_genes), " candidate genes | threshold: ", cfg$threshold)

  acc <- list()
  for (G in target_genes) {
    ensg <- sym2ensg(G)
    if (is.null(ensg) || !(ensg %in% P$genes)) { message("  [skip] ", G, ": no ENSG in panel"); next }
    acc[[G]] <- tryCatch(gene_dispersion_row(P, EP, cfg, G, ensg),
                         error = function(e) { message("  [error] ", G, ": ", conditionMessage(e)); NULL })
  }
  acc <- acc[!vapply(acc, is.null, logical(1))]
  if (!length(acc)) stop("No genes produced dispersion estimates for ", P$pool)
  df <- do.call(rbind, acc); rownames(df) <- NULL
  df
}

disp_indir <- .getopt("--indir", file.path(home_path, "matrix_files"))
disp_out   <- file.path(out_dir,
                        paste0(basename(normalizePath(disp_indir, mustWork = FALSE)), "_gene_dispersion.csv"))
if (!file.exists(disp_out) || "--refit-dispersion" %in% .args) {
  skip <- .getopt("--skip-genes", "")
  skip <- trimws(strsplit(skip, ",", fixed = TRUE)[[1]]); skip <- skip[nzchar(skip)]
  gene_params <- gene_dispersion_table(disp_indir,
                                       gene_map_path = .getopt("--gene-map", file.path(home_path, "reference/gene_to_ensembl.RDS")),
                                       skip_genes = skip)
  write.csv(gene_params, disp_out, row.names = FALSE)
  message("Wrote ", disp_out, " (", nrow(gene_params), " genes)")
  invisible(gc())   # free the pool before forking simulation workers
}
gene_params <- read.csv(disp_out)


# ---------------------------------------------------------------------------
# STEP 2: power simulations
# ---------------------------------------------------------------------------
# Simulated cells have no batch covariates and no library-size variation: drop the
# covariates, and simulate_cells() sets lsf = log(2) so the offset log(expm1(lsf)) = 0.
NB_COVARS <- character(0)

## Read in Gasperini data
gasp_dir <- .getopt("--gasp-dir")
if (is.null(gasp_dir)) stop("--gasp-dir is required (dir with gasperini_gene_dispersion_offset.csv, or covariates + matrix files to refit)")
gasp_path <- file.path(gasp_dir)

## Fit Gasperini per-gene NB dispersion with the same mean-model structure as Screen 2's
## estimate_dispersion(): glm.nb, library-size offset excluding the gene, batch + guide load
## (log grna_n_nonzero stands in for Screen 2's ngp; no cis term), all QC'd cells with sf > 0
## Only genes from Screen 2's table are fitted. Errors if glm.nb fails, as Screen 2 does.
## mean_umi_all (all cells) is used as the Gasperini baseline: with thousands of targets, nearly
## all cells are unperturbed for any one gene.
### First run streams the full matrix once (keeping only these genes' rows), then caches to
### gasp_out to be read back on later runs
gasp_out <- file.path(gasp_dir, "gasperini_gene_dispersion_offset.csv")

gasp_dispersion <- function(gasp_path, genes) {
  suppressPackageStartupMessages({ library(data.table); library(Matrix) })

  feats <- read.table(file.path(gasp_path, "features.tsv.gz"), sep = "\t",
                      col.names = c("id", "name", "type"), stringsAsFactors = FALSE)
  bcs   <- readLines(file.path(gasp_path, "barcodes.txt.gz"))
  cov   <- read.table(file.path(dirname(gasp_path), "covariates.tsv"), header = TRUE, stringsAsFactors = FALSE)
  col_i <- match(rownames(cov), bcs)
  if (anyNA(col_i)) stop(sum(is.na(col_i)), " covariate barcodes not found in barcodes.txt.gz")

  row_i <- match(genes, feats$id[feats$type == "Gene Expression"])
  row_i <- which(feats$type == "Gene Expression")[row_i]
  if (anyNA(row_i)) message("  [skip] not in Gasperini panel: ", paste(genes[is.na(row_i)], collapse = ", "))
  genes <- genes[!is.na(row_i)]; row_i <- row_i[!is.na(row_i)]
  keep_f <- tempfile(fileext = ".txt"); writeLines(as.character(row_i), keep_f)

  mtx_f <- file.path(gasp_path, "matrix.mtx.gz")
  is_gz <- identical(readBin(mtx_f, "raw", 2), as.raw(c(0x1f, 0x8b)))
  hdr   <- readLines(mtx_f, n = 50)
  n_hdr <- sum(startsWith(hdr, "%")) + 1                      # comment lines + dims line
  message("Streaming ", mtx_f, " for ", length(genes), " genes x ", nrow(cov), " cells ...")
  t0 <- Sys.time()
  trip  <- fread(cmd = sprintf("%s %s | tail -n +%d | awk 'NR==FNR {k[$1]; next} ($1 in k)' %s -",
                               if (is_gz) "zcat" else "cat", shQuote(mtx_f), n_hdr + 1, shQuote(keep_f)),
                 col.names = c("gene", "cell", "x"), colClasses = "integer")
  unlink(keep_f)
  ci   <- match(trip$cell, col_i); ok <- !is.na(ci)           # QC'd (covariate) cells only
  X <- sparseMatrix(i = ci[ok], j = match(trip$gene[ok], row_i), x = trip$x[ok],
                    dims = c(nrow(cov), length(genes)), dimnames = list(rownames(cov), genes))
  rm(trip); invisible(gc())

  covs <- data.frame(lgnz = log(cov$grna_n_nonzero), batch = factor(cov$batch))
  # include each covariate only if it varies (as in disp_design for Screen 2)
  terms <- c(if (sd(covs$lgnz) > 0) "lgnz", if (nlevels(droplevels(covs$batch)) > 1) "batch")
  form  <- as.formula(paste("y ~", paste(c(terms, "offset(log(sf))"), collapse = " + ")))
  message("Model: ", deparse(form), "  (lgnz = log grna_n_nonzero; sf = response_n_umis - y)")

  fit_one <- function(g) {
    d <- covs; d$y <- as.numeric(X[, g]); d$sf <- cov$response_n_umis - d$y
    d <- d[d$sf > 0, , drop = FALSE]
    fit <- suppressWarnings(MASS::glm.nb(form, data = d))
    if (!is.finite(fit$theta) || fit$theta <= 0) stop("glm.nb dispersion estimate failed")
    alpha <- 1 / fit$theta
    message(sprintf("  %s: alpha=%.4f | mean UMI/cell=%.3f", g, alpha, mean(d$y)))
    data.frame(pool = "gasperini", response = g,
               alpha = alpha, theta = fit$theta, theta_se = fit$SE.theta, dispersion_method = "glm.nb",
               n_cells_fit = nrow(d), mean_umi_all = mean(d$y), var_umi_all = var(d$y),
               mean_libsize = mean(d$sf), median_libsize = median(d$sf),
               stringsAsFactors = FALSE)
  }
  res <- lapply(genes, function(g) tryCatch(fit_one(g), error = function(e) {
    message("  [error] ", g, ": ", conditionMessage(e)); NULL }))
  do.call(rbind, res[!vapply(res, is.null, logical(1))])
}

if (file.exists(gasp_out)) {
  gasp_params <- read.csv(gasp_out)
} else {
  gasp_params <- gasp_dispersion(gasp_path, genes = unique(gene_params$response))
  write.csv(gasp_params, gasp_out, row.names = FALSE)
  message("Wrote ", gasp_out, " (", nrow(gasp_params), " genes)")
}
if ("--dispersion-only" %in% .args) { message("--dispersion-only: stopping after the dispersion tables"); quit(save = "no") }

## Add gene symbols to gasp table
gasp_params$gene <- unname(AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, keys = gasp_params$response,
                                                 keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first"))
gasp_params <- relocate(gasp_params, gene, .after = pool)


# Define genes & enhancer effect ranges
effSize_range <- c(0.1, 0.3, 0.5)
genes <- setdiff(gene_params$gene, "BEX2") # BEX2 dropped out of JB02
int_betas <- c(-0.05, -0.1, -0.15, -0.2, -0.3, -0.5, -0.75, -1, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 0.75, 1)


# Get control, single enhancer pert & dual pert cell number averages
### Control cell # is huge in both datasets, so set to arbitrary large-ish # for both
n_ctrl_sim <- 10000

## Get avg cell numbers for single & dual enhancer perts in screen2
jb02_single <- read.csv(file.path(target_level_dir, "all_genes_enhancer_target_effects.csv")) %>%
  dplyr::select(element, n_trt)
jb02_counts <- read.csv(file.path(target_level_dir, "all_genes_dual_vs_single.csv")) %>%
  filter(kind == "enh_x_enh") %>%
  left_join(jb02_single %>% dplyr::rename(enhA = element, nA = n_trt), by = "enhA") %>%
  left_join(jb02_single %>% dplyr::rename(enhB = element, nB = n_trt), by = "enhB") %>%
  mutate(n_single = (nA + nB) / 2, n_dual = n_trt_dual)

cell_counts <- tibble(
  dataset  = c("JB_ST_002", "Gasperini"),
  n_ctrl   = n_ctrl_sim,
  n_single = c(round(mean(jb02_counts$n_single)), 915), #pulled from Gasperini paper
  n_dual   = c(round(mean(jb02_counts$n_dual)), 20)) #pulled from Zhou et al, Cell Genomics 2024
print(cell_counts)


# SIMULATE
## Per-gene NB parameters for each dataset, same genes in both
sim_genes <- bind_rows(
  gene_params %>% filter(gene %in% genes) %>%
    transmute(dataset = "JB_ST_002", gene, response, mu_ctrl = mean_umi_ctrl, theta),
  gasp_params %>% dplyr::select(-gene) %>%
    inner_join(gene_params %>% filter(gene %in% genes) %>% dplyr::select(gene, response), by = "response") %>%
    transmute(dataset = "Gasperini", gene, response, mu_ctrl = mean_umi_all, theta)) %>%
  filter(is.finite(theta), mu_ctrl > 0)

### Which (expression, cell numbers) combinations to simulate: the two real
### datasets, plus swaps to separate the effect of cell numbers from other factors
sim_combos <- tribble(
  ~expr,       ~cells,
  "JB_ST_002", "JB_ST_002",
  "Gasperini", "Gasperini",
  "Gasperini", "JB_ST_002",    # Gasperini expression, Screen2 cell numbers
  "JB_ST_002", "Gasperini") %>% # Screen 2 expression, Gasperini cell numbers
  mutate(dataset = ifelse(expr == cells, expr, sprintf("%s expr, %s cells", expr, cells)))

### Scenario grid: gene x combo x (effA, effB) x interaction beta
sim_betas <- c(0, int_betas)
sim_grid <- sim_genes %>%
  rename(expr = dataset) %>%
  inner_join(sim_combos, by = "expr", relationship = "many-to-many") %>%
  inner_join(cell_counts %>% rename(cells = dataset), by = "cells") %>%
  cross_join(expand_grid(effA = effSize_range, effB = effSize_range) %>% filter(effA <= effB)) %>%
  cross_join(tibble(beta_int = sim_betas)) %>%
  mutate(mu_A    = mu_ctrl * (1 - effA),
         mu_B    = mu_ctrl * (1 - effB),
         mu_dual = mu_ctrl * (1 - effA) * (1 - effB) * exp(beta_int),
         scenario = row_number())

### Draw one simulated screen for one scenario (a row of sim_grid):
simulate_cells <- function(s) {
  n  <- c(s$n_ctrl, s$n_single, s$n_single, s$n_dual)
  mu <- rep(c(s$mu_ctrl, s$mu_A, s$mu_B, s$mu_dual), n)
  data.frame(y    = rnbinom(length(mu), size = s$theta, mu = mu), #draw counts from defined NB
             enhA = rep(c(0L, 1L, 0L, 1L), n),
             enhB = rep(c(0L, 0L, 1L, 1L), n),
             lsf  = log(2))   # offset log(expm1(lsf)) = 0
}

# POWER ANALYSIS: Run interaction LRT test from shared synergy functions
## Each replicate = one cell-level simulated screen (simulate_cells) run through
## lrt_interaction() as used for synergy results

n_sim_reps <- 500     # simulated screens per scenario
sig_level  <- 0.1     # LRT p-val cutoff for "detected"
power_out  <- file.path(out_dir, "power_by_scenario.csv")

## All replicates for one scenario (a row of sim_grid)
run_scenario <- function(s, n_reps) {
  res <- replicate(n_reps, {
    r <- lrt_interaction(simulate_cells(s), alpha = 1 / s$theta)
    if (is.null(r)) c(p_lrt = NA_real_, interaction = NA_real_, se = NA_real_)   # fit failed
    else c(p_lrt = r$p_lrt, interaction = r$interaction, se = r$se)
  })
  tibble(scenario = s$scenario,
         power            = mean(!is.na(res["p_lrt", ]) & res["p_lrt", ] < sig_level),  # failed fits = not detected
         mean_interaction = mean(res["interaction", ], na.rm = TRUE),
         sd_interaction   = sd(res["interaction", ], na.rm = TRUE),
         mean_se          = mean(res["se", ], na.rm = TRUE),
         frac_failed      = mean(is.na(res["p_lrt", ])))
}

## Run every scenario, parallel over cores; L'Ecuyer streams -> reproducible for a given core count
RNGkind("L'Ecuyer-CMRG"); set.seed(42)
message(sprintf("Power simulations: %d scenarios x %d reps ...", nrow(sim_grid), n_sim_reps))
t0 <- Sys.time()
sim_power <- bind_rows(parallel::mclapply(seq_len(nrow(sim_grid)),
                                          function(i) run_scenario(sim_grid[i, ], n_sim_reps),
                                          mc.cores = n_cores)) %>%
  left_join(sim_grid, ., by = "scenario")
dir.create(dirname(power_out), showWarnings = FALSE, recursive = TRUE)
write.csv(sim_power, power_out, row.names = FALSE)

## Power per dataset x effect sizes x beta, averaged over genes
## (beta_int = 0 row = false-positive rate, should be ~sig_level)
sim_power_summary <- sim_power %>%
  group_by(dataset, effA, effB, beta_int) %>%
  summarise(mean_power = mean(power), min_power = min(power), max_power = max(power), .groups = "drop")
print(sim_power_summary %>% filter(effA == effB), n = Inf)



# PLOTS: power v interaction beta
## Mean power over genes (and, in plot 1, over all effA/effB pairs). Dashed line at 80% power
## To replot w/out rerunning simulations:
sim_power <- read.csv(power_out) %>%   # display name for this screen in all plots
  mutate(across(c(dataset, expr, cells), ~ gsub("JB_ST_002", "Screen 2", .x, fixed = TRUE)))
plot_dir <- dirname(power_out)

### colors
dataset_cols <- c("Screen 2" = "#eb6834", Gasperini = "#898781")
ink_2 <- "#52514e"; ink_muted <- "#898781"; grid_col <- "#e1e0d9"

theme_power <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = grid_col, linewidth = 0.25),
        axis.text = element_text(color = ink_muted), axis.title = element_text(color = ink_2),
        strip.text = element_text(color = ink_2, face = "bold", hjust = 0),
        legend.title = element_text(color = ink_2), legend.text = element_text(color = ink_2),
        legend.position = "bottom", plot.title = element_text(color = "#0b0b0b"))
ref_lines <- list(
  geom_hline(yintercept = 0.8, linetype = "dashed", color = ink_muted, linewidth = 0.3),
  #geom_hline(yintercept = sig_level, linetype = "dotted", color = ink_muted, linewidth = 0.3),
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2), labels = scales::percent),
  labs(x = expression("Interaction term " * beta * "  (log scale; 0 = multiplicative)"), y = "Power"))

## beta < 0 and beta > 0 as two side-by-side panels (beta = 0 dropped)
side_levels <- c("beta[AB] < 0", "beta[AB] > 0")
add_side <- function(d) d %>% filter(beta_int != 0) %>%
  mutate(side = factor(ifelse(beta_int < 0, side_levels[1], side_levels[2]), levels = side_levels))
theme_split <- theme(strip.background = element_rect(fill = "#f0efec", color = NA),
                     strip.text = element_text(color = ink_2, face = "bold", hjust = 0.5),
                     panel.spacing.x = unit(1.2, "lines"))
real_datasets <- names(dataset_cols)

## 1) One line per dataset (mean over genes and all effect-size pairs), split by sign of beta
power_by_dataset <- sim_power %>%
  filter(dataset %in% real_datasets) %>%
  group_by(dataset, beta_int) %>%
  summarise(mean_power = mean(power), .groups = "drop") %>%
  add_side() %>%
  mutate(dataset = factor(dataset, levels = real_datasets))
lab1 <- power_by_dataset %>% filter(beta_int == 0.5) %>%               # direct labels: just below-right of each
  mutate(beta_int = beta_int + 0.05, mean_power = mean_power - 0.07)  # line's beta = 0.5 point (open space)

p_power_dataset <- ggplot(power_by_dataset, aes(beta_int, mean_power, color = dataset)) +
  ref_lines +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2) +
  #geom_text(data = lab1, aes(label = dataset), hjust = 0, size = 3.5, show.legend = FALSE) +
  facet_wrap(~ side, scales = "free_x", labeller = label_parsed) +
  scale_x_continuous(breaks = c(-1, -0.75, -0.5, -0.25, -0.05, 0.05, 0.25, 0.5, 0.75, 1)) +
  scale_color_manual(values = dataset_cols, name = NULL) +
  labs(title = "Power to detect an enhancer-enhancer interaction",
       subtitle = sprintf("Mean over %d genes and all single-enhancer effect sizes; LRT p < %s",
                          n_distinct(sim_power$gene), sig_level)) +
  theme_power + theme_split
ggsave(file.path(plot_dir, "power_vs_beta_by_dataset.pdf"), p_power_dataset, width = 8, height = 4.5)

## 2) Cell numbers vs expression: all 4 combos (mean over genes and effect-size pairs).
##    Color = whose expression (UMI/cell, dispersion); line type = whose cell numbers.
power_by_combo <- sim_power %>%
  group_by(expr, cells, beta_int) %>%
  summarise(mean_power = mean(power), .groups = "drop") %>%
  add_side() %>%
  mutate(expr = factor(expr, levels = real_datasets), cells = factor(cells, levels = real_datasets))

p_power_combo <- ggplot(power_by_combo, aes(beta_int, mean_power, color = expr, linetype = cells,
                                            group = interaction(expr, cells))) +
  ref_lines +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.8) +
  facet_wrap(~ side, scales = "free_x", labeller = label_parsed) +
  scale_x_continuous(breaks = c(-1, -0.75, -0.5, -0.25, 0.25, 0.5, 0.75, 1)) +
  scale_color_manual(values = dataset_cols, name = "Expression (UMI/cell, dispersion):") +
  scale_linetype_manual(values = c("Screen 2" = "solid", Gasperini = "22"), name = "Cell numbers:") +
  guides(color = guide_legend(order = 1), linetype = guide_legend(order = 2, override.aes = list(color = ink_2))) +
  labs(title = "Cell numbers vs expression level",
       subtitle = sprintf("Mean over %d genes and all single-enhancer effect sizes; LRT p < %s",
                          n_distinct(sim_power$gene), sig_level)) +
  theme_power + theme_split + theme(legend.box = "vertical")
ggsave(file.path(plot_dir, "power_vs_beta_cells_vs_expr.pdf"), p_power_combo, width = 8, height = 5)
