#!/usr/bin/env Rscript
# ============================================================================
#
# Per-enhancer pair observed expression vs the add. & mult. expectations
#
# For each enhancer x enhancer pair, fits the same joint model as the LRT and
# derives everything from that fit and its vcov:
#
#   f_A    = exp(bA)                 fold change, A alone vs control
#   f_B    = exp(bB)                 fold change, B alone vs control
#   f_obs  = exp(bA + bB + bI)       fold change, both perturbed (observed)
#   f_mult = exp(bA + bB)            multiplicative expectation
#   f_add  = exp(bA) + exp(bB) - 1   additive expectation (expression scale)
#
# Departure from each model (delta-method SE, Wald p):
#   log(f_obs / f_mult) = bI         (= the LRT interaction term)
#   log(f_obs / f_add)  = bA + bB + bI - log(exp(bA) + exp(bB) - 1)
# f_add is undefined when exp(bA) + exp(bB) <= 1; those rows get
# add_exp_valid = FALSE and NA additive columns.
#
# Sources int_term_LRT to match methods for data loading, cell-set assembly, gating,
# dispersion and pair selection
#
# Usage:
#   Rscript obs_vs_expected.R --indir /path/to/pool [--gene-map gm.RDS] [--out dir]
#                             [--skip-genes a,b] [--match-level element|guide]
#                             [--model-script int_term_LRT.R]
# ============================================================================

library(Matrix)
library(MASS)

## ---- locate the LRT model script to source functions
find_model_script <- function(explicit = NULL) {
  if (!is.null(explicit) && is.character(explicit) && file.exists(explicit)) return(normalizePath(explicit))
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  cand <- character(0)
  if (length(f)) cand <- c(cand, file.path(dirname(normalizePath(f)), "int_term_LRT.R"))
  cand <- c(cand, "int_term_LRT.R")
  hit <- cand[file.exists(cand)]
  if (!length(hit)) stop("could not find int_term_LRT.R; pass --model-script /path/to/it")
  normalizePath(hit[1])
}

## ---- observed vs expected from one joint interaction fit -------------------
obs_vs_expected_fit <- function(d, alpha) {
  fit <- tryCatch(fit_nb(d, "enhA*enhB", 1 / alpha), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  cs <- coef(summary(fit))
  trm <- c("enhA", "enhB", "enhA:enhB")
  if (!all(trm %in% rownames(cs))) return(NULL)
  V <- tryCatch(vcov(fit)[trm, trm, drop = FALSE], error = function(e) NULL)
  if (is.null(V) || !all(is.finite(V))) return(NULL)

  bA <- cs["enhA", "Estimate"]; bB <- cs["enhB", "Estimate"]; bI <- cs["enhA:enhB", "Estimate"]
  dm <- function(g) sqrt(max(drop(t(g) %*% V %*% g), 0))   # delta-method SE over (bA, bB, bI)

  fA    <- exp(bA);           fB     <- exp(bB)
  f_obs <- exp(bA + bB + bI); f_mult <- exp(bA + bB)
  f_add <- fA + fB - 1
  add_ok <- is.finite(f_add) && f_add > 0

  se_bI  <- cs["enhA:enhB", "Std. Error"]
  r_add  <- if (add_ok) (bA + bB + bI) - log(f_add) else NA_real_
  se_r_add <- if (add_ok) dm(c(1 - fA / f_add, 1 - fB / f_add, 1)) else NA_real_

  list(beta_A = bA, se_A = cs["enhA", "Std. Error"],
       beta_B = bB, se_B = cs["enhB", "Std. Error"],
       beta_int = bI, se_int = se_bI,
       fc_A = fA, fc_A_se = fA * dm(c(1, 0, 0)), fc_B = fB, fc_B_se = fB * dm(c(0, 1, 0)),
       fc_obs = f_obs, fc_obs_se = f_obs * dm(c(1, 1, 1)),
       fc_exp_mult = f_mult, fc_exp_mult_se = f_mult * dm(c(1, 1, 0)),
       fc_exp_add = if (add_ok) f_add else NA_real_, fc_exp_add_se = if (add_ok) dm(c(fA, fB, 0)) else NA_real_,
       log_ratio_mult = bI, log_ratio_mult_se = se_bI, p_mult = 2 * pnorm(-abs(bI / se_bI)),
       log_ratio_add = r_add, log_ratio_add_se = se_r_add,
       p_add = if (add_ok && is.finite(se_r_add) && se_r_add > 0) 2 * pnorm(-abs(r_add / se_r_add)) else NA_real_,
       add_exp_valid = add_ok)
}

## ---- per-gene pair table ---------------------------------------------------
gene_pair_obsexp <- function(P, EP, cfg, G, resp_ensg) {
  thr <- cfg$threshold
  ri  <- match(resp_ensg, P$genes)
  all_cis <- sort(P$gene2elems[[G]])
  anycis  <- cis_present(EP, P$gene2elems, G)
  noG     <- control_cells(EP, P$npairs > 0, anycis)
  alpha   <- estimate_dispersion(P, ri, anycis, cfg)
  by_guide <- identical(cfg$match_level, "guide")
  elem_single_present  <- function(E) rows_present(P, P$elem_single_rows[[E]], thr)
  guide_single_present <- function(g) rows_present(P, P$guide_single_rows[[g]], thr)

  # cis dual constructs: two enhancer halves, both cis, distinct (is_enh excludes DMC sites)
  dual_rows <- list()
  for (i in which(P$ok)) {
    pc <- P$parsed[[i]]; if (pc$n_targeting != 2L) next
    p1 <- pc$pos_guides[[1]]; p2 <- pc$pos_guides[[2]]
    if (is.na(p1$gene) || is.na(p2$gene)) next
    if (!(G %in% c(p1$gene, p2$gene))) next
    if (!(p1$elem %in% all_cis && p2$elem %in% all_cis)) next
    if (p1$elem == p2$elem) next
    if (!(is_enh(p1$elem) && is_enh(p2$elem))) next
    dual_rows[[length(dual_rows) + 1]] <- list(row = i, elemA = p1$elem, guideA = p1$guide,
                                               elemB = p2$elem, guideB = p2$guide)
  }
  if (length(dual_rows) == 0) return(NULL)

  keys <- vapply(dual_rows, function(dr)
    paste(sort(if (by_guide) c(dr$guideA, dr$guideB) else c(dr$elemA, dr$elemB)), collapse = "||"), "")
  rows_out <- list()
  for (pkey in names(groups <- split(dual_rows, keys))) {
    grp <- groups[[pkey]]
    if (by_guide) {
      gmap <- c(); for (dr in grp) { gmap[dr$guideA] <- dr$elemA; gmap[dr$guideB] <- dr$elemB }
      gs <- sort(unique(c(grp[[1]]$guideA, grp[[1]]$guideB))); gA <- gs[1]; gB <- gs[2]
      A <- unname(gmap[gA]); B <- unname(gmap[gB]); if (A == B) next
      cA <- guide_single_present(gA); cB <- guide_single_present(gB)
    } else {
      es <- sort(c(grp[[1]]$elemA, grp[[1]]$elemB)); A <- es[1]; B <- es[2]
      cA <- elem_single_present(A); cB <- elem_single_present(B)
    }
    cD <- rows_present(P, unique(vapply(grp, function(x) x$row, 0)), thr)
    cs <- interaction_cell_sets(P, cfg, ri, cD, cA, cB, noG, other_cis(EP, P$gene2elems, G, c(A, B)))
    if (!passes_gates(cs, cfg)) next
    a <- obs_vs_expected_fit(cs$d, alpha)
    if (is.null(a)) next
    closer <- if (isTRUE(a$add_exp_valid) && is.finite(a$log_ratio_add))
                ifelse(abs(a$log_ratio_add) < abs(a$log_ratio_mult), "additive", "multiplicative") else NA_character_
    row <- data.frame(
      pool = P$pool, gene = G, response = resp_ensg, kind = "enh_x_enh", enhA = A, enhB = B,
      match_level = cfg$match_level,
      n_ctrl = cs$n_ctrl, n_only_A = cs$n_only_A, n_only_B = cs$n_only_B, n_dual = cs$n_dual,
      n_ambig_dropped = cs$n_ambig_dropped, alpha = round(alpha, 4),
      beta_A = round(a$beta_A, 5), se_A = round(a$se_A, 5),
      beta_B = round(a$beta_B, 5), se_B = round(a$se_B, 5),
      beta_int = round(a$beta_int, 5), se_int = round(a$se_int, 5),
      fc_A = round(a$fc_A, 5), fc_A_se = round(a$fc_A_se, 5),
      fc_B = round(a$fc_B, 5), fc_B_se = round(a$fc_B_se, 5),
      fc_obs = round(a$fc_obs, 5), fc_obs_se = round(a$fc_obs_se, 5),
      fc_exp_mult = round(a$fc_exp_mult, 5), fc_exp_mult_se = round(a$fc_exp_mult_se, 5),
      fc_exp_add = round(a$fc_exp_add, 5), fc_exp_add_se = round(a$fc_exp_add_se, 5),
      pct_A = round(100 * (a$fc_A - 1), 3), pct_B = round(100 * (a$fc_B - 1), 3),
      pct_obs = round(100 * (a$fc_obs - 1), 3), pct_obs_se = round(100 * a$fc_obs_se, 3),
      pct_exp_mult = round(100 * (a$fc_exp_mult - 1), 3), pct_exp_mult_se = round(100 * a$fc_exp_mult_se, 3),
      pct_exp_add = round(100 * (a$fc_exp_add - 1), 3), pct_exp_add_se = round(100 * a$fc_exp_add_se, 3),
      log_ratio_mult = round(a$log_ratio_mult, 5), log_ratio_mult_se = round(a$log_ratio_mult_se, 5),
      p_mult = a$p_mult,
      log_ratio_add = round(a$log_ratio_add, 5), log_ratio_add_se = round(a$log_ratio_add_se, 5),
      p_add = a$p_add,
      add_exp_valid = a$add_exp_valid, model_closer = closer,
      stringsAsFactors = FALSE)
    if (by_guide) row <- cbind(row[, 1:6], guideA = gA, guideB = gB, row[, 7:ncol(row)], stringsAsFactors = FALSE)
    rows_out[[pkey]] <- row
    message(sprintf("  %s x %s%s: obs=%+.1f%%  mult=%+.1f%%  add=%s", A, B,
                    if (by_guide) sprintf(" (%s x %s)", gA, gB) else "",
                    100 * (a$fc_obs - 1), 100 * (a$fc_exp_mult - 1),
                    if (isTRUE(a$add_exp_valid)) sprintf("%+.1f%%", 100 * (a$fc_exp_add - 1)) else "undefined"))
  }
  if (length(rows_out)) { df <- do.call(rbind, rows_out); rownames(df) <- NULL; df } else NULL
}

## ---- roll guide-pair departures up to element pairs (IVW, as in the LRT) ---
rollup_guidepair_obsexp <- function(df) {
  key <- paste(df$pool, df$gene, df$response, df$enhA, df$enhB, sep = "\r")
  out <- lapply(split(seq_len(nrow(df)), key), function(ix) {
    g <- df[ix, ]
    mm <- ivw_meta(g$log_ratio_mult, g$log_ratio_mult_se)
    ma <- ivw_meta(g$log_ratio_add,  g$log_ratio_add_se)
    wmean <- function(v, se) { ok <- is.finite(v) & is.finite(se) & se > 0
                               if (!any(ok)) NA_real_ else sum(v[ok] / se[ok]^2) / sum(1 / se[ok]^2) }
    data.frame(pool = g$pool[1], gene = g$gene[1], response = g$response[1], kind = g$kind[1],
               enhA = g$enhA[1], enhB = g$enhB[1], n_guidepairs = nrow(g),
               fc_obs = round(wmean(g$fc_obs, g$fc_obs_se), 5),
               fc_exp_mult = round(wmean(g$fc_exp_mult, g$fc_exp_mult_se), 5),
               fc_exp_add = round(wmean(g$fc_exp_add, g$fc_exp_add_se), 5),
               log_ratio_mult = round(mm$est, 5), log_ratio_mult_se = round(mm$se, 5), p_mult = mm$p,
               log_ratio_add = round(ma$est, 5), log_ratio_add_se = round(ma$se, 5), p_add = ma$p,
               n_add_valid = sum(g$add_exp_valid, na.rm = TRUE), stringsAsFactors = FALSE)
  })
  res <- do.call(rbind, out); rownames(res) <- NULL
  res[order(res$pool, res$gene, res$enhA, res$enhB), ]
}

## ---- driver for one pool ---------------------------------------------------
run_obs_vs_expected <- function(indir, gene_map_path = NULL, out = NULL,
                                skip_genes = character(0), match_level = NULL) {
  base_out <- if (is.null(out)) indir else out
  dir.create(base_out, showWarnings = FALSE, recursive = TRUE)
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

  cfg <- DEFAULTS
  if (!is.null(match_level)) cfg$match_level <- match_level
  if (!cfg$match_level %in% c("element", "guide")) stop("match_level must be 'element' or 'guide'")
  by_guide <- identical(cfg$match_level, "guide")

  P  <- load_pool_dual(indir, cfg)
  EP <- build_presence(P, cfg$threshold)
  has_pairable <- function(elems) sum(is_enh(elems)) >= 2
  target_genes <- setdiff(names(P$gene2elems)[vapply(P$gene2elems, has_pairable, logical(1))],
                          unique(trimws(skip_genes)))
  message("Pool: ", P$pool, " | ", cfg$match_level, "-level observed vs expected | ",
          length(target_genes), " candidate genes")

  acc <- list()
  for (G in target_genes) {
    ensg <- sym2ensg(G)
    if (is.null(ensg) || !(ensg %in% P$genes)) { message("  [skip] ", G, ": no ENSG in panel"); next }
    message("=== Gene: ", G, " (", ensg, ")")
    acc[[G]] <- tryCatch(gene_pair_obsexp(P, EP, cfg, G, ensg),
                         error = function(e) { message("  [error] ", G, ": ", conditionMessage(e)); NULL })
  }
  acc <- acc[!vapply(acc, is.null, logical(1))]
  if (!length(acc)) { message("No pairs produced results for ", P$pool); return(invisible(NULL)) }
  df <- do.call(rbind, acc); rownames(df) <- NULL
  df$p_mult_adj_BH <- p.adjust(df$p_mult, method = "BH")
  df$p_add_adj_BH  <- p.adjust(df$p_add,  method = "BH")
  fn <- file.path(base_out, paste0(P$pool, if (by_guide) "_guidepair_obs_vs_expected.csv" else "_element_obs_vs_expected.csv"))
  write.csv(df, fn, row.names = FALSE)
  message("Wrote ", fn, " (", nrow(df), " rows)")
  if (by_guide) {
    rfn <- file.path(base_out, paste0(P$pool, "_element_obs_vs_expected_from_guidepairs.csv"))
    write.csv(rollup_guidepair_obsexp(df), rfn, row.names = FALSE)
    message("Wrote ", rfn)
  }
  invisible(df)
}

## ---- CLI -------------------------------------------------------------------
if (sys.nframe() == 0L && !interactive()) {
  args <- commandArgs(trailingOnly = TRUE)
  getopt <- function(flag) { i <- match(flag, args); if (is.na(i)) return(NULL)
    if (i == length(args) || startsWith(args[i + 1], "--")) TRUE else args[i + 1] }

  model_script <- find_model_script(if (is.character(getopt("--model-script"))) getopt("--model-script") else NULL)
  message("Sourcing model script: ", model_script)
  source(model_script, local = FALSE)

  skip_arg <- getopt("--skip-genes")
  skip <- if (is.null(skip_arg) || isTRUE(skip_arg)) character(0)
          else if (file.exists(skip_arg)) trimws(readLines(skip_arg)) else trimws(strsplit(skip_arg, ",", fixed = TRUE)[[1]])
  ml <- getopt("--match-level"); if (isTRUE(ml)) ml <- NULL
  indir <- getopt("--indir"); if (is.null(indir)) stop("Provide --indir /path/to/pool")
  run_obs_vs_expected(indir,
                      gene_map_path = if (is.character(getopt("--gene-map"))) getopt("--gene-map") else NULL,
                      out = if (is.character(getopt("--out"))) getopt("--out") else NULL,
                      skip_genes = skip[nzchar(skip)], match_level = ml)
}
