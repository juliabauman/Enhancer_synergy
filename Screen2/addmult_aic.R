#!/usr/bin/env Rscript
# ============================================================================
#
# Additive vs multiplicative model comparison (GLiMMIRS-style)
#
# One fit per unordered GUIDE pair, enhancer x enhancer pairs only. Join back to
#   the LRT guidepair_interactions on (pool, gene, enhA, enhB, guideA, guideB).
#
# Sources the LRT model script to reuse all data-loading/parsing machinery 
# (load_pool_dual, build_presence, make_df, presence helpers, DEFAULTS, ...)
#
# Usage:
#   Rscript addmult_aic.R --indir /path/to/pool [--gene-map gm.csv]
#                         [--out dir] [--skip-genes a,b] [--maxit 20000]
#                         [--model-script int_term_LRT.R]
# ============================================================================

suppressPackageStartupMessages({ library(Matrix); library(MASS) })

`%||%` <- function(a, b) if (is.null(a)) b else a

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

## ---- GLiMMIRS-style additive-vs-multiplicative AIC ------
# d must carry: y, enhA, enhB, lsf, ngp, sublib, bio_rep
glimmirs_addmult_aic <- function(d, maxit = 20000L) {
  aic_formula <- as.formula(paste("y ~", paste(c("enhA + enhB", "sublib", "bio_rep", "ngp"), collapse = " + ")))
  s  <- exp(d$lsf) - 1
  X  <- model.matrix(aic_formula, d)
  y  <- d$y; k <- ncol(X)

  # multiplicative: log link NB GLM
  log_mod <- tryCatch(suppressWarnings(MASS::glm.nb(update(aic_formula, . ~ . + offset(log(s))), data = d)),
             error = function(e) NULL)

  # additive: identity link NB
  identity_nll <- function(par) {
    mu <- s * drop(X %*% par[seq_len(k)])
    mu[mu <= 0] <- 1e-6                              # ReLU floor so mu > 0 (GLiMMIRS)
    -sum(dnbinom(y, size = par[k + 1]^2, mu = mu, log = TRUE))
  }
  # warm start: betas from the glm.nb fitted means mapped to the identity scale,
  # Far fewer Nelder-Mead iterations than GLiMMIRS's rep(1, .) default while 
  # keeping the same optimizer/objective, should be faster/more reliable.
  init <- rep(1, k + 1)
  if (!is.null(log_mod)) {
    target <- pmax(fitted(log_mod) / s, 1e-6)
    b0 <- tryCatch(as.numeric(qr.solve(X, target)), error = function(e) NULL)
    if (!is.null(b0) && all(is.finite(b0))) init[seq_len(k)] <- b0 else init[1] <- exp(coef(log_mod)[1])
    if (is.finite(log_mod$theta) && log_mod$theta > 0) init[k + 1] <- sqrt(log_mod$theta)
  }
  id_mod <- tryCatch(optim(init, identity_nll, method = "Nelder-Mead",
                           control = list(maxit = maxit)), error = function(e) NULL)

  # require BOTH to converge, otherwise leave AIC NA
  ok <- !is.null(log_mod) && isTRUE(log_mod$converged) &&
        !is.null(id_mod)  && id_mod$convergence == 0
  aic_mult <- if (ok) log_mod$aic else NA_real_
  aic_add  <- if (ok) 2 * id_mod$value + 2 * length(id_mod$par) else NA_real_
  list(aic_mult = aic_mult, aic_add = aic_add, delta_aic = aic_add - aic_mult,
       model_preferred = if (ok) ifelse((aic_add - aic_mult) > 0, "multiplicative", "additive") else NA_character_,
       theta_mult = if (!is.null(log_mod)) log_mod$theta else NA_real_,
       disp_add   = if (ok) id_mod$par[k + 1]^2 else NA_real_,
       converged  = ok)
}

## ---- one pair: assemble cells, apply gates, fit both models -----------------
# cD/cA/cB/c0/excl are logical cell vectors built by the caller at the matching
# level. Cell-set assembly and gating are EXACTLY nb_interaction_sets'; returns
# NULL if pair fails the min cell # gates
fit_pair_aic <- function(P, cfg, ri, cD, cA, cB, c0, excl) {
  inA <- cA | cD; inB <- cB | cD
  member <- cD | cA | cB | c0
  ambig  <- (as.integer(cD) + as.integer(cA) + as.integer(cB) + as.integer(c0)) > 1
  keep <- member & !excl & !ambig
  if (!is.null(cfg$umi_qc_range)) { q <- quantile(P$tot, cfg$umi_qc_range); keep <- keep & P$tot >= q[1] & P$tot <= q[2] }
  d <- make_df(P, ri, list(enhA = as.integer(inA), enhB = as.integer(inB)), keep)$d
  n00 <- sum(d$enhA == 0 & d$enhB == 0); nA <- sum(d$enhA == 1 & d$enhB == 0)
  nB  <- sum(d$enhA == 0 & d$enhB == 1); nAB <- sum(d$enhA == 1 & d$enhB == 1)
  # same inclusion gates as the LRT script
  if (nAB < 1 || nA < 1 || nB < 1 || n00 < 1) return(NULL)
  if (nAB < cfg$min_dual || nA < cfg$min_single || nB < cfg$min_single) return(NULL)
  a <- glimmirs_addmult_aic(d, maxit = cfg$.maxit %||% 20000L)
  c(list(n_ctrl = n00, n_only_A = nA, n_only_B = nB, n_dual = nAB), a)
}

## ---- per-gene guide-pair AIC table (mirrors analyze_gene guide-mode)
gene_pair_aic <- function(P, EP, cfg, G, resp_ensg) {
  thr <- cfg$threshold
  ri  <- match(resp_ensg, P$genes)
  all_cis   <- sort(P$gene2elems[[G]])
  anycis    <- cis_present(EP, P$gene2elems, G)
  has_guide <- P$npairs > 0
  noG <- control_cells(EP, has_guide, anycis)
  guide_single_present <- function(g) rows_present(P, P$guide_single_rows[[g]], thr)

  # enumerate cis dual constructs (two ENH halves, both cis, distinct, both enhancers)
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

  keys <- vapply(dual_rows, function(dr) paste(sort(c(dr$guideA, dr$guideB)), collapse = "||"), "")
  groups <- split(dual_rows, keys)
  rows_out <- list()
  for (pkey in names(groups)) {
    grp <- groups[[pkey]]
    gmap <- c(); for (dr in grp) { gmap[dr$guideA] <- dr$elemA; gmap[dr$guideB] <- dr$elemB }
    gs <- sort(unique(c(grp[[1]]$guideA, grp[[1]]$guideB))); gA <- gs[1]; gB <- gs[2]
    A <- unname(gmap[gA]); B <- unname(gmap[gB]); if (A == B) next
    cA <- guide_single_present(gA); cB <- guide_single_present(gB)
    kind <- "enh_x_enh"
    cD <- rows_present(P, unique(vapply(grp, function(x) x$row, 0)), thr)
    c0 <- noG
    excl <- other_cis(EP, P$gene2elems, G, c(A, B))

    a <- fit_pair_aic(P, cfg, ri, cD, cA, cB, c0, excl)
    if (is.null(a)) next
    # guide identity next to the element pair so rows join to the LRT
    # guidepair_interactions table on (pool, gene, enhA, enhB, guideA, guideB)
    row <- data.frame(
      pool = P$pool, gene = G, response = resp_ensg, kind = kind, enhA = A, enhB = B,
      guideA = gA, guideB = gB, n_ctrl = a$n_ctrl, n_only_A = a$n_only_A, n_only_B = a$n_only_B, n_dual = a$n_dual,
      AIC_mult = a$aic_mult, AIC_add = a$aic_add, delta_aic = a$delta_aic,
      model_preferred = a$model_preferred, theta_mult = a$theta_mult, disp_add = a$disp_add,
      converged = a$converged, stringsAsFactors = FALSE)
    rows_out[[pkey]] <- row
    message(sprintf("  %s x %s [%s] (%s x %s): dAIC=%s -> %s", A, B, kind, gA, gB,
                    ifelse(is.finite(a$delta_aic), sprintf("%+.2f", a$delta_aic), "NA"),
                    ifelse(is.na(a$model_preferred), "NA", a$model_preferred)))
  }
  if (length(rows_out)) { df <- do.call(rbind, rows_out); rownames(df) <- NULL; df } else NULL
}

## ---- driver for one pool ---------------------------------------------------
run_addmult_aic <- function(indir, gene_map_path = NULL, out = NULL,
                            skip_genes = character(0), maxit = 20000L) {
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
  #Defaults from int_term_LRT
  cfg <- DEFAULTS; cfg$.maxit <- maxit
  P   <- load_pool_dual(indir, cfg)
  EP  <- build_presence(P, cfg$threshold)
  has_pairable <- function(elems) sum(is_enh(elems)) >= 2   # >= 2 enhancers
  skip_genes   <- unique(trimws(skip_genes))
  target_genes <- setdiff(names(P$gene2elems)[vapply(P$gene2elems, has_pairable, logical(1))], skip_genes)
  message("Pool: ", P$pool, " | guide-pair additive-vs-multiplicative AIC | ",
          length(target_genes), " candidate genes | maxit=", maxit)

  acc <- list()
  for (G in target_genes) {
    ensg <- sym2ensg(G)
    if (is.null(ensg) || !(ensg %in% P$genes)) { message("  [skip] ", G, ": no ENSG in panel"); next }
    if (ensg %in% BAD_GENES) { message("  [skip] ", G, ": bad gene"); next }
    message("=== Gene: ", G, " (", ensg, ")")
    acc[[G]] <- tryCatch(gene_pair_aic(P, EP, cfg, G, ensg),
                         error = function(e) { message("  [error] ", G, ": ", conditionMessage(e)); NULL })
  }
  acc <- acc[!vapply(acc, is.null, logical(1))]
  if (!length(acc)) { message("No guide pairs produced AIC results for ", P$pool); return(invisible(NULL)) }
  df <- do.call(rbind, acc); rownames(df) <- NULL
  fn <- file.path(base_out, paste0(P$pool, "_guidepair_addmult_aic.csv"))
  write.csv(df, fn, row.names = FALSE)
  message("Wrote ", fn, " (", nrow(df), " guide pairs; ",
          sum(df$converged), " converged)")
  invisible(df)
}

## ---- CLI -------------------------------------------------------------------
if (sys.nframe() == 0L && !interactive()) {
  args <- commandArgs(trailingOnly = TRUE)
  getopt <- function(flag) { i <- match(flag, args); if (is.na(i)) return(NULL)
    if (i == length(args) || startsWith(args[i + 1], "--")) TRUE else args[i + 1] }

  model_script <- find_model_script(if (is.character(getopt("--model-script"))) getopt("--model-script") else NULL)
  message("Sourcing model script: ", model_script)
  source(model_script, local = FALSE)   # CLI guard there is skipped when sourced

  gmap <- if (is.character(getopt("--gene-map"))) getopt("--gene-map") else NULL
  out  <- if (is.character(getopt("--out"))) getopt("--out") else NULL
  skip_arg <- getopt("--skip-genes")
  skip <- if (is.null(skip_arg) || isTRUE(skip_arg)) character(0)
          else if (file.exists(skip_arg)) trimws(readLines(skip_arg)) else trimws(strsplit(skip_arg, ",", fixed = TRUE)[[1]])
  skip <- skip[nzchar(skip)]
  maxit <- getopt("--maxit"); maxit <- if (is.null(maxit) || isTRUE(maxit)) 20000L else as.integer(maxit)
  all_fn <- "guidepair_addmult_aic.csv"

  multi <- getopt("--multi")
  if (!is.null(multi) && is.character(multi)) {
    indirs <- trimws(strsplit(multi, ",", fixed = TRUE)[[1]]); indirs <- indirs[nzchar(indirs)]
    if (is.null(out)) stop("Provide --out with --multi")
    combined <- list()
    for (indir in indirs) {
      d <- run_addmult_aic(indir, gene_map_path = gmap,
                           out = file.path(out, basename(normalizePath(indir, mustWork = FALSE))),
                           skip_genes = skip, maxit = maxit)
      if (!is.null(d)) combined[[length(combined) + 1]] <- d
    }
    if (length(combined)) {
      all_df <- do.call(rbind, combined); rownames(all_df) <- NULL
      write.csv(all_df, file.path(out, all_fn), row.names = FALSE)
      message("Wrote ", all_fn, " (", nrow(all_df), " rows)")
    }
  } else {
    indir <- getopt("--indir"); if (is.null(indir)) stop("Provide --indir /path/to/pool (or --multi p1,p2,...)")
    run_addmult_aic(indir, gene_map_path = gmap, out = out, skip_genes = skip, maxit = maxit)
  }
}
