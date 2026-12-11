library(Matrix)
library(MASS)

# =========================== CONFIG ========================================
DEFAULTS <- list(
  match_level      = "element",     # "element" (all guides for same enhancer aggregated) or "guide"
  threshold        = 3L,
  umi_qc_range     = NULL,
  # min cells #s to analyze per group
  min_dual         = 25L,
  min_single       = 50L,
  n_calib_partners = 60L,
  nt_group_size    = 5L, #like sceptre does for nt-nt comparisons
  n_ntvnt_reps     = 100L,
  calib_min        = 30L
)
TRNA_TAGS <- c("Ala","Gln","Pro")
BUILTIN_GENE_MAP <- NULL
CTRL_RE <- "^safeTarg"
BATCH_COVARS <- c("sublib", "bio_rep")
ENH_MARKER <- "_enh"

# ---- Observed-vs-expected output (ON by default; --no-obs-vs-expected turns it off)
# Writes the observed-vs-expected tables to --ove-out DIR (default <out>/obs_vs_expected):
#   fold changes for A, B and the dual, the multiplicative / additive expectations and
#   log(obs/expected) with delta-method SEs. Computed from the same joint enhA*enhB fit
#   the LRT uses (guide mode), or the identical joint fit on the element-pair cells
#   (element mode). Replaces the former obs_vs_expected.R (same output, byte-identical).
OBS_VS_EXPECTED <- TRUE
OVE_OUT <- NULL

# Distance-matched control (DMC) sites are named <gene>_enhN_L / _R: a site at
# roughly the same distance from enhancer N as its pair partner, targeted only to
# check for CRISPRi spreading
DMC_RE <- "_enh[0-9]+_[LR]$"
# PRKCB_enh3_R is NOT a valid DMC: it lies BETWEEN PRKCB enh3 and enh4 (~5 kb
# apart), ~1 kb from enh3, so it is expected to affect enh3/PRKCB directly.
# Reported as type "invalid_dmc" and should be left out of DMC/spreading analyses.
INVALID_DMC <- c("PRKCB_enh3_R")

is_dmc    <- function(E) grepl(DMC_RE, E)
is_enh    <- function(E) grepl(ENH_MARKER, E, ignore.case = TRUE) & !is_dmc(E)
elem_type <- function(E) {
  if (E %in% INVALID_DMC) "invalid_dmc" else if (is_dmc(E)) "dmc"
  else if (is_enh(E)) "enhancer" else "tss/promoter"
}


# =========================== parse construct names ==============================

gene_of_target <- function(t) sub("_TSS.*$", "", sub("_enh.*$", "", t))

classify_half <- function(half) {
  if (grepl(CTRL_RE, half)) return(list(type = "CTRL", elem = NA_character_, gene = NA_character_, guide = half))
  elem <- half
  repeat {
    last <- sub("^.*_", "", elem)
    if (grepl("_", elem) && (grepl("^[0-9]+$", last) || tolower(last) %in% c("fwd", "rev")))
      elem <- sub("_[^_]+$", "", elem) else break
  }
  list(type = "ENH", elem = elem, gene = gene_of_target(elem), guide = half)
}

split_trna_tag <- function(name) {
  parts <- strsplit(name, "_", fixed = TRUE)[[1]]
  if (length(parts) > 1 && parts[length(parts)] %in% TRNA_TAGS)
    list(core = paste(parts[-length(parts)], collapse = "_"), tag = parts[length(parts)])
  else list(core = name, tag = NA_character_)
}

parse_construct <- function(name) {
  st <- split_trna_tag(name); core <- st$core
  halves <- strsplit(core, "-", fixed = TRUE)[[1]]
  if (length(halves) != 2L) return(NULL)
  cl <- lapply(halves, classify_half)
  elems <- unique(stats::na.omit(vapply(cl, function(x) x$elem, character(1))))
  genes <- unique(stats::na.omit(vapply(cl, function(x) x$gene, character(1))))
  pos_guides <- lapply(seq_along(cl), function(p)
    list(pos = p, type = cl[[p]]$type, elem = cl[[p]]$elem, gene = cl[[p]]$gene, guide = cl[[p]]$guide))
  nt_halves <- Filter(function(x) x$type == "CTRL", pos_guides)
  list(elems = elems, genes = genes, tag = st$tag, halves = cl, pos_guides = pos_guides,
       n_targeting = sum(vapply(cl, function(x) x$type == "ENH", logical(1))),
       nt_guides = unique(vapply(nt_halves, function(x) x$guide, character(1))))
}

load_pool_dual <- function(indir, cfg = DEFAULTS) {
  pool <- basename(normalizePath(indir, mustWork = FALSE))
  feat <- read.table(file.path(indir, "features.tsv"), sep = "\t", quote = "",
                     col.names = c("id","name","type"), stringsAsFactors = FALSE)
  cov  <- read.table(file.path(indir, "covariates.tsv"), sep = "", header = TRUE, stringsAsFactors = FALSE)
  if (!("bio_rep" %in% names(cov))) { message("[note] no 'bio_rep' in covariates."); cov$bio_rep <- "all" }
  if (!("sublib"  %in% names(cov))) { message("[note] no 'sublib' in covariates."); cov$sublib  <- "all" }
  M  <- as(Matrix::readMM(file.path(indir, "matrix.mtx")), "CsparseMatrix")
  isg <- feat$type == "CRISPR Guide Capture"; ise <- feat$type == "Gene Expression"
  G  <- M[isg, , drop = FALSE]; GE <- M[ise, , drop = FALSE]
  feats <- feat$name[isg]; genes <- feat$name[ise]
  rownames(G) <- feats; rownames(GE) <- genes
  parsed <- lapply(feats, parse_construct)
  ok <- !vapply(parsed, is.null, logical(1))
  
  elem2rows <- list(); elem2gene <- c()
  elem_single_rows <- list()   # element -> single (E + safe) construct rows, ANY guide/pos/tag
  guide_single_rows <- list()  # guide   -> single (g + safe) construct rows, ANY pos/tag
  guide2elem <- c()
  nt2rows <- list()
  for (i in which(ok)) {
    pc <- parsed[[i]]
    for (E in pc$elems) { elem2rows[[E]] <- c(elem2rows[[E]], i); elem2gene[E] <- gene_of_target(E) }
    p1 <- pc$pos_guides[[1]]; p2 <- pc$pos_guides[[2]]
    if (p1$type == "ENH" && p2$type == "CTRL") {
      elem_single_rows[[p1$elem]]   <- c(elem_single_rows[[p1$elem]], i)
      guide_single_rows[[p1$guide]] <- c(guide_single_rows[[p1$guide]], i)
      guide2elem[p1$guide] <- p1$elem
    }
    if (p2$type == "ENH" && p1$type == "CTRL") {
      elem_single_rows[[p2$elem]]   <- c(elem_single_rows[[p2$elem]], i)
      guide_single_rows[[p2$guide]] <- c(guide_single_rows[[p2$guide]], i)
      guide2elem[p2$guide] <- p2$elem
    }
    # safe/safe constructs only
    if (pc$n_targeting == 0L) for (nt in pc$nt_guides) nt2rows[[nt]] <- c(nt2rows[[nt]], i)
  }
  all_elems <- names(elem2rows); all_nt_guides <- names(nt2rows)
  gene2elems <- split(all_elems, unname(elem2gene[all_elems]))
  npairs <- as.numeric(colSums(G[which(ok), , drop = FALSE] >= cfg$threshold)) # n guide pairs assigned
  message("[note] ", sum(ok), "/", length(feats), " constructs parsed; ",
          length(all_nt_guides), " safe-targ guides; ", length(elem_single_rows), " elements w/ singles; ",
          length(guide_single_rows), " guides w/ singles.")
  list(pool = pool, G = G, GE = GE, feats = feats, genes = genes, cov = cov, parsed = parsed, ok = ok,
       elem2rows = elem2rows, elem2gene = elem2gene, all_elems = all_elems, gene2elems = gene2elems,
       elem_single_rows = elem_single_rows, guide_single_rows = guide_single_rows, guide2elem = guide2elem,
       nt2rows = nt2rows, all_nt_guides = all_nt_guides,
       tot = as.numeric(colSums(GE)), npairs = npairs)
}

build_presence <- function(P, thr) {
  EP <- matrix(FALSE, nrow = length(P$all_elems), ncol = ncol(P$G), dimnames = list(P$all_elems, NULL))
  for (E in P$all_elems) EP[E, ] <- rows_present(P, P$elem2rows[[E]], thr)
  EP
}

# Presence of ANY of the given construct rows in each cell using UMI threshold
rows_present <- function(P, rows, thr) {
  rows <- rows[!is.na(rows)]
  if (length(rows) == 0) return(rep(FALSE, ncol(P$G)))
  colSums(P$G[rows, , drop = FALSE] >= thr) > 0}

nt_group_presence <- function(P, nt_set, thr) rows_present(P, unique(unlist(P$nt2rows[nt_set])), thr)


# ========================= model-fitting helpers ============================
pct   <- function(b)      100 * (exp(b) - 1)        # log fold-change -> % change
pctse <- function(b, se)  100 * exp(b) * se         # delta-method SE in % space

NB_COVARS <- c("sublib", "bio_rep", "ngp") #ngp=n guide pairs
# Library size enters as an offset (coefficient fixed at 1): log(sf), where sf =
# the cell's UMIs excluding the response gene. Data frames carry lsf = log(sf + 1)
# and rows with sf == 0 are dropped, so log(expm1(lsf)) = log(sf).
LSF_OFFSET_TERM <- "offset(log(expm1(lsf)))"

# Model formula: fixed core term (e.g. "trt", "enhA*enhB", "enhA + enhB") + covars + offset
nb_formula <- function(d, core) {
  as.formula(paste("y ~", paste(c(core, NB_COVARS, LSF_OFFSET_TERM), collapse = " + ")))
}

# NB GLM def
fit_nb <- function(d, core, theta, link = "log") {
  glm(nb_formula(d, core), family = MASS::negative.binomial(theta = theta, link = link), data = d)
}

# ---- inverse-variance meta-analysis
# Inverse-variance-weighted pooling of effect estimates
ivw_meta <- function(est, se) {
  ok <- is.finite(est) & is.finite(se) & se > 0
  if (!any(ok)) return(list(est = NA, se = NA, z = NA, p = NA, k = 0L))
  est <- est[ok]; se <- se[ok]; w <- 1 / se^2
  mu <- sum(w * est) / sum(w); muse <- sqrt(1 / sum(w))
  z <- mu / muse; p <- 2 * pnorm(-abs(z)); k <- length(est)
  list(est = mu, se = muse, z = z, p = p, k = k)
}

# ---- interaction LRT
# Likelihood-ratio test of the enhA:enhB interaction in a multiplicative NB GLM
# `d` must contain: y, enhA (0/1), enhB (0/1), and the NB_COVARS covariates.
# Returns the single and interaction estimates, interaction SE/CI, the LRT
# statistic and p-value, and the Wald p-value.
# Returns NULL if either fit fails or the interaction term is inestimable.
lrt_interaction <- function(d, alpha) {
  # Fit with interaction term
  fit_full <- tryCatch(fit_nb(d, "enhA*enhB", 1 / alpha), error = function(e) NULL)
  if (is.null(fit_full)) return(NULL)
  cs <- coef(summary(fit_full))
  if (!("enhA:enhB" %in% rownames(cs))) return(NULL)
  pc <- grep("Pr", colnames(cs))
  b1 <- cs["enhA", "Estimate"]; b2 <- cs["enhB", "Estimate"]
  bi <- cs["enhA:enhB", "Estimate"]; se_i <- cs["enhA:enhB", "Std. Error"]
  ci <- confint.default(fit_full)["enhA:enhB", ]

  # Fit w/out interaction term
  fit_red <- tryCatch(fit_nb(d, "enhA + enhB", 1 / alpha), error = function(e) NULL)
  if (is.null(fit_red)) return(NULL)

  # LRT comparison of fit w vs w/out interaction term
  ll_full <- tryCatch(as.numeric(logLik(fit_full)), error = function(e) NA_real_)
  ll_red  <- tryCatch(as.numeric(logLik(fit_red)),  error = function(e) NA_real_)
  lrt_stat <- 2 * (ll_full - ll_red)
  p_lrt <- if (is.finite(lrt_stat)) pchisq(max(lrt_stat, 0), df = 1, lower.tail = FALSE) else NA_real_

  list(beta_A = b1, beta_B = b2, interaction = bi, se = se_i,
       p_lrt = p_lrt, lrt_stat = lrt_stat, p_wald = cs["enhA:enhB", pc],
       ci_lo = ci[1], ci_hi = ci[2],
       fit_full = fit_full)
}

# ---- observed vs expected for add & mult
obs_vs_expected_from_fit <- function(fit) {
  if (is.null(fit)) return(NULL)
  cs <- coef(summary(fit))
  trm <- c("enhA", "enhB", "enhA:enhB")
  if (!all(trm %in% rownames(cs))) return(NULL)
  V <- tryCatch(vcov(fit)[trm, trm, drop = FALSE], error = function(e) NULL)
  if (is.null(V) || !all(is.finite(V))) return(NULL)

  bA <- cs["enhA", "Estimate"]; bB <- cs["enhB", "Estimate"]; bI <- cs["enhA:enhB", "Estimate"]
  dm <- function(g) sqrt(max(drop(t(g) %*% V %*% g), 0))   # delta-method SE over (bA, bB, bI)

  fA    <- exp(bA)           
  fB    <- exp(bB)
  f_obs <- exp(bA + bB + bI)
  f_mult <- exp(bA + bB)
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

# One observed-vs-expected output row (same columns, order and rounding as the former obs_vs_expected.R)
obs_vs_expected_row <- function(P, G, resp_ensg, cfg, A, B, cs, alpha, a, gA = NULL, gB = NULL) {
  by_guide <- identical(cfg$match_level, "guide")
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
  row
}

# gRNA pair departures combined into element pairs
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

make_df <- function(P, ri, cols, keep) {
  sf <- P$tot - P$GE[ri, ]
  d <- data.frame(y = as.integer(P$GE[ri, ]), lsf = log(sf + 1), ngp = P$npairs)
  for (bc in BATCH_COVARS) if (!is.null(P$cov[[bc]])) d[[bc]] <- factor(P$cov[[bc]])
  for (nm in names(cols)) d[[nm]] <- cols[[nm]]
  k <- keep & (sf > 0)
  list(d = d[k, , drop = FALSE], keep = k)
}

# Estimate dispersion helpers
disp_design <- function(P, ri, anycis) {
  sf <- P$tot - P$GE[ri, ]
  d <- data.frame(y = as.integer(P$GE[ri, ]), cis = as.integer(anycis), lsf = log(sf + 1), ngp = P$npairs)
  for (bc in BATCH_COVARS) if (!is.null(P$cov[[bc]])) d[[bc]] <- factor(P$cov[[bc]])
  keep <- c("cis", BATCH_COVARS, "ngp", LSF_OFFSET_TERM)
  list(d = d[sf > 0, , drop = FALSE], formula = as.formula(paste("y ~", paste(keep, collapse = " + "))))
}

# Per-gene NB dispersion: MLE via glm.nb (returns alpha = 1/theta)
estimate_dispersion <- function(P, ri, anycis, cfg) {
  dd <- disp_design(P, ri, anycis)
  th <- suppressWarnings(MASS::glm.nb(dd$formula, data = dd$d)$theta)
  if (!is.finite(th) || th <= 0) stop("glm.nb dispersion estimate failed")
  1 / th
}

# binary contrast targeting vs control, both as presence vectors
nb_single_sets <- function(P, cfg, ri, cT, c0, excl, alpha) {
  member <- cT | c0; ambig <- cT & c0
  keep <- member & !excl & !ambig
  tot <- P$tot
  if (!is.null(cfg$umi_qc_range)) { q <- quantile(tot, cfg$umi_qc_range); keep <- keep & tot >= q[1] & tot <= q[2] }
  o <- make_df(P, ri, list(trt = as.integer(cT)), keep); d <- o$d
  n_trt <- sum(d$trt == 1); n_ctrl <- sum(d$trt == 0)
  if (n_trt < 1 || n_ctrl < 1 || sd(d$trt) == 0) return(list(b = NA, se = NA, p = NA, n_trt = n_trt, n_ctrl = n_ctrl))
  fit <- tryCatch(fit_nb(d, "trt", 1 / alpha), error = function(e) NULL)
  if (is.null(fit)) return(list(b = NA, se = NA, p = NA, n_trt = n_trt, n_ctrl = n_ctrl))
  cs <- coef(summary(fit)); pc <- grep("Pr", colnames(cs))
  list(b = cs["trt","Estimate"], se = cs["trt","Std. Error"], p = cs["trt", pc], n_trt = n_trt, n_ctrl = n_ctrl)
}

# Cell sets for one pair from mutually-exclusive presence vectors cD/cA/cB/c0
# (dual / A-only / B-only / control). Returns the model frame and group counts.
interaction_cell_sets <- function(P, cfg, ri, cD, cA, cB, c0, excl) {
  inA <- cA | cD; inB <- cB | cD
  member <- cD | cA | cB | c0
  ambig <- (as.integer(cD) + as.integer(cA) + as.integer(cB) + as.integer(c0)) > 1
  keep <- member & !excl & !ambig
  tot <- P$tot
  if (!is.null(cfg$umi_qc_range)) { q <- quantile(tot, cfg$umi_qc_range); keep <- keep & tot >= q[1] & tot <= q[2] }
  d <- make_df(P, ri, list(enhA = as.integer(inA), enhB = as.integer(inB)), keep)$d
  list(d = d, n_ctrl = sum(d$enhA == 0 & d$enhB == 0), n_only_A = sum(d$enhA == 1 & d$enhB == 0),
       n_only_B = sum(d$enhA == 0 & d$enhB == 1), n_dual = sum(d$enhA == 1 & d$enhB == 1),
       n_ambig_dropped = sum(ambig & member))
}

# Pair passes the minimum cell-count thresholds (min_dual / min_single)
passes_gates <- function(cs, cfg) {
  cs$n_dual >= 1 && cs$n_only_A >= 1 && cs$n_only_B >= 1 && cs$n_ctrl >= 1 &&
    cs$n_dual >= cfg$min_dual && cs$n_only_A >= cfg$min_single && cs$n_only_B >= cfg$min_single
}

# Interaction LRT for one pair (cell sets as above)
nb_interaction_sets <- function(P, cfg, ri, cD, cA, cB, c0, excl, alpha) {
  cs <- interaction_cell_sets(P, cfg, ri, cD, cA, cB, c0, excl)
  if (cs$n_dual < 1 || cs$n_only_A < 1 || cs$n_only_B < 1 || cs$n_ctrl < 1) return(NULL)
  # LRT of the enhA:enhB interaction: NB GLM (log link) with vs. without the interaction term
  rg <- lrt_interaction(cs$d, alpha)
  if (is.null(rg)) return(NULL)
  c(rg[c("beta_A", "beta_B", "interaction", "se", "lrt_stat", "p_wald", "ci_lo", "ci_hi",
         "fit_full")],
    list(p = rg$p_lrt), cs[c("n_ctrl", "n_only_A", "n_only_B", "n_dual", "n_ambig_dropped")])
}

control_cells <- function(EP, has_guide, anycis) has_guide & !anycis
cis_present  <- function(EP, gene2elems, G) { e <- gene2elems[[G]]; if (length(e) == 0) rep(FALSE, ncol(EP)) else colSums(EP[e, , drop = FALSE]) > 0 }
other_cis    <- function(EP, gene2elems, G, keepers) { e <- setdiff(gene2elems[[G]], keepers); if (length(e) == 0) rep(FALSE, ncol(EP)) else colSums(EP[e, , drop = FALSE]) > 0 }
gene_present <- function(EP, gene2elems, Gx) { e <- gene2elems[[Gx]]; if (is.null(e) || length(e) == 0) rep(FALSE, ncol(EP)) else colSums(EP[e, , drop = FALSE]) > 0 }



# =========================== analyze one gene ==============================
analyze_gene <- function(P, EP, cfg, G, resp_ensg) {
  thr <- cfg$threshold
  ri <- match(resp_ensg, P$genes)
  all_cis <- sort(P$gene2elems[[G]])
  set.seed(0)
  anycis <- cis_present(EP, P$gene2elems, G)
  has_guide <- P$npairs > 0
  noG <- control_cells(EP, has_guide, anycis)
  alpha <- estimate_dispersion(P, ri, anycis, cfg)
  
  elem_single_present  <- function(E) rows_present(P, P$elem_single_rows[[E]], thr)
  guide_single_present <- function(g) rows_present(P, P$guide_single_rows[[g]], thr)
  
  # ---- enumerate cis dual constructs for G (two ENH halves, both cis, distinct elements)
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
  message("\n=== Gene: ", G, " (", resp_ensg, "); ", length(dual_rows), " cis dual constructs; mode=", cfg$match_level)
  
  by_guide <- identical(cfg$match_level, "guide")
  enh_targets <- list(); cal <- list(); ntcal <- list(); duals <- list()
  results <- list(); guidepairs <- list(); ove <- list()
  # obs-vs-expected row for one pair; never lets a failure here drop the LRT results
  add_ove <- function(key, fit, cs, A, B, alpha_used, gA = NULL, gB = NULL) {
    if (!OBS_VS_EXPECTED) return(invisible())
    r <- tryCatch({
      a <- obs_vs_expected_from_fit(fit)
      if (is.null(a)) NULL else obs_vs_expected_row(P, G, resp_ensg, cfg, A, B, cs, alpha_used, a, gA, gB)
    }, error = function(e) { message("  [ove-error] ", key, ": ", conditionMessage(e)); NULL })
    if (!is.null(r)) ove[[key]] <<- r
    invisible()
  }

  # ---- element-level single effects (E + safeTarg constructs vs controls).
  # Computed in both modes: guide mode needs them for the enhancer filter that
  # defines the synergy BH family (see run_synergy_collapsed()).
  elem_eff <- list()
  for (E in all_cis) {
    rows <- P$elem_single_rows[[E]]; if (is.null(rows) || length(rows) == 0) next
    cT <- rows_present(P, rows, thr); excl <- other_cis(EP, P$gene2elems, G, E)
    eff <- nb_single_sets(P, cfg, ri, cT, noG, excl, alpha); elem_eff[[E]] <- eff
    enh_targets[[E]] <- data.frame(pool = P$pool, gene = G, response = resp_ensg, element = E,
                                   type = elem_type(E), n_single_constructs = length(unique(rows)),
                                   n_trt = eff$n_trt, n_ctrl = eff$n_ctrl,
                                   log_fc = round(eff$b, 4), se_log = round(eff$se, 4),
                                   pct_change = round(pct(eff$b), 2), se_pct = round(pctse(eff$b, eff$se), 2),
                                   p_value = eff$p, stringsAsFactors = FALSE)
  }

  if (!by_guide) {
    # ---- calibration checks: trans perturbations (other genes' elements) vs controls
    trans_elems <- setdiff(P$all_elems, all_cis)
    if (length(trans_elems)) {
      for (C in sample(trans_elems, min(length(trans_elems), cfg$n_calib_partners))) {
        Gc <- unname(P$elem2gene[C])
        srows <- P$elem_single_rows[[C]]; if (is.null(srows) || length(srows) == 0) next
        trt <- rows_present(P, srows, thr)
        pert_Gc <- gene_present(EP, P$gene2elems, Gc)
        ctrl_ok <- !pert_Gc & !anycis & !trt & has_guide
        if (sum(ctrl_ok) < cfg$calib_min || sum(trt & !anycis) < cfg$calib_min) next
        e <- nb_single_sets(P, cfg, ri, trt, ctrl_ok, anycis, alpha)
        cal[[C]] <- data.frame(pool = P$pool, gene = G, response = resp_ensg, trans_pert = C, trans_gene = Gc,
                               n_trt = e$n_trt, n_ctrl = e$n_ctrl, log_fc = round(e$b, 4), se_log = round(e$se, 4),
                               pct_change = round(pct(e$b), 2), p_value = e$p, stringsAsFactors = FALSE)
      }
    }
    # NT vs NT: random splits of safe-targeting guides; cells carrying any targeting gRNA dropped
    nt_pool <- P$all_nt_guides
    if (length(nt_pool) >= 2L * cfg$nt_group_size) {
      any_targ <- colSums(EP) > 0
      for (rep_i in seq_len(cfg$n_ntvnt_reps)) {
        grp <- sample(nt_pool, 2L * cfg$nt_group_size)
        g1 <- grp[seq_len(cfg$nt_group_size)]; g2 <- grp[cfg$nt_group_size + seq_len(cfg$nt_group_size)]
        e <- nb_single_sets(P, cfg, ri, nt_group_presence(P, g1, thr), nt_group_presence(P, g2, thr), any_targ, alpha)
        if (!is.finite(e$b)) next
        ntcal[[length(ntcal) + 1]] <- data.frame(pool = P$pool, gene = G, response = resp_ensg, rep = rep_i,
                                                 nt_group_size = cfg$nt_group_size, n_trt = e$n_trt, n_ctrl = e$n_ctrl,
                                                 log_fc = round(e$b, 4), se_log = round(e$se, 4),
                                                 pct_change = round(pct(e$b), 2), p_value = e$p, stringsAsFactors = FALSE)
      }
    }

    # ---- dual vs single per element pair (all guides for each element pooled)
    # Dual effect = the same 1-predictor NB test as the single enhancers (dual construct
    # present vs controls), so singles, duals, trans and NT all share one test.
    keys <- vapply(dual_rows, function(dr) paste(sort(c(dr$elemA, dr$elemB)), collapse = "||"), "")
    groups <- split(dual_rows, keys)
    for (pkey in names(groups)) {
      grp <- groups[[pkey]]; es <- sort(c(grp[[1]]$elemA, grp[[1]]$elemB)); A <- es[1]; B <- es[2]
      cD <- rows_present(P, unique(vapply(grp, function(x) x$row, 0)), thr)
      cA <- elem_single_present(A); cB <- elem_single_present(B); c0 <- noG
      excl <- other_cis(EP, P$gene2elems, G, c(A, B))
      ics <- interaction_cell_sets(P, cfg, ri, cD, cA, cB, c0, excl)
      if (!passes_gates(ics, cfg)) next
      if (OBS_VS_EXPECTED) {
        jf <- tryCatch(fit_nb(ics$d, "enhA*enhB", 1 / alpha), error = function(e) NULL)
        add_ove(pkey, jf, ics, A, B, alpha)
      }
      sA <- if (!is.null(elem_eff[[A]])) elem_eff[[A]] else list(b = NA, se = NA)
      sB <- if (!is.null(elem_eff[[B]])) elem_eff[[B]] else list(b = NA, se = NA)
      dEff <- nb_single_sets(P, cfg, ri, cD, c0, excl, alpha)
      fin <- is.finite(sA$b) && is.finite(sB$b)
      duals[[pkey]] <- data.frame(pool = P$pool, gene = G, response = resp_ensg, kind = "enh_x_enh", enhA = A, enhB = B,
                                  A_pct = round(pct(sA$b), 2), B_pct = round(pct(sB$b), 2),
                                  mult_pred_pct = if (fin) round(pct(sA$b + sB$b), 2) else NA,
                                  add_pred_pct  = if (fin) round(pct(sA$b) + pct(sB$b), 2) else NA,
                                  dual_effect_log_fc = if (is.finite(dEff$b)) round(dEff$b, 4) else NA,
                                  dual_effect_se     = if (is.finite(dEff$se)) round(dEff$se, 4) else NA,
                                  dual_effect_pct    = if (is.finite(dEff$b)) round(pct(dEff$b), 2) else NA,
                                  dual_effect_se_pct = if (is.finite(dEff$b)) round(pctse(dEff$b, dEff$se), 2) else NA,
                                  dual_effect_p      = dEff$p,
                                  n_trt_dual = dEff$n_trt, n_ctrl_dual = dEff$n_ctrl,
                                  stringsAsFactors = FALSE)
      message(sprintf("  %s x %s: dual effect=%s%%", A, B,
                      ifelse(is.finite(dEff$b), sprintf("%+.1f", pct(dEff$b)), "NA")))
    }

  } else {
    # ---- guide mode: interaction LRT per unordered guide pair, IVW-pooled to the element pair
    keys <- vapply(dual_rows, function(dr) paste(sort(c(dr$guideA, dr$guideB)), collapse = "||"), "")
    groups <- split(dual_rows, keys); pair_acc <- list()
    for (gkey in names(groups)) {
      grp <- groups[[gkey]]
      gmap <- c(); for (dr in grp) { gmap[dr$guideA] <- dr$elemA; gmap[dr$guideB] <- dr$elemB }
      gs <- sort(unique(c(grp[[1]]$guideA, grp[[1]]$guideB))); gA <- gs[1]; gB <- gs[2]
      eA <- unname(gmap[gA]); eB <- unname(gmap[gB]); if (eA == eB) next
      cD <- rows_present(P, unique(vapply(grp, function(x) x$row, 0)), thr)
      cA <- guide_single_present(gA); cB <- guide_single_present(gB); c0 <- noG
      excl <- other_cis(EP, P$gene2elems, G, c(eA, eB))
      rg <- nb_interaction_sets(P, cfg, ri, cD, cA, cB, c0, excl, alpha)
      if (is.null(rg)) next
      if (rg$n_dual < cfg$min_dual || rg$n_only_A < cfg$min_single ||
          rg$n_only_B < cfg$min_single) next
      guidepairs[[gkey]] <- data.frame(pool = P$pool, gene = G, response = resp_ensg, kind = "enh_x_enh",
                                       enhA = eA, enhB = eB, guideA = gA, guideB = gB,
                                       n_ctrl = rg$n_ctrl, n_only_A = rg$n_only_A, n_only_B = rg$n_only_B, n_dual = rg$n_dual,
                                       n_ambig_dropped = rg$n_ambig_dropped, beta_A = round(rg$beta_A, 4), beta_B = round(rg$beta_B, 4),
                                       interaction = round(rg$interaction, 4), se = round(rg$se, 4),
                                       lrt_stat = round(rg$lrt_stat, 3), p_lrt = rg$p, p_wald = rg$p_wald,
                                       ci_lo = round(rg$ci_lo, 3), ci_hi = round(rg$ci_hi, 3),
                                       stringsAsFactors = FALSE)
      add_ove(gkey, rg$fit_full, rg, eA, eB, alpha, gA, gB)
      pkey <- paste(sort(c(eA, eB)), collapse = "||")
      pair_acc[[pkey]] <- c(pair_acc[[pkey]], list(list(est = rg$interaction, se = rg$se,
                                                        A = sort(c(eA, eB))[1], B = sort(c(eA, eB))[2])))
    }
    for (pkey in names(pair_acc)) {
      items <- pair_acc[[pkey]]; A <- items[[1]]$A; B <- items[[1]]$B
      meta <- ivw_meta(vapply(items, function(x) x$est, numeric(1)), vapply(items, function(x) x$se, numeric(1)))
      results[[pkey]] <- data.frame(pool = P$pool, gene = G, response = resp_ensg, kind = "enh_x_enh", enhA = A, enhB = B,
                                    n_guidepairs = meta$k, interaction = if (is.finite(meta$est)) round(meta$est, 4) else NA,
                                    se = if (is.finite(meta$se)) round(meta$se, 4) else NA, p_value = meta$p,
                                    alpha = round(alpha, 3), stringsAsFactors = FALSE)
      message(sprintf("  %s x %s: IVW interaction=%s over %d guide-pair(s) (p=%s)", A, B,
                      ifelse(is.finite(meta$est), sprintf("%+.3f", meta$est), "NA"), meta$k,
                      ifelse(is.finite(meta$p), sprintf("%.3f", meta$p), "NA")))
    }
  }

  bind <- function(x) if (length(x)) { df <- do.call(rbind, x); rownames(df) <- NULL; df } else NULL
  list(results = bind(results), guidepairs = bind(guidepairs), enh_targets = bind(enh_targets),
       duals = bind(duals), calib = bind(cal), ntcal = bind(ntcal), ove = bind(ove))
}


# =========================== driver ========================================
DEFAULT_OUT_SUBDIR <- "synergy_output_collapsed"
# Output tables. Element mode writes enh_targets/duals/calib/ntcal; guide mode writes results/guidepairs.
ACC_NAMES <- c("results","guidepairs","enh_targets","duals","calib","ntcal","ove")
ALL_FN    <- c(results="all_genes_synergy_results.csv", guidepairs="all_genes_guidepair_interactions.csv",
               enh_targets="all_genes_enhancer_target_effects.csv", duals="all_genes_dual_vs_single.csv",
               calib="all_genes_trans_calibration.csv", ntcal="all_genes_ntvnt_calibration.csv")
PADJ_COL  <- c(results="p_value", guidepairs="p_lrt", enh_targets="p_value")
# Enhancer filter defining the synergy BH family (same as plots.R sig_enhancers)
ENH_FILTER_FDR        <- 0.05
ENH_FILTER_MIN_KD_PCT <- 2

run_synergy_collapsed <- function(indir, gene_map_path = NULL, out = NULL, match_level = NULL,
                                  skip_genes = character(0)) {
  base_out <- if (is.null(out)) file.path(indir, DEFAULT_OUT_SUBDIR) else out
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
  
  # Resolve config before loading the pool (load_pool_dual() uses cfg$threshold).
  cfg <- DEFAULTS
  if (!is.null(match_level)) cfg$match_level <- match_level
  if (!cfg$match_level %in% c("element","guide")) stop("match_level must be 'element' or 'guide'")

  P <- load_pool_dual(indir, cfg)
  dir.create(base_out, showWarnings = FALSE, recursive = TRUE)
  if (!dir.exists(base_out)) stop("output dir could not be created: ", base_out)
  test_f <- file.path(base_out, ".write_test")
  if (!isTRUE(tryCatch({ cat("", file = test_f); unlink(test_f); TRUE }, error = function(e) FALSE)))
    stop("output dir is not writable: ", base_out)
  free_gb <- tryCatch({
    av <- system2("df", c("-Pk", shQuote(base_out)), stdout = TRUE)
    as.numeric(strsplit(trimws(av[length(av)]), "\\s+")[[1]][4]) / 1048576
  }, warning = function(e) NA_real_, error = function(e) NA_real_)
  
  message("Pool: ", P$pool, "  | output root: ", base_out, "  | match_level: ", cfg$match_level)
  skip_genes <- unique(trimws(skip_genes))
  if (length(skip_genes)) message("Skipping genes: ", paste(skip_genes, collapse = ", "))
  
  EP <- build_presence(P, cfg$threshold)
  
  has_pairable <- function(elems) sum(is_enh(elems)) >= 2   # must have at least 2 enhancers
  target_genes <- setdiff(names(P$gene2elems)[vapply(P$gene2elems, has_pairable, logical(1))], skip_genes)
  message("Target genes: ", paste(target_genes, collapse = ", "))
  
  safe_write <- function(df, path) tryCatch({ write.csv(df, path, row.names = FALSE); TRUE },
                                            error = function(e) { message("  [write-fail] ", path, ": ", conditionMessage(e)); FALSE })
  acc <- setNames(vector("list", length(ACC_NAMES)), ACC_NAMES)
  for (G in target_genes) {
    ensg <- sym2ensg(G)
    if (is.null(ensg) || !(ensg %in% P$genes)) { message("  [skip] ", G, ": no ENSG in panel"); next }
    res <- tryCatch(analyze_gene(P, EP, cfg, G, ensg),
                    error = function(e) { message("  [error] ", G, ": ", conditionMessage(e)); NULL })
    if (is.null(res)) next
    for (nm in ACC_NAMES) if (!is.null(res[[nm]])) acc[[nm]][[G]] <- res[[nm]]
  }
  dfs <- list()
  for (nm in ACC_NAMES) if (length(acc[[nm]])) {
    df <- tryCatch(do.call(rbind, acc[[nm]]), error = function(e) { message("  [combine-fail] ", nm, ": ", conditionMessage(e)); NULL })
    if (is.null(df)) next
    rownames(df) <- NULL
    if (nm %in% names(PADJ_COL)) df$p_adj_BH <- p.adjust(df[[PADJ_COL[nm]]], method = "BH")
    dfs[[nm]] <- df
  }

  # BH correction
  if (!is.null(dfs$results) && !is.null(dfs$enh_targets)) {
    et   <- dfs$enh_targets[dfs$enh_targets$type == "enhancer", , drop = FALSE]
    q    <- p.adjust(et$p_value, method = "BH")
    pass <- et$element[q < ENH_FILTER_FDR & et$pct_change < -ENH_FILTER_MIN_KD_PCT]
    r <- dfs$results
    r$passes_enh_filter <- r$enhA %in% pass & r$enhB %in% pass
    r$p_adj_BH_filtered <- NA_real_
    r$p_adj_BH_filtered[r$passes_enh_filter] <- p.adjust(r$p_value[r$passes_enh_filter], method = "BH")
    dfs$results <- r
  }

  # obs-vs-expected tables, same names / BH / roll-up as obs_vs_expected.R
  if (!is.null(dfs$ove)) {
    df <- dfs$ove; dfs$ove <- NULL
    ove_out <- if (is.null(OVE_OUT)) file.path(base_out, "obs_vs_expected") else OVE_OUT
    dir.create(ove_out, showWarnings = FALSE, recursive = TRUE)
    by_guide <- identical(cfg$match_level, "guide")
    df$p_mult_adj_BH <- p.adjust(df$p_mult, method = "BH")
    df$p_add_adj_BH  <- p.adjust(df$p_add,  method = "BH")
    fn <- file.path(ove_out, paste0(P$pool, if (by_guide) "_guidepair_obs_vs_expected.csv" else "_element_obs_vs_expected.csv"))
    if (safe_write(df, fn)) message("Wrote ", fn, " (", nrow(df), " rows)")
    if (by_guide) {
      rfn <- file.path(ove_out, paste0(P$pool, "_element_obs_vs_expected_from_guidepairs.csv"))
      if (safe_write(rollup_guidepair_obsexp(df), rfn)) message("Wrote ", rfn)
    }
  }

  for (nm in names(dfs)) {
    if (safe_write(dfs[[nm]], file.path(base_out, ALL_FN[nm]))) message("Wrote ", ALL_FN[nm], " (", nrow(dfs[[nm]]), " rows)")
    if (nm == "results") print(dfs[[nm]][, intersect(c("gene","enhA","enhB","n_guidepairs","interaction","se","p_value",
                                                       "p_adj_BH","p_adj_BH_filtered"), names(dfs[[nm]]))], row.names = FALSE)
  }
  invisible(acc)
}


# =========================== CLI ===========================================
if (sys.nframe() == 0L && !interactive()) {
  args <- commandArgs(trailingOnly = TRUE)
  getopt <- function(flag) { i <- match(flag, args); if (is.na(i)) return(NULL)
  if (i == length(args) || startsWith(args[i + 1], "--")) TRUE else args[i + 1] }
  skip_arg <- getopt("--skip-genes")
  skip <- if (is.null(skip_arg) || isTRUE(skip_arg)) character(0)
  else if (file.exists(skip_arg)) trimws(readLines(skip_arg)) else trimws(strsplit(skip_arg, ",", fixed = TRUE)[[1]])
  skip <- skip[nzchar(skip)]
  ml <- getopt("--match-level"); if (isTRUE(ml)) ml <- NULL
  indir <- getopt("--indir"); if (is.null(indir)) stop("Provide --indir /path/to/pool")
  OBS_VS_EXPECTED <- !isTRUE(getopt("--no-obs-vs-expected"))
  OVE_OUT <- if (is.character(getopt("--ove-out"))) getopt("--ove-out") else NULL
  message("Observed-vs-expected tables: ", if (OBS_VS_EXPECTED) "on" else "off (--no-obs-vs-expected)")
  run_synergy_collapsed(indir = indir, gene_map_path = getopt("--gene-map"), out = getopt("--out"),
                        match_level = ml, skip_genes = skip)
}
