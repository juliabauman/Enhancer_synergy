library(ggplot2)

# Paths, relative to the repository root.
# Usage: Rscript scripts/04_plots/MPRA_plots.R [expression_dir] [plot_dir]
args      <- commandArgs(trailingOnly = TRUE)
home_path <- if (length(args) >= 1) args[1] else "results/expression"
plot_dir  <- if (length(args) >= 2) args[2] else "results/plots"
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

# File input
enh_activity <- read.table(file.path(home_path,"enhancer_activity_pooled.tsv"), sep='\t', header=TRUE)
reps <- read.table(file.path(home_path,"enhancer_activity_by_replicate.tsv"), sep='\t', header=TRUE)


# ---------------------------------------------------------------------------
# QC 1: Replicate correlation of enhancer activity, per promoter pool
# ---------------------------------------------------------------------------
# Each promoter (ESM1, FTH1, GTSF, JUNB, minP, RPS9) was its own pool, so the
# replicates only mean anything within a promoter -- correlating activities
# pooled across all six mixes independent experiments. `reps` is long format
# (one row per replicate x promoter x enhancer); pivot to wide within promoter,
# then scatter every pair of reps, faceted by promoter.
wide <- reshape(
  reps[, c("replicate", "promoter", "enhancer", "enhancer_activity")],
  idvar     = c("promoter", "enhancer"),
  timevar   = "replicate",
  direction = "wide"
)
colnames(wide) <- sub("enhancer_activity\\.", "", colnames(wide))
rep_cols <- setdiff(colnames(wide), c("promoter", "enhancer"))

# Build a tidy table of all replicate pairs x promoters (works for 2+ reps).
pairs <- combn(rep_cols, 2, simplify = FALSE)
scatter_df <- do.call(rbind, lapply(pairs, function(p) {
  d <- wide[stats::complete.cases(wide[, p]), ]
  data.frame(
    pair     = paste(p[1], "vs", p[2]),
    promoter = d$promoter,
    x        = d[[p[1]]],
    y        = d[[p[2]]]
  )
}))

# Correlation label (Pearson r and Spearman rho) per panel, top-left. Panels
# use free scales -- the pools differ ~10x in dynamic range and a shared axis
# squashes the weak ones -- so anchor each label to its own panel's corner.
cor_labels <- do.call(rbind, lapply(
  split(scatter_df, list(scatter_df$pair, scatter_df$promoter), drop = TRUE),
  function(d) {
    rng <- range(c(d$x, d$y))
    data.frame(
      pair     = d$pair[1],
      promoter = d$promoter[1],
      label    = sprintf("r = %.3f\nrho = %.3f\nn = %d",
                         cor(d$x, d$y, method = "pearson"),
                         cor(d$x, d$y, method = "spearman"),
                         nrow(d)),
      x = rng[1], y = rng[2]
    )
  }))

p_rep <- ggplot(scatter_df, aes(x, y)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey60") +
  geom_point(alpha = 0.5, size = 1.2) +
  geom_text(data = cor_labels, aes(x, y, label = label),
            hjust = 0, vjust = 1, size = 3) +
  # One panel per promoter; add the rep pair as a second dimension only when
  # there are more than two replicates.
  (if (length(pairs) == 1) facet_wrap(~ promoter, nrow = 2)#, scales = "free")
   else facet_grid(pair ~ promoter, scales = "free")) +
  labs(title = "Replicate correlation: enhancer activity, per promoter pool",
       subtitle = paste0("each promoter is an independent pool; ",
                         ">=5 barcodes, negative controls excluded; ",
                         "note per-panel axes"),
       x = "enhancer activity (rep A)",
       y = "enhancer activity (rep B)") +
  coord_equal() +
  theme_bw()

ggsave(file.path(plot_dir, "replicate_correlation_enhancer_activity.pdf"),
       p_rep, width = 9, height = 7, dpi = 300)


# ---------------------------------------------------------------------------
# QC 2: Barcode coverage per element
# ---------------------------------------------------------------------------
# Low barcode counts -> noisy activity estimates. Look at the distribution and
# see how many elements fall under the min-5-barcode threshold.
expr <- read.table(file.path(home_path, "pair_expression_pooled.tsv"),
                   sep = '\t', header = TRUE)

p_bc <- ggplot(expr, aes(n_barcodes)) +
  geom_histogram(bins = 50, fill = "steelblue", color = "white") +
  geom_vline(xintercept = 5, linetype = "dashed", color = "red") +
  scale_x_log10() +
  labs(title = "Barcodes per element (pooled)",
       subtitle = "red line = 5-barcode QC threshold",
       x = "# barcodes (log10)", y = "# elements") +
  theme_bw()

ggsave(file.path(plot_dir, "barcodes_per_element.pdf"),
       p_bc, width = 5, height = 4, dpi = 300)


# ---------------------------------------------------------------------------
# QC 3: Activity distribution vs negative controls
# ---------------------------------------------------------------------------
# Negative controls should center near zero effect; real enhancers should show
# a right shift. This is a sanity check that the assay has signal.
# NOTE: enhancer_effect is NaN for neg controls in the file, so recompute the
# effect uniformly as (log_expression - basal_promoter_activity) for every pair.
expr$is_neg_ctl <- as.logical(expr$is_neg_ctl)
expr$effect     <- expr$log_expression - expr$basal_promoter_activity
expr_pass       <- subset(expr, as.logical(pass_min5bc))

p_null <- ggplot(expr_pass, aes(effect, fill = is_neg_ctl)) +
  geom_density(alpha = 0.5) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  labs(title = "Effect: controls vs. tested elements (pooled, >=5 BC)",
       x = "log_expression - basal promoter activity", y = "density",
       fill = "neg. control") +
  theme_bw()

ggsave(file.path(plot_dir, "activity_vs_negative_controls.pdf"),
       p_null, width = 6, height = 4, dpi = 300)


# ---------------------------------------------------------------------------
# QC 4: Coverage vs. estimate (does low barcode count drive extreme effects?)
# ---------------------------------------------------------------------------
p_cov <- ggplot(expr, aes(n_barcodes, enhancer_effect)) +
  geom_point(alpha = 0.4, size = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  scale_x_log10() +
  labs(title = "Enhancer effect vs. barcode coverage",
       x = "# barcodes (log10)", y = "enhancer effect (log)") +
  theme_bw()

ggsave(file.path(plot_dir, "effect_vs_coverage.pdf"),
       p_cov, width = 5, height = 4, dpi = 300)


# ---------------------------------------------------------------------------
# QC 5: Distribution of enhancer activity, positive controls highlighted
# ---------------------------------------------------------------------------
# Vertical dot plot (jittered) of all pooled enhancer activities. Positive
# controls (pos_ctl_*) should sit at the top; they're the sanity check that the
# assay's dynamic range is real.
enh_activity$is_pos_ctl <- grepl("^pos_ctl", enh_activity$enhancer)

p_dist <- ggplot(enh_activity, aes(x = "", y = enhancer_activity)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_jitter(aes(color = is_pos_ctl, size = is_pos_ctl),
              width = 0.15, alpha = 0.7) +
  geom_text(data = subset(enh_activity, is_pos_ctl),
            aes(label = enhancer), color = "red",
            hjust = -0.3, size = 3) +
  scale_color_manual(values = c(`FALSE` = "grey30", `TRUE` = "red"),
                     guide = "none") +
  scale_size_manual(values = c(`FALSE` = 1.3, `TRUE` = 2.6), guide = "none") +
  labs(title = "Distribution of enhancer activity (pooled)",
       subtitle = "positive controls in red",
       x = NULL, y = "Enhancer activity (log2FC)") +
  theme_bw() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

ggsave(file.path(plot_dir, "enhancer_activity_distribution.pdf"),
       p_dist, width = 4, height = 6, dpi = 300)


# ---------------------------------------------------------------------------
# QC 6: Distribution of enhancer activity, per promoter
# ---------------------------------------------------------------------------
# Same vertical dot plot as QC 5, but faceted by promoter (6 promoters). The
# pooled file collapses across promoters, so use the per promoter x enhancer
# `enhancer_effect` from pair_expression_pooled.tsv as the per-promoter activity.
# Restrict to elements passing the 5-barcode QC so panels aren't driven by
# noisy low-coverage estimates. Positive controls (pos_ctl_*) highlighted.
expr_perprom <- subset(expr, as.logical(pass_min5bc) & !is.na(enhancer_effect))
expr_perprom$is_pos_ctl <- grepl("^pos_ctl", expr_perprom$enhancer)

p_dist_prom <- ggplot(expr_perprom, aes(x = "", y = enhancer_effect)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_jitter(aes(color = is_pos_ctl, size = is_pos_ctl),
              width = 0.15, alpha = 0.7) +
  scale_color_manual(values = c(`FALSE` = "grey30", `TRUE` = "#CD5555"),
                     guide = "none") +
  scale_size_manual(values = c(`FALSE` = 1.3, `TRUE` = 2.6), guide = "none") +
  facet_wrap(~ promoter, nrow = 1) +
  labs(title = "Distribution of enhancer activity, per promoter",
       subtitle = "positive controls in red",
       x = NULL, y = "Enhancer effect (log2FC)") +
  theme_bw() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

ggsave(file.path(plot_dir, "enhancer_activity_distribution_per_promoter.pdf"),
       p_dist_prom, width = 12, height = 6, dpi = 300)

