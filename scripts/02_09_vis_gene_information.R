# mkdir -p logs
# setsid nohup Rscript --no-save --no-restore \
#   scripts/02_09_vis_gene_information.R \
#   > "logs/02_09_vis_gene_information_$(date +%F).log" 2>&1 < /dev/null &
#
# Figures of the gene-information appendix (#sec-fs-information) from
# output/feature_selection/tier_02/information/gene_information_<t>.csv:
#   fs_info_entropy      entropy of the mean profile by gene class
#   fs_info_mutual       BUB mutual information with the cell type by class
#   fs_info_wasserstein  largest 1D Wasserstein distance against the
#                        permuted Welch G statistic
# PDFs in output/feature_selection/tier_02/figures/, PNG copies in
# docs/images/feature_selection/.

root <- here::here()
suppressPackageStartupMessages(library(ggplot2))
source(file.path(root, "R", "02_00_utils.R"))

tier_dir <- file.path(root, "output", "feature_selection", "tier_02")
fig_dir <- file.path(tier_dir, "figures")
info <- do.call(rbind, lapply(c("48h", "72h", "96h"), function(tm) {
  utils::read.csv(file.path(tier_dir, "information", sprintf("gene_information_%s.csv", tm)))
}))
class_levels <- c("filtered early", "perfect marker", "other gate failure",
  "Welch rejected", "Welch selected")
class_colours <- c(
  "filtered early" = "#bdb6ab",
  "perfect marker" = "#7b3294",
  "other gate failure" = "#9a9286",
  "Welch rejected" = "#5b8db8",
  "Welch selected" = "#c45c26"
)
info$class <- factor(info$class, levels = class_levels)
info$time_point <- factor(info$time_point, levels = c("48h", "72h", "96h"),
  labels = c("48 h", "72 h", "96 h"))
n_types <- c("48 h" = 3L, "72 h" = 3L, "96 h" = 5L)

# Class sizes written next to each distribution (#02, #10).
class_n <- function(d, value) {
  d <- d[is.finite(d[[value]]), ]
  n <- stats::aggregate(d[[value]], list(time_point = d$time_point, class = d$class), length)
  n$label <- paste0("n = ", fmt_n(n$x))
  n
}

halfeye <- function(d, value, xlab, title, subtitle, x_max = NULL, x_trans = "identity",
                    x_breaks = ggplot2::waiver()) {
  d <- d[is.finite(d[[value]]), ]
  n <- class_n(d, value)
  n$x_pos <- if (is.null(x_max)) max(d[[value]]) else x_max
  ggplot(d, aes(x = .data[[value]], y = class, fill = class)) +
    ggdist::stat_slab(scale = 0.6, alpha = 0.85, normalize = "groups",
      colour = NA, adjust = 0.8) +
    ggdist::stat_pointinterval(.width = c(0.5, 0.95), point_size = 1.2,
      colour = "grey15", position = position_nudge(y = -0.08)) +
    # Below the interval, clear of the slab of the next class (scale 0.6).
    geom_text(data = n, aes(x = x_pos, y = class, label = label), inherit.aes = FALSE,
      hjust = 1, size = 3, colour = "grey30", position = position_nudge(y = -0.25)) +
    facet_wrap(~time_point, nrow = 1) +
    scale_fill_manual(values = class_colours, guide = "none") +
    scale_x_continuous(transform = x_trans, breaks = x_breaks) +
    labs(x = xlab, y = NULL, title = title, subtitle = subtitle) +
    theme_slide() +
    theme(panel.spacing.x = unit(1.2, "lines"))
}

med <- function(cls, value, tm = "96 h") {
  stats::median(info[[value]][info$class == cls & info$time_point == tm], na.rm = TRUE)
}

save_figure(
  halfeye(
    info,
    "entropy",
    "normalised entropy of the mean profile, H / log J (0 = one type, 1 = equal means)",
    sprintf(
      "Mean-profile entropy flags perfect markers, not the Welch gate (kept %.2f, rejected %.2f at 96 h)",
      med("Welch selected", "entropy"), med("Welch rejected", "entropy")
    ),
    "Size-factor normalised type means, types weighted equally; genes with no count left out\nslab: density; point: median; bars: 50 % and 95 % of genes"
  ),
  "fs_info_entropy",
  fig_dir,
  data = list(info = info[, c("gene", "time_point", "class", "entropy")]),
  width = 11,
  height = 5.2
)

mi <- info[info$class != "filtered early", ]
mi$class <- droplevels(mi$class)
save_figure(
  halfeye(
    mi,
    "mi_norm",
    "mutual information with the cell type, I(X; C) / log J (BUB estimator; pseudo-log axis, linear below 0.01)",
    sprintf(
      "Genes kept by the Welch gate carry more information on the cell type (median %.3f against %.3f rejected at 96 h)",
      med("Welch selected", "mi_norm"),
      med("Welch rejected", "mi_norm")
    ),
    sprintf(
      "Raw counts, %s cells per type drawn 10 times (balanced, uniform type weights); estimates below 0 are bias-corrected noise",
      paste(sprintf("%s: %d", names(n_types), tapply(mi$n_per_type, mi$time_point, max)), collapse = ", ")
    ),
    x_trans = scales::pseudo_log_trans(sigma = 0.01),
    x_breaks = c(0, 0.03, 0.1, 0.3, 1)
  ),
  "fs_info_mutual",
  fig_dir,
  data = list(info = mi[, c("gene", "time_point", "class", "h_x", "h_x_given_c", "mi", "mi_sd", "mi_norm")]),
  width = 11,
  height = 4.6
)

w <- info[info$class %in% c("Welch selected", "Welch rejected") & is.finite(info$d_max), ]
w$class <- droplevels(w$class)
w <- w[order(w$class), ] # selected drawn last
rho <- vapply(split(w, w$time_point), function(x) {
  stats::cor(x$d_max, x$welch_perm_stat, method = "spearman")
}, numeric(1))
# Label the three genes with the largest distance per time (#44).
top <- do.call(rbind, lapply(split(w, w$time_point), function(x) x[order(-x$d_max)[1:3], ]))
rho_lab <- data.frame(time_point = factor(names(rho), levels = levels(w$time_point)),
  label = sprintf("Spearman %.2f", rho))
save_figure(
  ggplot(w, aes(x = welch_perm_stat, y = d_max, colour = class)) +
    geom_point(size = 0.5, alpha = 0.25, stroke = 0) +
    geom_point(data = top, size = 1.6, colour = "grey10") +
    ggrepel::geom_text_repel(data = top, aes(label = gene), colour = "grey10",
      size = 3, fontface = "italic", min.segment.length = 0, seed = 1) +
    geom_text(data = rho_lab, aes(x = 0, y = Inf, label = label), inherit.aes = FALSE,
      hjust = -0.05, vjust = 1.5, size = 3.2, colour = "grey20") +
    facet_wrap(~time_point, nrow = 1, scales = "free_x") +
    scale_x_continuous(trans = "log1p", breaks = c(0, 3, 10, 30, 100, 300, 1000)) +
    scale_colour_manual(values = class_colours, name = NULL,
      guide = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
    labs(
      x = "permuted Welch G statistic (log(1 + x) axis)",
      y = "largest W1 between two types / pooled sd",
      title = sprintf(
        "The Wasserstein distance ranks genes as the Welch statistic does (Spearman %.2f to %.2f)",
        min(rho), max(rho)
      ),
      subtitle = "W1 on NB Pearson residuals of the intercept-only model; genes that pass the presence gate; labelled: three largest distances per time"
    ) +
    theme_slide() +
    theme(legend.position = "top", panel.spacing.x = unit(1.2, "lines")),
  "fs_info_wasserstein",
  fig_dir,
  data = list(info = w[, c("gene", "time_point", "class", "welch_perm_stat", "d_max", "pair", "d_bar")]),
  width = 11,
  height = 4.8
)
print(sessionInfo())
