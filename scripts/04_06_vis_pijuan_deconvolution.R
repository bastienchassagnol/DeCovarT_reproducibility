# Rscript --no-save --no-restore scripts/04_06_vis_pijuan_deconvolution.R
#
# Figures of the Pijuan-Sala appendix of chapter 04, from
# scripts/04_06_stats_pijuan_summary.R:
#   pijuan_rmse            RMSE per method, reference and time (CTL)
#   pijuan_composition     DeCovarT shrinkage estimates against the
#                          Suppinger scored-cell fractions, both protocols
# SVG, PDF and RDS in output/references/pijuan_sala/figures/, PNG in
# docs/images/pijuan_sala/.

root <- here::here()
source(file.path(root, "R", "02_00_utils.R"))
source(file.path(root, "R", "02_07_vis_pijuan_reference.R"))
source(file.path(root, "R", "04_01_stats_deconvolution.R"))

shared_dir <- file.path(root, "output", "references", "pijuan_sala")
fig_dir <- file.path(shared_dir, "figures")
png_dir <- file.path(root, "docs", "images", "pijuan_sala")
time_label <- function(tm) sub("h$", " h", tm)
pal <- pijuan_colours(file.path(root, "data", "dictionaries"))

metrics <- utils::read.csv(
  file.path(shared_dir, "pijuan_metrics.csv"),
  stringsAsFactors = FALSE
)
estimates <- utils::read.csv(
  file.path(shared_dir, "pijuan_estimates.csv"),
  stringsAsFactors = FALSE
)
# The other references of the tables (`_fixed`, `_wg`) belong to the
# misspecification figure and to the article.
refs <- c(
  "suppinger",
  "ps2019_knowledge",
  "ps2019_spillover",
  "ps2024_knowledge",
  "ps2024_spillover"
)
metrics <- metrics[metrics$reference %in% refs, , drop = FALSE]
estimates <- estimates[estimates$reference %in% refs, , drop = FALSE]
split_ref <- function(ref) {
  data.frame(
    atlas = ifelse(ref == "suppinger", "Suppinger", sub("_.*$", "", ref)),
    strategy = ifelse(
      ref == "suppinger",
      "own reference",
      sub("^[^_]*_", "", ref)
    )
  )
}
shapes <- c("own reference" = 16, knowledge = 17, spillover = 1)

# ==========================================================================
# RMSE per method ----
# ==========================================================================

m <- metrics[is.finite(metrics$rmse), , drop = FALSE]
s <- stats::aggregate(
  rmse ~ reference + method + time,
  data = m,
  FUN = function(x) {
    c(mean = mean(x), lo = min(x), hi = max(x))
  }
)
s <- data.frame(s[, 1:3], s$rmse)
s <- cbind(s, split_ref(s$reference))
order_methods <- names(sort(tapply(s$mean, s$method, mean), decreasing = TRUE))
s$method <- factor(s$method, levels = order_methods)
s$time <- factor(
  time_label(s$time),
  levels = time_label(c("48h", "72h", "96h"))
)
s$atlas <- factor(s$atlas, levels = names(reference_colours()))
s$strategy <- factor(s$strategy, levels = names(shapes))
dodge <- ggplot2::position_dodge(width = 0.75)
p <- ggplot2::ggplot(
  s,
  ggplot2::aes(
    mean,
    method,
    colour = atlas,
    shape = strategy,
    group = interaction(atlas, strategy)
  )
) +
  ggplot2::geom_linerange(
    ggplot2::aes(xmin = lo, xmax = hi),
    position = dodge,
    linewidth = 0.4
  ) +
  ggplot2::geom_point(position = dodge, size = 1.8) +
  ggplot2::facet_wrap(~time, nrow = 1L) +
  ggplot2::scale_colour_manual(values = reference_colours()) +
  ggplot2::scale_shape_manual(values = shapes) +
  ggplot2::scale_x_continuous(
    limits = c(0, NA),
    expand = ggplot2::expansion(mult = c(0, 0.05))
  ) +
  ggplot2::labs(
    x = "RMSE against the Suppinger scored-cell fractions (control arm)",
    y = NULL,
    colour = "Reference",
    shape = "Classes",
    title = "At 72 and 96 h, embryo references raise the composition error of almost every method",
    subtitle = "Point: mean of the three control-arm replicates; bar: range. Union of classes: absent ones count as zero. Welch panel of each reference"
  ) +
  theme_slide() +
  ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
save_figure(
  p,
  "pijuan_rmse",
  fig_dir,
  png_dir,
  width = 13,
  height = 8,
  data = s
)

# ==========================================================================
# Composition estimated by DeCovarT shrinkage ----
# ==========================================================================

observed <- observed_scored_fractions(file.path(
  reference_dirs("suppinger", root)$tier_01,
  "cell_counts.csv"
))
e <- estimates[estimates$method == "DeCovarT shrinkage", , drop = FALSE]
e <- stats::aggregate(
  proportion ~ reference + time + arm + cell_type,
  data = e,
  FUN = mean
)
e <- cbind(e, split_ref(e$reference))
keep <- stats::ave(e$proportion, e$time, e$cell_type, FUN = max) >= 0.01 |
  paste(e$time, e$cell_type) %in% paste(observed$time, observed$cell_type)
e <- e[keep, , drop = FALSE]
classes <- names(pal$colours)[
  names(pal$colours) %in% unique(c(e$cell_type, observed$cell_type))
]
e$cell_type <- factor(e$cell_type, levels = rev(classes))
obs <- observed[observed$cell_type %in% classes, , drop = FALSE]
obs <- obs[paste(obs$time) %in% unique(e$time), , drop = FALSE]
obs$arm <- "standard"
obs$cell_type <- factor(obs$cell_type, levels = rev(classes))
lab_arm <- c(standard = "Control", early = "Early pulse")
e$arm <- factor(lab_arm[e$arm], levels = lab_arm)
obs$arm <- factor(lab_arm[obs$arm], levels = lab_arm)
e$time <- factor(
  time_label(e$time),
  levels = time_label(c("48h", "72h", "96h"))
)
obs$time <- factor(time_label(obs$time), levels = levels(e$time))
e$atlas <- factor(e$atlas, levels = names(reference_colours()))
e$strategy <- factor(e$strategy, levels = names(shapes))
dodge_v <- ggplot2::position_dodge(width = 0.7)
q <- ggplot2::ggplot(e, ggplot2::aes(proportion, cell_type)) +
  ggplot2::geom_col(
    data = obs,
    ggplot2::aes(observed, cell_type),
    fill = "#e6e1d8",
    width = 0.8
  ) +
  ggplot2::geom_point(
    ggplot2::aes(
      colour = atlas,
      shape = strategy,
      group = interaction(atlas, strategy)
    ),
    position = dodge_v,
    size = 1.7
  ) +
  ggplot2::facet_grid(arm ~ time) +
  ggplot2::scale_colour_manual(values = reference_colours()) +
  ggplot2::scale_shape_manual(values = shapes) +
  ggplot2::scale_x_continuous(
    labels = function(x) paste0(round(100 * x), " %"),
    limits = c(0, 1),
    expand = ggplot2::expansion(mult = c(0, 0.02))
  ) +
  ggplot2::scale_y_discrete(labels = coloured_axis_labels("y")$labels) +
  ggplot2::labs(
    x = "Estimated proportion (mean of three replicates)",
    y = NULL,
    colour = "Reference",
    shape = "Classes",
    title = "DeCovarT shrinkage: where the embryo references put the mass",
    subtitle = "Grey bars: Suppinger scored-cell fractions (control arm only); classes shown when estimated at 1 % or more somewhere"
  ) +
  theme_slide() +
  coloured_axis_labels("y")$theme +
  ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
save_figure(
  q,
  "pijuan_composition",
  fig_dir,
  png_dir,
  width = 13,
  height = 10,
  data = list(estimates = e, observed = obs)
)
