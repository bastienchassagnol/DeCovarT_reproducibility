# Rscript --no-save --no-restore scripts/05_04_vis_early_wnt_inference.R
#
# Figures of chapter 5 (early versus standard Wnt) from the tables of
# scripts/05_03_stats_early_wnt_sandbox.R and
# 05_04_stats_early_wnt_inference.R; each figure is drawn only when its
# tables exist.
#   fig_ewnt_sandbox     error of each rule against the Halton reference
#   fig_ewnt_omnibus     omnibus p-value of each derivation, per time
#   fig_ewnt_contrasts   absolute proportion contrast, 95% intervals
#   fig_ewnt_ilr         ILR-pivot contrast, 95% Wald intervals
#   fig_ewnt_replicates  Newton replicates, arm means, interval against scatter
# Outputs: docs/images/early_wnt_inference/<name>.{svg,pdf,png,rds}

root <- here::here()
source(file.path(root, "R", "02_00_utils.R"))
suppressPackageStartupMessages(library(ggplot2))
in_dir <- file.path(root, "output", "early_wnt_inference")
fig_dir <- file.path(root, "docs", "images", "early_wnt_inference")
read_if <- function(name) {
  path <- file.path(in_dir, name)
  if (!file.exists(path) || file.info(path)$size == 0L) return(NULL)
  out <- tryCatch(
    utils::read.csv(path, stringsAsFactors = FALSE, fileEncoding = "UTF-8"),
    error = function(e) NULL
  )
  if (is.null(out) || !nrow(out)) NULL else out
}
# Okabe-Ito, colour-blind safe; grey for baselines.
route_colours <- c(
  "Node ME, full composition" = "#D55E00",
  "Gaussian ME, sub-composition" = "#0072B2",
  "Gaussian ME, expected U, sub-composition" = "#56B4E9",
  "Plug-in, sub-composition" = "#CC79A7",
  "Baseline" = "grey45"
)

# Sandbox ---------------------------------------------------------------------
mean_tab <- read_if("sandbox_mean.csv")
marg_tab <- read_if("sandbox_marginal.csv")
if (!is.null(mean_tab) && !is.null(marg_tab)) {
  a <- stats::aggregate(cbind(error, sec) ~ d + method + n_nodes, mean_tab, max)
  a$integral <- "Mean composition (probability)"
  b <- marg_tab[marg_tab$panel != "full" & marg_tab$n_nodes < max(marg_tab$n_nodes, na.rm = TRUE) |
    marg_tab$method %in% c("gaussian", "laplace"), ]
  b <- b[b$panel != "full", ]
  b$n_nodes[is.na(b$n_nodes)] <- 1L
  b$n_nodes[b$method == "gaussian"] <- 1L
  b <- stats::aggregate(cbind(error, sec) ~ d + method + n_nodes, b, max)
  b$integral <- "Integrated profile log-likelihood"
  dd <- rbind(a, b)
  dd <- dd[dd$error > 0, ]
  dd$error <- pmax(dd$error, 1e-12)
  dd$integral <- factor(dd$integral, levels = c(
    "Mean composition (probability)", "Integrated profile log-likelihood"))
  dd$dimension <- paste0("J - 1 = ", dd$d)
  facet_levels <- unlist(lapply(sort(unique(dd$d)), function(d) {
    paste0("J - 1 = ", d, ": ", levels(dd$integral))
  }))
  dd$facet <- factor(paste0(dd$dimension, ": ", dd$integral), levels = facet_levels)
  method_lab <- c(
    gauss_hermite = "Gauss–Hermite", qmc = "Halton QMC", mc = "Monte Carlo",
    delta2 = "Second-order delta", gaussian = "Gaussian closed form", laplace = "Laplace")
  dd$method <- factor(method_lab[dd$method], levels = method_lab)
  node_def <- "A node is one abscissa of the rule in the ILR coordinates, together with its weight"
  # Two hues would not separate six rules; Okabe-Ito, with shape as a second channel.
  p <- ggplot(dd, aes(n_nodes, error, colour = method, shape = method)) +
    geom_line(aes(group = method), linewidth = 0.5) +
    geom_point(size = 2.4) +
    scale_x_log10() +
    scale_y_log10() +
    facet_wrap(~facet, scales = "free_y", nrow = 2) +
    scale_colour_manual(values = c("#0072B2", "#E69F00", "#999999", "#CC79A7", "#009E73", "#D55E00"),
      drop = FALSE) +
    scale_shape_manual(values = c(16, 17, 15, 18, 1, 2), drop = FALSE) +
    labs(
      x = "Nodes (log scale): one ILR abscissa and its weight",
      y = "Largest absolute error against the Halton reference (log scale)",
      colour = node_def, shape = NULL,
      title = "The mean composition converges; the integrated likelihood does not",
      subtitle = "Gaussian closed form and Laplace are not node sets; both are drawn at one node.") +
    theme_slide(13) +
    theme(legend.box = "vertical", plot.margin = margin(6, 12, 10, 6)) +
    guides(shape = "none", colour = guide_legend(nrow = 1, title.position = "top",
      override.aes = list(shape = c(16, 17, 15, 18, 1, 2))))
  save_figure(p, "fig_ewnt_sandbox", fig_dir, fig_dir, width = 11, height = 8,
    data = list(data = dd, mean = mean_tab, marginal = marg_tab))
}

# Omnibus ---------------------------------------------------------------------
omni <- read_if("omnibus_light.csv")
if (!is.null(omni)) {
  omni <- omni[is.finite(omni$p_chisq), ]
  boot <- read_if("omnibus_bootstrap.csv")
  manova <- read_if("manova.csv")
  rows <- data.frame(
    time = omni$time, strategy = omni$strategy, covariance = omni$covariance,
    estimand = omni$estimand, calibration = "chi-square (Wilks)", p = omni$p_chisq
  )
  rows$calibration[rows$strategy == "baseline_wald"] <- "chi-square (naive)"
  if (!is.null(boot)) {
    rows <- rbind(rows, data.frame(time = boot$time, strategy = boot$strategy,
      covariance = boot$covariance, estimand = boot$estimand,
      calibration = "parametric bootstrap", p = boot$p_boot))
  }
  if (!is.null(manova) && nrow(manova) > 0L) {
    rows <- rbind(rows, data.frame(time = manova$time, strategy = "manova",
      covariance = manova$test, estimand = "ilr", calibration = "exact F", p = manova$p_value))
  }
  # Proportion and ILR nulls coincide unless the covariance differs by arm.
  rows <- rows[!(rows$estimand == "ilr" & rows$covariance != "spherical_group" &
    rows$strategy %in% c("nodes", "plugin_sub", "gaussian_sub", "gaussian_sub_expected")), ]
  cov_lab <- c(none = "Xi = 0", spherical = "tau^2 I", spherical_group = "tau_d^2 I",
    diagonal = "diag", gamma_1 = "diagonal", gamma_0.5 = "gamma = 0.5")
  strat_lab <- c(nodes = "Node ME, full composition",
    gaussian_sub = "Gaussian ME, sub-composition",
    gaussian_sub_expected = "Gaussian ME, expected U, sub-composition",
    plugin_sub = "Plug-in, sub-composition", manova = "Plug-in, sub-composition",
    baseline_wald = "Baseline", baseline_wald_sub = "Baseline")
  rows$route <- strat_lab[rows$strategy]
  rows$variant <- ifelse(rows$strategy == "manova", paste("MANOVA (sub-composition),", rows$covariance),
    ifelse(rows$strategy %in% c("baseline_wald", "baseline_wald_sub"),
      paste0("Regularised Wald on p", ifelse(rows$strategy == "baseline_wald_sub", " (sub-composition)", ""), ", ", cov_lab[rows$covariance]),
      paste0(rows$route, ", ", cov_lab[rows$covariance],
        ifelse(rows$covariance == "spherical_group", paste0(" (", rows$estimand, " null)"), ""))))
  floor_p <- 1e-20
  rows$p_plot <- pmax(rows$p, floor_p)
  ord <- stats::aggregate(p_plot ~ variant, rows, function(x) median(log10(x)))
  rows$variant <- factor(rows$variant, levels = ord$variant[order(ord$p_plot, decreasing = TRUE)])
  p <- ggplot(rows, aes(p_plot, variant, colour = route, shape = calibration)) +
    geom_vline(xintercept = 0.05, linetype = "dashed", colour = "grey40") +
    geom_point(size = 2.6) +
    scale_x_log10(breaks = c(1e-20, 1e-10, 0.05),
      labels = c("<=1e-20", "1e-10", "0.05")) +
    facet_wrap(~time, nrow = 1) +
    scale_colour_manual(values = route_colours) +
    labs(x = "Omnibus p-value (log scale)", y = NULL, colour = NULL, shape = NULL,
      title = if (all(rows$p < 0.05)) "Every defined omnibus p-value is below 0.05" else "Omnibus p-value of each derivation, per time point") +
    theme_slide(14) +
    theme(legend.box = "vertical", panel.spacing = unit(2.8, "lines"),
      plot.margin = margin(6, 18, 6, 6)) +
    guides(colour = guide_legend(nrow = 3, order = 1), shape = guide_legend(nrow = 1, order = 2))
  save_figure(p, "fig_ewnt_omnibus", fig_dir, fig_dir, width = 13, height = 7.5,
    data = list(data = rows, floor_p = floor_p))
}

# Contrasts -------------------------------------------------------------------
# A red cross marks a boundary null that the chi-bar-square test does not
# reject: every face bulk of that arm has the component at 0 or 1, and
# every such test has p >= 0.05. The Newton rows that reject the boundary
# null keep their interval.
boundary <- read_if("boundary_lrt.csv")
crosses <- NULL
if (!is.null(boundary)) {
  pieces <- lapply(split(boundary, paste(boundary$time, boundary$arm, boundary$cell_type)), function(g) {
    if (all(g$p_value >= 0.05)) {
      data.frame(time = g$time[[1L]], arm = g$arm[[1L]], cell_type = g$cell_type[[1L]],
        null_value = g$null_value[[1L]], stringsAsFactors = FALSE)
    }
  })
  crosses <- do.call(rbind, pieces)
}
# Wording already used in chapter 6. Applied only to the largest positive
# and the largest negative proportion shift of a time.
bio_phrase <- function(cell_type, estimate) {
  if (cell_type == "Ectopic pluripotency" && estimate > 0) return("ectopic pluripotency up")
  if (cell_type == "Primitive streak" && estimate < 0) return("primitive streak down")
  if (cell_type == "Pre-somitic mesoderm" && estimate < 0) return("pre-somitic mesoderm down")
  NA_character_
}

raw <- read_if("contrasts_light.csv")
est <- read_if("estimates_newton.csv")
boot_c <- read_if("contrasts_bootstrap.csv")
if (!is.null(raw) && !is.null(est)) {
  for (cl in c("lower_type", "upper_type", "part_status")) if (!cl %in% names(raw)) raw[[cl]] <- NA
  keep <- c("time", "model", "cell_type", "estimand", "estimate", "lower", "upper", "method",
    "lower_type", "upper_type")
  # A time where one arm sits on a vertex (one type alone) has no
  # model-based contrast for any type: no interval is forced there.
  vertex_times <- unique(est$time[est$p_newton > 1 - 1e-6])
  # Parts at zero in an arm are dropped from the model-based contrasts and
  # shown as a red cross (their boundary test is in boundary_lrt.csv).
  zero_parts <- unique(est[est$p_newton < 1e-6, c("time", "arm", "cell_type")])
  if (nrow(zero_parts)) {
    extra <- data.frame(time = zero_parts$time, arm = zero_parts$arm,
      cell_type = zero_parts$cell_type, null_value = 0, stringsAsFactors = FALSE)
    crosses <- unique(rbind(crosses, extra))
  }
  prim <- raw[raw$model == "nodes|spherical|ilr" & raw$estimand == "proportion" & raw$method == "profile" &
    !raw$time %in% vertex_times, keep]
  welch <- raw[raw$model == "baseline_welch" & raw$estimand == "proportion" & raw$method == "welch", keep]
  ilr <- raw[raw$model == "nodes|spherical|ilr" & raw$estimand == "ilr_pivot" & raw$method == "wald" &
    !raw$time %in% vertex_times, keep]
  prim$route <- "Integrated likelihood, profile"
  welch$route <- "Welch t"
  ilr$route <- "Integrated likelihood, Wald"
  prop <- rbind(prim, welch)
  if (!is.null(boot_c)) {
    bt <- boot_c[boot_c$method == "bootstrap", ]
    for (cl in keep) if (!cl %in% names(bt)) bt[[cl]] <- NA
    bt <- bt[, keep]
    bt$route <- "Sub-composition, bootstrap"
    prop <- rbind(prop, bt)
  }
  prop <- prop[is.finite(prop$estimate) & is.finite(prop$lower) & is.finite(prop$upper), ]
  ilr <- ilr[is.finite(ilr$estimate) & is.finite(ilr$lower) & is.finite(ilr$upper), ]
  early <- stats::aggregate(p_newton ~ time + cell_type, est[est$arm == "early", ], mean)
  # Bold only on the proportion forest, and only where the profile interval
  # excludes zero and the row is not a boundary cross.
  bold_key <- paste(prim$cell_type, prim$time)[prim$lower > 0 | prim$upper < 0]
  if (!is.null(crosses)) {
    bold_key <- setdiff(bold_key, paste(crosses$cell_type, crosses$time))
  }
  # Smallest early-arm mean at the bottom, so the largest share is at the top.
  y_of <- function(cell_type, time, bold = FALSE) {
    flag <- if (bold) ifelse(paste(cell_type, time) %in% bold_key, "bold", "plain") else rep("plain", length(cell_type))
    levels <- unlist(lapply(split(early, early$time), function(m) {
      m <- m[order(m$p_newton), ]
      this <- if (bold) ifelse(paste(m$cell_type, m$time) %in% bold_key, "bold", "plain") else rep("plain", nrow(m))
      paste(m$cell_type, m$time, this, sep = "\n")
    }), use.names = FALSE)
    factor(paste(cell_type, time, flag, sep = "\n"), levels = levels)
  }
  prop$y <- y_of(prop$cell_type, prop$time, bold = TRUE)
  ilr$y <- y_of(ilr$cell_type, ilr$time, bold = FALSE)
  crossed <- function(cell_type, time) {
    if (is.null(crosses)) return(rep(FALSE, length(cell_type)))
    paste(cell_type, time) %in% paste(crosses$cell_type, crosses$time)
  }
  prop$cross <- crossed(prop$cell_type, prop$time)
  ilr$cross <- crossed(ilr$cell_type, ilr$time)
  tab <- axis_colour_table()
  y_labels <- function(x) {
    vapply(x, function(level) {
      bits <- strsplit(level, "\n", fixed = TRUE)[[1L]]
      span_axis_label(bits[[1L]], tab, bold = if (bits[[3L]] == "bold") bits[[1L]] else character())
    }, character(1), USE.NAMES = FALSE)
  }
  families <- systemfonts::system_fonts()$family
  family <- if ("Noto Sans" %in% families) "Noto Sans" else NULL
  axis_theme <- ggplot2::theme(axis.text.y = marquee::element_marquee(family = family, hjust = 1))
  cross_rows <- function(d, x_of) {
    if (is.null(crosses)) return(NULL)
    hit <- crosses[paste(crosses$cell_type, crosses$time) %in% paste(d$cell_type, d$time), ]
    if (!nrow(hit)) return(NULL)
    est_row <- d[match(paste(hit$cell_type, hit$time), paste(d$cell_type, d$time)), ]
    data.frame(time = hit$time, cell_type = hit$cell_type, arm = hit$arm,
      null_value = hit$null_value, y = est_row$y, x = x_of(est_row$estimate),
      stringsAsFactors = FALSE)
  }
  cross_note <- function(hit) {
    if (is.null(hit) || !nrow(hit)) return("No boundary null was left unrejected")
    paste(apply(hit, 1L, function(r) {
      sprintf("%s at %s in the %s arm (%s)", r[["cell_type"]],
        if (as.numeric(r[["null_value"]]) > 0.5) "1" else "0", r[["arm"]], sub("h$", " h", r[["time"]]))
    }), collapse = "; ")
  }
  forest <- function(d, x_of, xlab, title, x_lab_fmt) {
    shown <- d[!d$cross, ]
    hit <- cross_rows(d, x_of)
    span <- range(c(x_of(shown$lower), x_of(shown$upper), 0), na.rm = TRUE)
    pad <- 0.08 * diff(span)
    x_text <- span[[2L]] + pad
    shown$x <- x_of(shown$estimate)
    shown$xmin <- x_of(shown$lower)
    shown$xmax <- x_of(shown$upper)
    shown$lab <- x_lab_fmt(shown$lower, shown$upper)
    if ("lab_lo" %in% names(shown)) {
      shown$lab <- paste0(shown$lab, ifelse(shown$lab_lo != "" | shown$lab_hi != "", "\u2020", ""))
    }
    strip <- unique(data.frame(time = d$time, stringsAsFactors = FALSE))
    strip$y <- tapply(as.numeric(d$y), d$time, max)[strip$time] + 1.15
    strip$x_left <- span[[1L]] * 0.55
    strip$x_right <- span[[2L]] * 0.55
    curves <- NULL
    if (identical(xlab, "absolute")) {
      curves <- do.call(rbind, lapply(split(prim, prim$time), function(g) {
        hi <- g[which.max(g$estimate), ]
        lo <- g[which.min(g$estimate), ]
        rows <- rbind(hi, lo)
        rows$phrase <- mapply(bio_phrase, rows$cell_type, rows$estimate)
        rows <- rows[!is.na(rows$phrase), ]
        if (!nrow(rows)) return(NULL)
        rows$y <- y_of(rows$cell_type, rows$time, bold = TRUE)
        rows$x <- 100 * rows$estimate
        # Keep the phrase inside the panel: positive labels sit left of the
        # point, negative labels sit right of it.
        rows$xend <- rows$x + ifelse(rows$estimate > 0, -4, 6)
        rows$yend <- as.numeric(rows$y) + 0.42
        rows
      }))
    }
    route_colours <- c(
      "Integrated likelihood, profile" = "#1d4e89",
      "Sub-composition, bootstrap" = "#009E73",
      "Welch t" = "#c45c26",
      "Integrated likelihood, Wald" = "#1d4e89",
      "At 0 or 1 in one arm, no interval" = "#b00020"
    )
    route_shapes <- c(
      "Integrated likelihood, profile" = 16, "Sub-composition, bootstrap" = 15,
      "Welch t" = 17, "Integrated likelihood, Wald" = 16, "At 0 or 1 in one arm, no interval" = 4
    )
    p <- ggplot(shown, aes(x, y, colour = route, shape = route)) +
      geom_vline(xintercept = 0, linetype = "dashed", colour = "#1c2b24") +
      geom_linerange(aes(xmin = xmin, xmax = xmax), position = position_dodge(width = 0.8), linewidth = 0.9) +
      geom_point(position = position_dodge(width = 0.8), size = 2.4) +
      geom_text(aes(x = x_text, label = lab), position = position_dodge(width = 0.8),
        hjust = 0, size = 3.1, colour = "#1c2b24", show.legend = FALSE) +
      geom_text(data = strip, aes(x = x_left, y = y), label = "standard Wnt higher",
        inherit.aes = FALSE, hjust = 1, size = 3.2, colour = "#1c2b24") +
      geom_text(data = strip, aes(x = x_right, y = y), label = "early Wnt higher",
        inherit.aes = FALSE, hjust = 0, size = 3.2, colour = "#1c2b24")
    if (!is.null(hit)) {
      hit$route <- "At 0 or 1 in one arm, no interval"
      p <- p + geom_point(data = hit, aes(x, y, colour = route, shape = route),
        size = 3.2, stroke = 1.2)
    }
    if (!is.null(curves) && nrow(curves) > 0L) {
      p <- p +
        geom_curve(data = curves, aes(x = x, y = as.numeric(y), xend = xend, yend = yend),
          inherit.aes = FALSE, curvature = 0.25, colour = "#1c2b24",
          arrow = arrow(length = unit(2, "mm"), type = "closed")) +
        geom_text(data = curves, aes(x = xend, y = yend, label = phrase),
          inherit.aes = FALSE, hjust = ifelse(curves$estimate > 0, 1, 0),
          vjust = 0, size = 3.2, colour = "#1c2b24")
    }
    present <- intersect(names(route_shapes), c(unique(as.character(shown$route)), if (!is.null(hit)) "At 0 or 1 in one arm, no interval"))
    p +
      facet_wrap(~time, scales = "free_y", nrow = 1) +
      scale_y_discrete(labels = y_labels, drop = TRUE) +
      scale_colour_manual(values = route_colours, breaks = present) +
      scale_shape_manual(values = route_shapes, breaks = present) +
      labs(x = xlab, y = NULL, colour = NULL, shape = NULL, title = title,
        subtitle = paste0("Red cross: part at 0 or 1 in one arm, no interval. ",
          "Bold: profile interval excludes zero (no multiplicity adjustment). ",
          "\u2020: end at the feasible limit.")) +
      theme_slide(14) +
      axis_theme +
      guides(shape = "none", colour = guide_legend(nrow = 1,
        override.aes = list(shape = unname(route_shapes[present])))) +
      coord_cartesian(clip = "off") +
      theme(plot.margin = margin(8, 78, 6, 6), panel.spacing = unit(9, "lines"))
  }
  prop_title <- if (all(prop$lower > 0 | prop$upper < 0)) {
    "Every 95% interval excludes zero; the Welch interval is the wider one"
  } else {
    "Early minus standard mean proportion, with 95% intervals"
  }
  # "absolute" asks forest() for the curved labels; the axis title is set after.
  # A boundary-typed profile end (flat profile up to the feasible limit) is
  # printed with a dagger.
  dag <- function(type) ifelse(!is.na(type) & type == "boundary", "\u2020", "")
  prop$lab_lo <- dag(prop$lower_type)
  prop$lab_hi <- dag(prop$upper_type)
  p_prop <- forest(prop, function(x) 100 * x, "absolute", prop_title,
    function(lo, hi) sprintf("[%.1f, %.1f]", 100 * lo, 100 * hi))
  p_prop <- p_prop + labs(x = "Early minus standard, mean proportion (percentage points)")
  save_figure(p_prop, "fig_ewnt_contrasts", fig_dir, fig_dir, width = 15, height = 9,
    data = list(data = prop, crosses = crosses, early_mean = early))
  p_ilr <- forest(ilr, identity, "ILR units",
    "ILR pivot, a scaled centred log-ratio",
    function(lo, hi) sprintf("[%.2f, %.2f]", lo, hi))
  p_ilr <- p_ilr + labs(
    x = "ILR pivot (early arm). Positive: higher than the other types",
    subtitle = "Scaled centred log-ratio. Red cross: part at 0 or 1 in one arm, no interval.")
  save_figure(p_ilr, "fig_ewnt_ilr", fig_dir, fig_dir, width = 15, height = 7,
    data = list(data = ilr, crosses = crosses))

  # Three columns: replicate raincloud, arm means, empirical scatter against
  # the profile half-width. Same type order. 96 h joins when its profile rows exist.
  use <- est[paste(est$cell_type, est$time) %in% paste(prim$cell_type, prim$time), ]
  use$y <- y_of(use$cell_type, use$time)
  use$arm <- factor(use$arm, levels = c("early", "standard"))
  arm_colours <- c(early = "#0072B2", standard = "#E69F00")
  arm_lab <- c(early = "Early Wnt", standard = "Standard Wnt")
  p_rain <- ggplot(use, aes(p_newton, y, fill = arm, colour = arm)) +
    ggdist::stat_slab(position = position_dodge(width = 0.7), scale = 0.65,
      alpha = 0.4, colour = NA, adjust = 1) +
    ggdist::stat_dots(position = position_dodge(width = 0.7), side = "bottom",
      scale = 0.3, binwidth = NA, overflow = "compress") +
    scale_x_continuous(labels = c("0", "100"), breaks = c(0, 1),
      limits = c(0, 1), expand = expansion(mult = c(0.02, 0.02))) +
    scale_y_discrete(labels = y_labels, drop = TRUE) +
    scale_fill_manual(values = arm_colours, labels = arm_lab, name = "Arm") +
    scale_colour_manual(values = arm_colours, labels = arm_lab, name = "Arm") +
    facet_wrap(~time, scales = "free_y", nrow = 1) +
    labs(x = "Proportion (%)", y = NULL, fill = "Arm", colour = "Arm",
      title = "Three replicates per arm") +
    theme_slide(13) + axis_theme +
    guides(colour = "none")
  means <- stats::aggregate(p_newton ~ time + arm + cell_type, use, mean)
  means$y <- y_of(means$cell_type, means$time)
  means$arm <- factor(means$arm, levels = c("early", "standard"))
  p_mean <- ggplot(means, aes(p_newton, y, fill = arm)) +
    geom_col(position = position_dodge(width = 0.7), width = 0.62) +
    scale_x_continuous(labels = c("0", "100"), breaks = c(0, 1),
      limits = c(0, 1), expand = expansion(mult = c(0, 0.02))) +
    scale_y_discrete(labels = y_labels, drop = TRUE) +
    scale_fill_manual(values = arm_colours, labels = arm_lab, name = "Arm", guide = "none") +
    facet_wrap(~time, scales = "free_y", nrow = 1) +
    labs(x = "Proportion (%)", y = NULL, title = "Absolute level by arm") +
    theme_slide(13) + axis_theme
  scatter <- do.call(rbind, lapply(split(prim, paste(prim$time, prim$cell_type)), function(g) {
    e <- use$p_newton[use$time == g$time[[1L]] & use$cell_type == g$cell_type[[1L]] & use$arm == "early"]
    s <- use$p_newton[use$time == g$time[[1L]] & use$cell_type == g$cell_type[[1L]] & use$arm == "standard"]
    data.frame(time = g$time[[1L]], cell_type = g$cell_type[[1L]],
      measure = c("SD of the 9 pairwise differences", "Half-width of the 95% profile interval"),
      value = c(stats::sd(as.vector(outer(e, s, `-`))), (g$upper[[1L]] - g$lower[[1L]]) / 2),
      stringsAsFactors = FALSE)
  }))
  scatter$y <- y_of(scatter$cell_type, scatter$time)
  scatter$measure <- factor(scatter$measure, levels = c(
    "SD of the 9 pairwise differences", "Half-width of the 95% profile interval"))
  p_scatter <- ggplot(scatter, aes(100 * value, y, colour = measure)) +
    geom_segment(aes(x = 0, xend = 100 * value, yend = y), position = position_dodge(width = 0.6), linewidth = 0.8) +
    geom_point(position = position_dodge(width = 0.6), size = 2.4) +
    scale_y_discrete(labels = y_labels, drop = TRUE) +
    scale_x_continuous(breaks = function(lim) pretty(lim, n = 3),
      labels = function(x) formatC(x, format = "f", digits = 2)) +
    scale_colour_manual(values = c("#009E73", "#1d4e89"), name = NULL) +
    facet_wrap(~time, scales = "free_y", nrow = 1) +
    labs(x = "Percentage points", y = NULL,
      title = "Pairwise SD and profile half-width") +
    theme_slide(13) + axis_theme
  p_rep <- patchwork::wrap_plots(p_rain, p_mean, p_scatter, ncol = 3) +
    patchwork::plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
  save_figure(p_rep, "fig_ewnt_replicates", fig_dir, fig_dir, width = 14, height = 6.4,
    data = list(replicates = use, means = means, scatter = scatter))
}
