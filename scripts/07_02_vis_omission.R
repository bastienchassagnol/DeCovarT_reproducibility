# Rscript --no-save --no-restore scripts/07_02_vis_omission.R
#
# Figures of the reference-omission benchmark at 96 h (chapter 7,
# #sec-sens-misspec), from output/sensitivity/omission/ of
# scripts/07_02_stats_omission.R:
#   omission_error        RMSE and avoidable RMSE per scenario and method,
#                         against the lower bound (bootstrap over the three
#                         standard-Wnt bulks: 50, 90 and 95 % intervals)
#   omission_chords       where the removed mass goes (chord diagrams,
#                         circlize, one per method)
#   omission_closure      excess over the proportional closure E_kj
#   omission_distance     A_kj against the Mahalanobis and W2 distances,
#                         DeCovarT shrinkage and diagonal
#   omission_atlas        atlas flows, mapping only and Kantorovich coupling
#   omission_type_errors  signed error per type, scenario and method
#   omission_panel        RMSE with the re-selected and with the fixed
#                         panel of the full reference (panel arms)
#   omission_chords_mass  one PDF, one page per panel arm x removal step x
#                         Wnt arm: chords of the absolute mass shifts
#                         (pages as SVG in figures/omission_chords_mass/;
#                         the PNG copy is the caudal step, standard Wnt,
#                         fixed panel when it exists)
# The first six figures use the re-selected panel only.
# Outputs: output/sensitivity/omission/figures/*.{svg,pdf},
#   PNG copies in docs/images/sensitivity/.
#
# Chart review (roast-my-chart), deliberate exceptions:
#   chords   radial layout (#14): the question is a flow between the same
#            five types, and the circle keeps every source next to its
#            targets; same sector scale in every chord (circlize xmax).
#   closure  a diverging tile map instead of the planned waterfall: four
#            steps x eleven methods do not fit as waterfalls.
#   type errors  signed error only (fill); the Aitchison distance is in
#            metrics.csv, not mapped to size (one metric per channel);
#            labels at 45 degrees (#40): 25 columns share the width.
#   distance caudal step only: the other removed types hold < 6 % of the
#            mass and their A_kj is dominated by the re-selected panel.
#   chords   a method that gives a type no link loses its sector, so the
#            circle of that method is rescaled (circlize drops empty sectors).
#   mass chords  the split of each losing type over the gaining types in
#            proportion to their gains is a display convention (the mean
#            changes fix only the sector totals); stated on every page.

root <- here::here()
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggdist)
  library(patchwork)
})
source(file.path(root, "R", "02_00_utils.R"))
source(file.path(root, "R", "02_07_vis_pijuan_reference.R"))

in_dir <- file.path(root, "output", "sensitivity", "omission")
fig_dir <- file.path(in_dir, "figures")
png_dir <- file.path("docs", "images", "sensitivity")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
read <- function(name) {
  path <- file.path(in_dir, name)
  if (!file.exists(path) || file.size(path) < 10) return(NULL)
  utils::read.csv(path, stringsAsFactors = FALSE, fileEncoding = "UTF-8", check.names = FALSE)
}
# The first six figures: full reference and the re-selected panel arm.
reselected <- function(d) {
  if (is.null(d) || !"panel" %in% names(d)) return(d)
  d[d$panel %in% c("full", "re-selected"), , drop = FALSE]
}
pal <- pijuan_colours(file.path(root, "data", "dictionaries"))
type_col <- c(pal$colours, Unknown = "#9A9A9A")
short <- c("Somite differentiation front" = "SDF", "Ectopic pluripotency" = "Ect. pluri.",
  "Caudal mesoderm" = "Caudal meso.", "Pre-somitic mesoderm" = "PSM", Gut = "Gut", Unknown = "Unknown")
method_order <- c("DeCovarT shrinkage", "DeCovarT diagonal", "MEAD", "DeMixSC wNNLS", "ReDeconv",
  "DWLS", "RNA-Sieve", "BayesPrism", "CIBERSORT", "DICEPro (K + 1)", "LSEI")

# ---- Error against the removed mass ----
mb_all <- read("metrics_boot.csv")
mb <- reselected(mb_all)
if (!is.null(mb)) {
  sc <- unique(mb[c("scenario", "removed_mass", "lower_bound")])
  sc <- sc[!duplicated(sc$scenario), ]
  sc <- sc[order(sc$scenario == "- caudal mesoderm", sc$removed_mass), ]
  short_sc <- c("Full" = "Full", "- SDF" = "−SDF", "- SDF, ect. pluri." = "−SDF\n−ect.",
    "- SDF, ect. pluri., gut" = "−SDF −ect.\n−gut", "- caudal mesoderm" = "−caudal")
  lab <- sprintf("%s\n%.1f %%", short_sc[sc$scenario], 100 * sc$removed_mass)
  mb$scenario <- factor(mb$scenario, levels = sc$scenario, labels = lab)
  mb$method <- factor(mb$method, levels = intersect(method_order, mb$method))
  mb <- mb[mb$metric %in% c("rmse", "avoidable"), ]
  mb$metric <- factor(mb$metric, levels = c("rmse", "avoidable"),
    labels = c("RMSE", "Avoidable RMSE"))
  lb <- unique(mb[mb$method == "DeCovarT shrinkage", c("scenario", "lower_bound")])
  p1 <- ggplot(mb, aes(x = scenario, y = mean)) +
    # The bound per scenario as a tick: the caudal scenario is not on the cumulative path.
    geom_vline(xintercept = 4.5, colour = "grey75", linetype = "dotted") +
    geom_point(data = lb, aes(y = lower_bound), shape = 95, size = 9, colour = "grey45") +
    geom_pointinterval(aes(ymin = lower, ymax = upper, colour = metric, shape = metric),
      position = position_dodge(width = 0.5), interval_size_range = c(0.5, 1.6), point_size = 1.8) +
    scale_colour_manual(values = c(RMSE = "#1c2b24", "Avoidable RMSE" = "#c45c26"), name = NULL) +
    scale_shape_manual(values = c(RMSE = 16, "Avoidable RMSE" = 17), name = NULL) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    facet_wrap(~method, ncol = 4) +
    labs(x = NULL, y = "Error on the five 96 h types",
      title = "With re-selected panels, removing types that hold 0.6–5.8 % of the cells multiplies the error of DeCovarT and MEAD by up to six",
      subtitle = paste("Mean over the three standard-Wnt bulks with 50, 90 and 95 % bootstrap intervals;",
        "grey tick: smallest RMSE of an estimate that sums to one\nwithout the removed types;",
        "left of the dotted line, types removed cumulatively from the rarest")) +
    theme_slide() +
    theme(axis.text.x = element_text(size = 8, lineheight = 0.85))
  save_figure(p1, "omission_error", fig_dir, png_dir = png_dir, data = list(metrics = mb),
    width = 13, height = 9)
}

# ---- Chord diagrams: where the removed mass goes ----
sb <- reselected(read("spill_boot.csv"))
if (!is.null(sb)) {
  a <- sb[sb$quantity == "A" & sb$.width == 0.5, ]
  # Mean over the six bulks (both arms): weight each arm by its bulks.
  a <- stats::aggregate(cbind(m = mean * n, n = n) ~ step + method + cell_type, a, sum)
  a$value <- pmax(a$m / a$n, 0)
  a$from <- ifelse(a$step == "SDF", "Somite differentiation front", a$step)
  a <- a[a$value > 0, ]
  sectors <- intersect(names(short), unique(c(a$from, a$cell_type)))
  xmax <- vapply(sectors, function(s) {
    max(vapply(unique(a$method), function(m) {
      d <- a[a$method == m, ]
      sum(d$value[d$from == s]) + sum(d$value[d$cell_type == s])
    }, 0))
  }, 0)
  draw_chords <- function() {
    methods <- intersect(method_order, unique(a$method))
    graphics::par(mfrow = c(3, 4), mar = c(0.5, 0.5, 2, 0.5), family = "sans")
    for (m in methods) {
      d <- a[a$method == m, c("from", "cell_type", "value")]
      circlize::circos.clear()
      circlize::circos.par(start.degree = 90, gap.degree = 4)
      grid_col <- type_col[sectors]
      circlize::chordDiagram(d, grid.col = grid_col, order = sectors, xmax = xmax,
        directional = 1, direction.type = c("diffHeight", "arrows"),
        link.arr.type = "big.arrow", annotationTrack = "grid",
        preAllocateTracks = list(track.height = 0.12))
      circlize::circos.trackPlotRegion(track.index = 1, bg.border = NA, panel.fun = function(x, y) {
        s <- circlize::get.cell.meta.data("sector.index")
        circlize::circos.text(circlize::CELL_META$xcenter, circlize::CELL_META$ylim[1],
          short[[s]], facing = "bending.inside", adj = c(0.5, 0), cex = 0.75)
      })
      graphics::title(m, cex.main = 0.95, col.main = "#0e4d3a")
    }
    graphics::plot.new()
    graphics::text(0.5, 0.5, paste("Link width: mean A_kj over the six 96 h bulks,",
      "share of the removed type's mass that type j gains.",
      "Negative shares omitted; a step is missing",
      "when the previous reference gave the removed type < 1 %.", sep = "\n"), cex = 0.8)
    circlize::circos.clear()
  }
  for (dev in c("svg", "png")) {
    path <- if (dev == "svg") file.path(fig_dir, "omission_chords.svg") else
      file.path(png_dir, "omission_chords.png")
    if (dev == "svg") svglite::svglite(path, width = 12, height = 9.5, bg = "white") else
      ragg::agg_png(path, width = 12, height = 9.5, units = "in", res = 200, background = "white")
    draw_chords()
    grDevices::dev.off()
  }
  system2("inkscape", c(shQuote(file.path(fig_dir, "omission_chords.svg")), "--export-text-to-path",
    "--export-type=pdf", "-o", shQuote(file.path(fig_dir, "omission_chords.pdf"))),
    stdout = FALSE, stderr = FALSE)
}

# ---- Closure: excess over proportional redistribution ----
sp_all <- read("spill.csv")
sp <- reselected(sp_all)
if (!is.null(sp) && nrow(sp)) {
  e <- stats::aggregate(E ~ step + method + cell_type, sp, mean)
  e$step <- factor(paste("−", e$step), levels = paste("−", c("SDF", "Ectopic pluripotency", "Gut",
    "Caudal mesoderm")))
  e$method <- factor(e$method, levels = rev(intersect(method_order, e$method)))
  e$type <- short[e$cell_type]
  lim <- max(abs(e$E))
  p3 <- ggplot(e, aes(type, method, fill = E)) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = sprintf("%+.2f", E), colour = abs(E) > 0.6 * lim), size = 2.6) +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "#1c2b24"), guide = "none") +
    colorspace::scale_fill_continuous_diverging("Blue-Red 3", limits = c(-lim, lim),
      name = "E = A − A⁰") +
    facet_grid(. ~ step, scales = "free_x", space = "free_x") +
    labs(x = "Type that receives the mass", y = NULL,
      title = "Without caudal mesoderm, DeCovarT and MEAD give gut 0.3–0.5 more of the mass than proportional closure",
      subtitle = paste("Excess of the observed share A over the proportional closure A⁰ = q_j / (1 − q_k),",
        "mean over the six 96 h bulks;\nrows sum to 0; blank: the removed type had < 1 % before the step")) +
    theme_slide() +
    theme(panel.grid.major = element_blank(), legend.key.width = unit(1.6, "lines"),
      axis.text.x = element_text(angle = 45, hjust = 1))
  save_figure(p3, "omission_closure", fig_dir, png_dir = png_dir, data = list(excess = e),
    width = 12, height = 5.5)
}

# ---- Spill-over against the distance between types ----
dist <- read("type_distances.csv")
if (!is.null(sb) && !is.null(dist)) {
  # Caudal step only: the other removed types hold < 6 % of the mass, and
  # their A is dominated by the change of the re-selected panel.
  a <- sb[sb$quantity == "A" & sb$step == "Caudal mesoderm" &
    sb$method %in% c("DeCovarT shrinkage", "DeCovarT diagonal"), ]
  a$from <- ifelse(a$step == "SDF", "Somite differentiation front", a$step)
  a$covariance <- ifelse(a$method == "DeCovarT shrinkage", "shrinkage (lambda 0.5)", "diagonal")
  key <- function(x, y, cov) paste(pmin(x, y), pmax(x, y), cov)
  dist$key <- key(dist$type_1, dist$type_2, dist$covariance)
  a$key <- key(a$from, a$cell_type, a$covariance)
  long <- do.call(rbind, lapply(c("mahalanobis", "w2"), function(v) {
    data.frame(a, distance = dist[[v]][match(a$key, dist$key)],
      measure = c(mahalanobis = "Mahalanobis distance", w2 = "Gaussian W2 distance")[[v]])
  }))
  long$arm <- factor(long$arm, levels = c("standard", "early"), labels = c("standard Wnt", "early Wnt"))
  p4 <- ggplot(long, aes(distance, mean, colour = method, shape = arm)) +
    geom_hline(yintercept = 0, colour = "grey60") +
    geom_pointinterval(aes(ymin = lower, ymax = upper), interval_size_range = c(0.5, 1.6),
      point_size = 2, position = position_dodge(width = 0.04)) +
    geom_text(data = long[long$method == "DeCovarT shrinkage" & long$.width == 0.5, ],
      aes(label = short[cell_type]), colour = "grey30", size = 2.8, hjust = -0.35, show.legend = FALSE) +
    scale_x_log10() +
    scale_shape_manual(values = c(16, 17), name = NULL) +
    scale_colour_manual(values = c("DeCovarT shrinkage" = "#1d4e89", "DeCovarT diagonal" = "#c45c26"),
      name = NULL) +
    facet_grid(arm ~ measure, scales = "free_x") +
    labs(x = "Distance from caudal mesoderm to the receiving type (log scale)",
      y = "Share of the removed mass, A_kj",
      title = "Without caudal mesoderm, standard-Wnt mass goes to the nearest types: PSM, then gut",
      subtitle = paste("Removal of caudal mesoderm; each point is one receiving type (label: shrinkage);",
        "mean over the three bulks of an arm\nwith 50, 90 and 95 % bootstrap intervals; distances under the covariance of each method")) +
    theme_slide()
  save_figure(p4, "omission_distance", fig_dir, png_dir = png_dir, data = list(spill = long),
    width = 11, height = 7)
}

# ---- Atlas flows: mapping only and Kantorovich coupling ----
fl <- read("atlas_flows.csv")
if (!is.null(fl)) {
  f <- fl[fl$method == "DeCovarT shrinkage" & fl$arm == "standard", ]
  f <- stats::aggregate(mass ~ route + from + to, f, function(x) sum(x) / 3)
  f <- f[f$mass > 1e-3, ]
  classes <- names(sort(tapply(f$mass[f$route == "mapping"], f$from[f$route == "mapping"], sum),
    decreasing = TRUE))
  targets_map <- c(intersect(names(short), unique(f$to)), "Suppinger type of another time",
    "Absent from gastruloids")
  wrap <- function(x) vapply(strwrap(x, 24, simplify = FALSE), paste, "", collapse = "\n")
  alluvial <- function(route, targets, title, axis2) {
    d <- f[f$route == route, ]
    d$from <- factor(d$from, levels = classes)
    d$to <- factor(d$to, levels = intersect(targets, d$to))
    ggplot(d, aes(axis1 = from, axis2 = to, y = mass)) +
      ggalluvial::geom_alluvium(aes(fill = from), width = 0.3, alpha = 0.75, knot.pos = 0.4) +
      ggalluvial::geom_stratum(width = 0.3, fill = "grey95", colour = "grey40", linewidth = 0.3) +
      # Strata under 3.5 % stay unlabelled: their names would overlap.
      geom_text(stat = ggalluvial::StatStratum, size = 2.5, lineheight = 0.85,
        aes(label = ifelse(after_stat(prop) >= 0.035, wrap(after_stat(stratum)), ""))) +
      scale_x_discrete(limits = c("Atlas class", axis2), expand = c(0.15, 0.15)) +
      scale_y_continuous(labels = scales::percent) +
      scale_fill_manual(values = type_col, guide = "none") +
      labs(x = NULL, y = "Mass, mean of the three standard-Wnt bulks", title = title) +
      theme_slide() +
      theme(panel.grid = element_blank())
  }
  types_ot <- intersect(names(short), unique(f$to[f$route == "transport"]))
  p5 <- alluvial("mapping", targets_map, "Mapping only: atlas class to its namesake",
    "Mapped to") +
    alluvial("transport", types_ot, "Kantorovich coupling with the Suppinger estimate",
    "Suppinger type (96 h)") +
    plot_annotation(
      title = "Under the atlas reference a quarter of the mass sits in neural ectoderm; the coupling returns it to pre-somitic mesoderm",
      subtitle = paste("DeCovarT shrinkage, ps2024 all classes against the Suppinger reference (96 h);",
        "right: cost 0 along the mapping, else 1 − correlation of mean log profiles; the coupling is a model"),
      theme = theme_slide())
  save_figure(p5, "omission_atlas", fig_dir, png_dir = png_dir, data = list(flows = f),
    width = 14, height = 8)
}

# ---- Signed error per type ----
te <- reselected(read("type_errors.csv"))
if (!is.null(te)) {
  m <- stats::aggregate(error ~ scenario + method + cell_type + removed, te, mean)
  m$method <- factor(m$method, levels = rev(intersect(method_order, m$method)))
  m$type <- factor(short[m$cell_type], levels = short[c("Pre-somitic mesoderm", "Caudal mesoderm",
    "Gut", "Ectopic pluripotency", "Somite differentiation front")])
  sc <- c("Full", "- SDF", "- SDF, ect. pluri.", "- SDF, ect. pluri., gut", "- caudal mesoderm")
  m$scenario <- factor(m$scenario, levels = intersect(sc, m$scenario))
  lim <- max(abs(m$error))
  p6 <- ggplot(m, aes(type, method)) +
    geom_point(aes(fill = error, shape = removed), size = 3.4, colour = "grey30", stroke = 0.3) +
    scale_shape_manual(values = c(`FALSE` = 21, `TRUE` = 22),
      labels = c(`FALSE` = "in the reference", `TRUE` = "removed"), name = NULL) +
    guides(shape = guide_legend(override.aes = list(fill = "grey80"))) +
    colorspace::scale_fill_continuous_diverging("Blue-Red 3", limits = c(-lim, lim),
      name = "estimate −\ntruth") +
    facet_grid(. ~ scenario) +
    labs(x = NULL, y = NULL,
      title = "With re-selected panels, mass moves from PSM to caudal mesoderm without the rare types, and to PSM and gut without caudal mesoderm",
      subtitle = "Signed error per type, mean of the three standard-Wnt bulks") +
    theme_slide() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_figure(p6, "omission_type_errors", fig_dir, png_dir = png_dir, data = list(errors = m),
    width = 13, height = 5.5)
}
# ---- Panel arms: re-selected against fixed panel ----
if (!is.null(mb_all) && "fixed" %in% mb_all$panel) {
  d <- mb_all[mb_all$metric == "rmse", ]
  full <- d[d$panel == "full", ]
  d <- rbind(d[d$panel != "full", ], transform(full, panel = "re-selected"),
    transform(full, panel = "fixed"))
  sc <- c("Full", "- SDF", "- SDF, ect. pluri.", "- SDF, ect. pluri., gut", "- caudal mesoderm")
  short_sc <- c("Full", "−SDF", "−SDF\n−ect.", "−SDF −ect.\n−gut", "−caudal")
  d$scenario <- factor(d$scenario, levels = sc, labels = short_sc)
  d$method <- factor(d$method, levels = intersect(method_order, d$method))
  d$panel <- factor(d$panel, levels = c("re-selected", "fixed"),
    labels = c("panel re-selected on the reduced reference", "panel of the full reference (5,893 genes)"))
  lb <- unique(d[d$method == "DeCovarT shrinkage", c("scenario", "lower_bound")])
  p7 <- ggplot(d, aes(x = scenario, y = mean)) +
    geom_vline(xintercept = 4.5, colour = "grey75", linetype = "dotted") +
    geom_point(data = lb, aes(y = lower_bound), shape = 95, size = 9, colour = "grey45") +
    geom_pointinterval(aes(ymin = lower, ymax = upper, colour = panel, shape = panel),
      position = position_dodge(width = 0.5), interval_size_range = c(0.5, 1.6), point_size = 1.8) +
    scale_colour_manual(values = c("#1d4e89", "#c45c26"), name = NULL) +
    scale_shape_manual(values = c(16, 17), name = NULL) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    facet_wrap(~method, ncol = 4) +
    labs(x = NULL, y = "RMSE on the five 96 h types",
      title = "With the panel of the full reference, DeCovarT shrinkage stays at 0.04–0.05 without the rare types; MEAD still triples",
      subtitle = paste("Mean over the three standard-Wnt bulks with 50, 90 and 95 % bootstrap intervals;",
        "grey tick: lower bound; the full reference is the same in both arms")) +
    theme_slide() +
    theme(axis.text.x = element_text(size = 8, lineheight = 0.85), legend.position = "bottom")
  save_figure(p7, "omission_panel", fig_dir, png_dir = png_dir, data = list(metrics = d),
    width = 13, height = 9.5)
}

# ---- Chords of the absolute mass shifts: one PDF, all pages ----
if (!is.null(sp_all) && nrow(sp_all)) {
  long_name <- c(SDF = "Somite differentiation front")
  # Mean change of each type over the bulks of a Wnt arm; the removed type
  # loses its whole previous mass. Losers are split over gainers in
  # proportion to the gains.
  dm <- stats::aggregate(cbind(delta, q_removed) ~ panel + step + arm + method + cell_type,
    sp_all, mean)
  mass <- do.call(rbind, lapply(split(dm, list(dm$panel, dm$step, dm$arm, dm$method), drop = TRUE),
    function(x) {
      removed <- if (x$step[1] %in% names(long_name)) long_name[[x$step[1]]] else x$step[1]
      change <- c(stats::setNames(x$delta, x$cell_type), stats::setNames(-x$q_removed[1], removed))
      gain <- pmax(change, 0)
      loss <- pmax(-change, 0)
      stopifnot(abs(sum(change)) < 1e-8)
      if (sum(gain) <= 0) return(NULL)
      f <- outer(loss, gain) / sum(gain)
      data.frame(panel = x$panel[1], step = x$step[1], arm = x$arm[1], method = x$method[1],
        from = rep(names(loss), length(gain)), to = rep(names(gain), each = length(loss)),
        value = as.vector(f), stringsAsFactors = FALSE)
    }))
  mass <- mass[mass$value >= 1e-3, ]
  utils::write.csv(mass, file.path(in_dir, "chords_mass.csv"), row.names = FALSE,
    fileEncoding = "UTF-8")
  sectors <- intersect(names(short), unique(c(mass$from, mass$to)))
  page_key <- paste(mass$panel, mass$step, mass$arm, mass$method)
  xmax <- vapply(sectors, function(s) {
    max(tapply(mass$value * (mass$from == s) + mass$value * (mass$to == s), page_key, sum))
  }, 0)
  pages <- expand.grid(arm = c("standard", "early"),
    step = c("SDF", "Ectopic pluripotency", "Gut", "Caudal mesoderm"),
    panel = intersect(c("re-selected", "fixed"), unique(mass$panel)), stringsAsFactors = FALSE)
  panel_text <- c("re-selected" = "panel re-selected on the reduced reference",
    fixed = "panel of the full reference (5,893 genes)")
  draw_page <- function(pg) {
    d0 <- mass[mass$panel == pg$panel & mass$step == pg$step & mass$arm == pg$arm, ]
    graphics::par(mfrow = c(3, 4), mar = c(0.5, 0.5, 2.6, 0.5), oma = c(0, 0, 3, 0), family = "sans")
    for (m in intersect(method_order, unique(d0$method))) {
      d <- d0[d0$method == m, c("from", "to", "value")]
      circlize::circos.clear()
      circlize::circos.par(start.degree = 90, gap.degree = 4)
      sec <- intersect(sectors, unique(c(d$from, d$to)))
      circlize::chordDiagram(d, grid.col = type_col[sec], order = sec, xmax = xmax[sec],
        directional = 1, direction.type = c("diffHeight", "arrows"),
        link.arr.type = "big.arrow", annotationTrack = "grid",
        preAllocateTracks = list(track.height = 0.12))
      circlize::circos.trackPlotRegion(track.index = 1, bg.border = NA, panel.fun = function(x, y) {
        s <- circlize::get.cell.meta.data("sector.index")
        circlize::circos.text(circlize::CELL_META$xcenter, circlize::CELL_META$ylim[1],
          short[[s]], facing = "bending.inside", adj = c(0.5, 0), cex = 0.75)
      })
      graphics::title(sprintf("%s\nmass moved: %.3f", m, sum(d$value)), cex.main = 0.9,
        col.main = "#0e4d3a")
    }
    graphics::plot.new()
    graphics::text(0.5, 0.5, paste(
      "Link width: mean change of the estimated",
      "proportion over the three bulks of the arm",
      "(share of the bulk). Each type that loses mass",
      "(the removed type, or a type whose estimate drops)",
      "is split over the types that gain mass in",
      "proportion to their gains: a display convention.",
      "Links < 0.1 % omitted; same sector scale on",
      "every page; a type with no link loses its sector.", sep = "\n"), cex = 0.75)
    graphics::mtext(sprintf("Without %s: %s, %s-Wnt bulks (96 h)",
      tolower(if (pg$step == "SDF") "the somite differentiation front" else pg$step),
      panel_text[[pg$panel]], pg$arm), outer = TRUE, cex = 1.05, font = 2, col = "#1c2b24")
    circlize::circos.clear()
  }
  page_dir <- file.path(fig_dir, "omission_chords_mass")
  dir.create(page_dir, showWarnings = FALSE)
  unlink(list.files(page_dir, full.names = TRUE))
  pdfs <- character()
  for (i in seq_len(nrow(pages))) {
    svg <- file.path(page_dir, sprintf("page_%02d.svg", i))
    svglite::svglite(svg, width = 12, height = 9.8, bg = "white")
    draw_page(pages[i, ])
    grDevices::dev.off()
    pdf <- sub("\\.svg$", ".pdf", svg)
    system2("inkscape", c(shQuote(svg), "--export-text-to-path", "--export-type=pdf", "-o", shQuote(pdf)),
      stdout = FALSE, stderr = FALSE)
    pdfs <- c(pdfs, pdf)
  }
  stopifnot(all(file.exists(pdfs)))
  system2("pdfunite", c(shQuote(pdfs), shQuote(file.path(fig_dir, "omission_chords_mass.pdf"))))
  unlink(pdfs)
  # Copy beside the PNGs so that the book can link to it.
  file.copy(file.path(fig_dir, "omission_chords_mass.pdf"), png_dir, overwrite = TRUE)
  show <- which(pages$step == "Caudal mesoderm" & pages$arm == "standard")
  show <- show[length(show)]
  ragg::agg_png(file.path(png_dir, "omission_chords_mass.png"), width = 12, height = 9.8,
    units = "in", res = 200, background = "white")
  draw_page(pages[show, ])
  grDevices::dev.off()
}
print(sessionInfo())
