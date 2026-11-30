# Figures of the Pijuan-Sala references (scripts/02_07_vis_pijuan_reference.R):
# compositions against Suppinger, kinship trees of the atlas labels, and
# projections of the single-cell references side by side.

#' Colours and lineages of the Suppinger types and the spill-over classes.
#'
#' @param dict_dir `data/dictionaries/`.
#' @return A list with `colours` (named by class) and `lineages` (factor
#'   named by class, levels in display order).
pijuan_colours <- function(dict_dir) {
  sup <- utils::read.csv(
    file.path(dict_dir, "suppinger_celltype_colours.csv"),
    stringsAsFactors = FALSE,
    fileEncoding = "UTF-8"
  )
  spill <- utils::read.csv(
    file.path(dict_dir, "pijuan_sala_class_colours.csv"),
    stringsAsFactors = FALSE,
    fileEncoding = "UTF-8"
  )
  tab <- rbind(
    data.frame(
      class = sup$celltypeannotation,
      lineage = sup$lineage,
      colour = sup$colour
    ),
    data.frame(
      class = spill$class,
      lineage = spill$lineage,
      colour = spill$colour
    ),
    data.frame(class = "Other", lineage = "Other", colour = "#D9D9D9")
  )
  lineage_order <- c(
    "Pluripotency",
    "Epiblast and streak",
    "Mesoderm",
    "Endoderm",
    "Neuromesodermal",
    "Ectoderm",
    "Extra-embryonic",
    "Germline",
    "Artefact",
    "Other"
  )
  tab <- tab[order(match(tab$lineage, lineage_order)), , drop = FALSE]
  list(
    colours = stats::setNames(tab$colour, tab$class),
    lineages = stats::setNames(
      factor(tab$lineage, levels = lineage_order),
      tab$class
    )
  )
}

#' Dark or light text for labels drawn on a fill (relative luminance).
#'
#' @param fill Hex colours.
#' @return `"white"` on dark fills, the house dark green otherwise.
text_on <- function(fill) {
  rgb <- grDevices::col2rgb(fill) / 255
  lum <- colSums(c(0.2126, 0.7152, 0.0722) * rgb)
  ifelse(lum < 0.4, "white", "#1c2b24")
}

#' Reference colours, shared by every figure that compares the references.
reference_colours <- function() {
  c(Suppinger = "#3d4a42", ps2019 = "#E69F00", ps2024 = "#0072B2")
}

#' Share of each class per reference and time, against Suppinger.
#'
#' Grouped horizontal bars rather than stacked ones: each class keeps its
#' own baseline (stacked bars are hard to read, Holtz caveat #57).
#'
#' @param d Data frame with `reference`, `time`, `class`, `share`.
#' @param classes Class order (top to bottom).
#' @return A ggplot.
plot_composition_bars <- function(d, classes) {
  d$class <- factor(d$class, levels = rev(classes))
  d$reference <- factor(d$reference, levels = names(reference_colours()))
  ggplot2::ggplot(d, ggplot2::aes(share, class, fill = reference)) +
    ggplot2::geom_col(
      position = ggplot2::position_dodge(width = 0.8, preserve = "single"),
      width = 0.75
    ) +
    ggplot2::facet_wrap(~time, nrow = 1L) +
    ggplot2::scale_x_continuous(
      labels = function(x) paste0(round(100 * x), " %"),
      limits = c(0, 1),
      breaks = c(0, 0.25, 0.5, 0.75, 1),
      expand = ggplot2::expansion(mult = c(0, 0.02))
    ) +
    ggplot2::scale_fill_manual(values = reference_colours(), drop = FALSE) +
    ggplot2::scale_y_discrete(labels = coloured_axis_labels("y")$labels) +
    ggplot2::labs(x = "Share of the cells of the slot", y = NULL, fill = NULL) +
    theme_slide() +
    coloured_axis_labels("y")$theme +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
}

#' Alluvial plot of the compositions across the three bulk times.
#'
#' Ribbons join the same class across times: they show how its share
#' changes, not transitions between classes (cells are not followed).
#' Strata keep the lineage order in every facet; classes under
#' `min_share` at every time of a reference are merged into "Other";
#' strata of at least `label_share` carry a direct label.
#'
#' @param d Data frame with `reference`, `time`, `class`, `share`.
#' @param pal Output of [pijuan_colours()].
#' @param min_share,label_share Thresholds. Defaults `0.02`, `0.05`;
#'   `min_share = 0` keeps every class.
#' @param nrow,scales Passed to `facet_wrap()` (`scales = "free_x"` when
#'   the facets have their own time points).
#' @return A ggplot.
plot_composition_alluvial <- function(
  d,
  pal,
  min_share = 0.02,
  label_share = 0.05,
  nrow = 1L,
  scales = "fixed"
) {
  keep <- stats::ave(d$share, d$reference, d$class, FUN = max) >= min_share
  d$class[!keep] <- "Other"
  d <- stats::aggregate(
    share ~ reference + facet + time + class,
    data = d,
    FUN = sum
  )
  classes <- names(pal$colours)[names(pal$colours) %in% d$class]
  d$class <- factor(d$class, levels = classes)
  d$label <- ifelse(
    d$share >= label_share,
    vapply(as.character(d$class), function(x) paste(strwrap(x, 16), collapse = "\n"), ""),
    ""
  )
  ggplot2::ggplot(
    d,
    ggplot2::aes(
      x = time,
      stratum = class,
      alluvium = class,
      y = share,
      fill = class
    )
  ) +
    ggalluvial::geom_alluvium(
      alpha = 0.55,
      curve_type = "sine",
      linewidth = 0.2
    ) +
    ggalluvial::geom_stratum(
      alpha = 0.9,
      colour = "white",
      linewidth = 0.3,
      width = 0.42
    ) +
    ggplot2::geom_text(
      stat = ggalluvial::StatStratum,
      ggplot2::aes(label = label, colour = text_on(pal$colours[as.character(class)])),
      size = 2.5,
      lineheight = 0.85
    ) +
    ggplot2::scale_colour_identity() +
    ggplot2::facet_wrap(~facet, nrow = nrow, scales = scales) +
    ggplot2::scale_y_continuous(
      labels = function(x) paste0(round(100 * x), " %"),
      expand = c(0, 0)
    ) +
    celltype_scale(
      pal$colours,
      pal$lineages,
      classes,
      aesthetics = "fill",
      numbered = FALSE
    ) +
    ggplot2::labs(x = NULL, y = "Share of the cells of the slot", fill = NULL) +
    theme_slide() +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_blank()) +
    class_legend(pal, "fill", ncol = 1L)
}

#' Class legend grouped by lineage, wrapped over `ncol` columns.
#'
#' @param pal Output of [pijuan_colours()].
#' @param aesthetics `"colour"` or `"fill"`.
#' @param ncol Columns of the legend.
#' @return A `guides()` call.
class_legend <- function(pal, aesthetics = "colour", ncol = 1L) {
  guide <- legendry::guide_legend_group(
    key = legendry::key_group_lut(
      members = names(pal$lineages),
      group = as.character(pal$lineages)
    ),
    ncol = ncol,
    override.aes = list(size = 2.5, alpha = 1)
  )
  # A grouped legend at the bottom is one row of groups, wider than the
  # page: it goes to the right, groups stacked.
  list(
    do.call(ggplot2::guides, stats::setNames(list(guide), aesthetics)),
    ggplot2::theme(legend.position = "right")
  )
}

#' Kinship tree of the atlas labels: lineage, Suppinger-level class, label.
#'
#' @param map Rows of `pijuan_sala_celltype_map.csv` of one atlas.
#' @param present Labels present in the stage windows (others are greyed).
#' @param pal Output of [pijuan_colours()].
#' @param title Panel title.
#' @return A ggplot (ggraph dendrogram).
plot_kinship_tree <- function(map, present, pal, title) {
  map$class <- ifelse(
    is.na(map$suppinger_type),
    map$spillover_class,
    map$suppinger_type
  )
  lin_order <- levels(pal$lineages)
  map <- map[
    order(
      match(map$lineage, lin_order),
      match(map$class, names(pal$colours)),
      map$celltype_atlas
    ),
    ,
    drop = FALSE
  ]
  leaf <- paste0("leaf:", map$celltype_atlas)
  cls <- paste0("class:", map$class)
  lin <- paste0("lineage:", map$lineage)
  edges <- unique(rbind(
    data.frame(from = "root", to = unique(lin)),
    unique(data.frame(from = lin, to = cls)),
    data.frame(from = cls, to = leaf)
  ))
  nodes <- data.frame(name = unique(c("root", edges$to)))
  nodes$kind <- sub(":.*$", "", nodes$name)
  nodes$label <- sub("^[a-z]+:", "", nodes$name)
  nodes$class <- ifelse(
    nodes$kind == "leaf",
    map$class[match(nodes$label, map$celltype_atlas)],
    ifelse(nodes$kind == "class", nodes$label, NA)
  )
  nodes$aggregated <- ifelse(
    nodes$kind == "leaf",
    !is.na(map$suppinger_type[match(nodes$label, map$celltype_atlas)]),
    NA
  )
  nodes$in_window <- nodes$kind != "leaf" | nodes$label %in% present
  graph <- tidygraph::tbl_graph(nodes = nodes, edges = edges)
  ggraph::ggraph(graph, layout = "dendrogram") +
    ggraph::geom_edge_elbow(colour = "#9a9a9a", width = 0.3) +
    ggraph::geom_node_point(
      ggplot2::aes(filter = kind == "class", colour = class),
      size = 2.4
    ) +
    ggraph::geom_node_text(
      ggplot2::aes(
        filter = kind == "leaf",
        label = label,
        colour = class,
        alpha = in_window,
        fontface = ifelse(aggregated, "bold", "plain")
      ),
      hjust = 0,
      nudge_y = 0.05,
      size = 2.6
    ) +
    ggraph::geom_node_label(
      ggplot2::aes(filter = kind == "lineage", label = label),
      size = 2.6,
      label.size = 0.15,
      fill = "white",
      colour = "#1c2b24"
    ) +
    ggplot2::scale_colour_manual(values = pal$colours, guide = "none") +
    ggplot2::scale_alpha_manual(
      values = c(`TRUE` = 1, `FALSE` = 0.35),
      guide = "none"
    ) +
    ggplot2::coord_flip(clip = "off") +
    ggplot2::scale_y_reverse(
      expand = ggplot2::expansion(mult = c(0.02, 0.75))
    ) +
    ggplot2::labs(title = title) +
    ggplot2::theme_void(base_family = theme_slide()$text$family) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", colour = "#0e4d3a"),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA)
    )
}

#' Expression tree of the atlas labels from their pseudo-bulk profiles.
#'
#' log2(CPM + 1) of the summed counts of each label over the three stage
#' windows, the `n_genes` genes of largest variance across labels,
#' 1 - Pearson distance, average linkage.
#'
#' @param pseudo `pseudobulk_<atlas>.rds`.
#' @param map Rows of the map of that atlas.
#' @param keep_genes Ensembl ids eligible (one-to-one with the bulk).
#' @param pal Output of [pijuan_colours()].
#' @param min_cells Labels with fewer window cells are left out.
#' @param n_genes Number of genes of largest variance.
#' @param title Panel title.
#' @return A list with `plot` (ggtree) and `data` (tip table, settings).
plot_expression_tree <- function(
  pseudo,
  map,
  keep_genes,
  pal,
  min_cells = 20L,
  n_genes = 2000L,
  title = NULL
) {
  by_label <- t(rowsum(t(as.matrix(pseudo$counts)), pseudo$label))
  cells <- tapply(pseudo$cells, pseudo$label, sum)
  by_label <- by_label[
    rownames(by_label) %in% keep_genes,
    cells[colnames(by_label)] >= min_cells,
    drop = FALSE
  ]
  cpm <- log2(sweep(by_label, 2L, colSums(by_label), "/") * 1e6 + 1)
  top <- order(apply(cpm, 1L, stats::var), decreasing = TRUE)[seq_len(min(
    n_genes,
    nrow(cpm)
  ))]
  hc <- stats::hclust(
    stats::as.dist(1 - stats::cor(cpm[top, , drop = FALSE])),
    method = "average"
  )
  tips <- data.frame(label = hc$labels)
  row <- match(tips$label, map$celltype_atlas)
  tips$class <- ifelse(
    is.na(map$suppinger_type[row]),
    map$spillover_class[row],
    map$suppinger_type[row]
  )
  tips$aggregated <- !is.na(map$suppinger_type[row])
  tips$cells <- as.integer(cells[tips$label])
  tree <- ape::as.phylo(hc)
  p <- ggtree::`%<+%`(
    ggtree::ggtree(tree, colour = "#7a7a7a", linewidth = 0.3),
    tips
  ) +
    ggtree::geom_tiplab(
      ggplot2::aes(
        colour = class,
        fontface = ifelse(aggregated, "bold", "plain")
      ),
      size = 2.6,
      offset = 0.005
    ) +
    ggplot2::scale_colour_manual(values = pal$colours, guide = "none") +
    ggplot2::scale_x_continuous(
      expand = ggplot2::expansion(mult = c(0.02, 0.95))
    ) +
    ggplot2::labs(title = title) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", colour = "#0e4d3a"),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA)
    )
  list(
    plot = p,
    data = list(
      tips = tips,
      merge = hc$merge,
      height = hc$height,
      order = hc$order,
      settings = list(
        min_cells = min_cells,
        n_genes = length(top),
        distance = "1 - Pearson",
        linkage = "average"
      )
    )
  )
}

#' PCA and UMAP of one slot, truncated.
#'
#' As [project_slot()] without the sPLS-DA, and with the first `n_pcs`
#' components from `irlba::prcomp_irlba()` (a full `prcomp()` of a
#' 10,000 x 10,000 matrix takes minutes per slot).
#'
#' @inheritParams project_slot
#' @return A list with `scores` (`pc1`, `pc2`, `umap1`, `umap2`,
#'   `cell_type`), `pca_explained` (percent of the total variance) and
#'   `n_genes`.
project_slot_light <- function(x, cell_type, n_pcs = 30L, n_neighbors = 30L,
                               min_dist = 0.3, seed = 20261119L) {
  gene_sd <- apply(x, 2L, stats::sd)
  x <- x[, is.finite(gene_sd) & gene_sd > 0, drop = FALSE]
  pc <- irlba::prcomp_irlba(x, n = n_pcs, center = TRUE, scale. = FALSE)
  total <- sum(gene_sd[is.finite(gene_sd) & gene_sd > 0]^2)
  um <- withr::with_seed(
    seed,
    uwot::umap(pc$x, n_neighbors = n_neighbors, min_dist = min_dist, n_threads = 1L)
  )
  list(
    scores = data.frame(
      pc1 = pc$x[, 1L],
      pc2 = pc$x[, 2L],
      umap1 = um[, 1L],
      umap2 = um[, 2L],
      cell_type = as.character(cell_type),
      stringsAsFactors = FALSE
    ),
    pca_explained = 100 * pc$sdev[1:2]^2 / total,
    n_genes = ncol(x)
  )
}


#' Mosaic (Marimekko) of the compositions of the matched slots.
#'
#' Column width is proportional to the number of cells of the slot (raw
#' counts), tile height to the share of the class (relative composition),
#' so one figure shows both. One row per reference; drawn with
#' `geom_rect()` (no `ggmosaic`).
#'
#' @param d Data frame with `reference`, `slot` (factor, display order),
#'   `class`, `cells`.
#' @param pal Output of [pijuan_colours()].
#' @param label_share Tiles with at least this share carry "n (p %)".
#' @param gap Gap between columns, as a fraction of the largest total.
#' @return A ggplot.
plot_composition_mosaic <- function(d, pal, label_share = 0.05, gap = 0.02) {
  d <- stats::aggregate(cells ~ reference + slot + class, data = d, FUN = sum)
  classes <- names(pal$colours)[names(pal$colours) %in% d$class]
  d$class <- factor(d$class, levels = classes)
  d <- d[order(d$reference, d$slot, d$class), , drop = FALSE]
  tot <- stats::aggregate(cells ~ reference + slot, data = d, FUN = sum)
  tot <- tot[order(tot$reference, tot$slot), , drop = FALSE]
  g <- gap * max(tot$cells)
  tot$xmin <- stats::ave(
    tot$cells,
    tot$reference,
    FUN = function(x) c(0, cumsum(x)[-length(x)])
  ) +
    g * (stats::ave(tot$cells, tot$reference, FUN = seq_along) - 1)
  tot$xmax <- tot$xmin + tot$cells
  key <- paste(d$reference, d$slot)
  tkey <- paste(tot$reference, tot$slot)
  d$xmin <- tot$xmin[match(key, tkey)]
  d$xmax <- tot$xmax[match(key, tkey)]
  d$share <- d$cells / tot$cells[match(key, tkey)]
  d$ymax <- stats::ave(d$share, key, FUN = cumsum)
  d$ymin <- d$ymax - d$share
  d$label <- ifelse(
    d$share >= label_share,
    paste0(format(d$cells, big.mark = ","), "\n(", round(100 * d$share), " %)"),
    ""
  )
  tot$label <- paste0(tot$slot, "\nn = ", format(tot$cells, big.mark = ","))
  ggplot2::ggplot(d) +
    ggplot2::geom_rect(
      ggplot2::aes(
        xmin = xmin,
        xmax = xmax,
        ymin = ymin,
        ymax = ymax,
        fill = class
      ),
      colour = "white",
      linewidth = 0.25
    ) +
    ggplot2::geom_text(
      ggplot2::aes(
        (xmin + xmax) / 2,
        (ymin + ymax) / 2,
        label = label,
        colour = text_on(pal$colours[as.character(class)])
      ),
      size = 2.3,
      lineheight = 0.85
    ) +
    ggplot2::scale_colour_identity() +
    ggplot2::geom_text(
      data = tot,
      ggplot2::aes((xmin + xmax) / 2, 1.02, label = label),
      vjust = 0,
      size = 3,
      lineheight = 0.9,
      colour = "#1c2b24"
    ) +
    ggplot2::facet_wrap(~reference, ncol = 1L, scales = "free_x") +
    ggplot2::scale_x_continuous(breaks = NULL, expand = c(0.01, 0)) +
    ggplot2::scale_y_continuous(
      labels = function(x) paste0(round(100 * x), " %"),
      breaks = seq(0, 1, 0.25),
      expand = ggplot2::expansion(mult = c(0, 0.16))
    ) +
    celltype_scale(
      pal$colours,
      pal$lineages,
      classes,
      aesthetics = "fill",
      numbered = FALSE
    ) +
    ggplot2::labs(
      x = "Column width: cells of the slot",
      y = "Share of the cells of the slot",
      fill = NULL
    ) +
    theme_slide() +
    ggplot2::theme(panel.grid = ggplot2::element_blank()) +
    class_legend(pal, "fill", ncol = 1L)
}

#' Kinship of the classes as a metro map (after Qiu et al. 2022, Fig. 5d).
#'
#' Stations are classes placed by hand in developmental order
#' (`pijuan_sala_metro_stations.csv`); lines are the curated edges of
#' `pijuan_sala_class_edges.csv`, coloured by the lineage of the station
#' they reach, dashed when putative. Filled stations: Suppinger types with
#' an atlas counterpart; white with a coloured ring: gastruloid-only
#' states; grey ring: embryo-only classes (spill-over, dropped from the
#' knowledge references). Each label gives the first time with at least
#' `min_cells` cells (ps2024 stage | Suppinger hours).
#'
#' @param stations,edges The two dictionaries.
#' @param first Data frame `class`, `first_atlas`, `first_suppinger`.
#' @param pal Output of [pijuan_colours()].
#' @return A ggplot.
plot_kinship_metro <- function(stations, edges, first, pal) {
  lin <- as.character(pal$lineages[stations$class])
  lineage_col <- c(
    Pluripotency = "#8C0062",
    "Epiblast and streak" = "#845500",
    Mesoderm = "#2E8B57",
    Endoderm = "#004D92",
    Neuromesodermal = "#A55431",
    Ectoderm = "#4B8AB1",
    "Extra-embryonic" = "#B8A100",
    Germline = "#4D4D4D"
  )
  st <- stations
  st$colour <- unname(pal$colours[st$class])
  pos <- function(cl, v) st[[v]][match(cl, st$class)]
  stopifnot(
    all(edges$from %in% st$class),
    all(edges$to %in% st$class),
    !anyNA(st$colour)
  )
  # Metro geometry: a straight diagonal from the origin to just before the
  # target, then flat; branches to different heights fan out instead of
  # sharing a first segment.
  seg <- do.call(
    rbind,
    lapply(seq_len(nrow(edges)), function(i) {
      x0 <- pos(edges$from[i], "x")
      y0 <- pos(edges$from[i], "y")
      x1 <- pos(edges$to[i], "x")
      y1 <- pos(edges$to[i], "y")
      dx <- if (y1 == y0) x1 - x0 else max(x1 - x0 - 0.12, (x1 - x0) / 2)
      data.frame(
        edge = i,
        x = c(x0, x0 + dx, x1),
        y = c(y0, y1, y1),
        lineage = as.character(pal$lineages[edges$to[i]]),
        putative = edges$kind[i] == "putative"
      )
    })
  )
  first_lab <- function(cl) {
    f <- first[match(cl, first$class), ]
    paste(
      ifelse(is.na(f$first_atlas), "-", f$first_atlas),
      "|",
      ifelse(is.na(f$first_suppinger), "-", f$first_suppinger)
    )
  }
  st$label <- paste0(
    vapply(st$class, function(x) paste(strwrap(x, 18), collapse = "\n"), ""),
    "\n",
    first_lab(st$class)
  )
  # Label placement from the `label_pos` column of the stations table
  # (above, below, left, above-left, below-left), set by hand to keep
  # labels off the lines.
  lp <- st$label_pos
  left <- grepl("left", lp)
  st$lx <- ifelse(left, st$x - 0.05, st$x)
  st$ly <- ifelse(
    grepl("below", lp),
    st$y - 0.22,
    ifelse(lp == "left", st$y, st$y + 0.22)
  )
  st$hj <- ifelse(left, 1, 0.5)
  st$vj <- ifelse(grepl("below", lp), 1, ifelse(lp == "left", 0.5, 0))
  st$fill <- ifelse(st$origin == "matched", st$colour, "white")
  st$ring <- ifelse(st$origin == "embryo only", "#9a9a9a", st$colour)
  ggplot2::ggplot() +
    ggplot2::geom_path(
      data = seg,
      ggplot2::aes(x, y, group = edge, colour = lineage, linetype = putative),
      linewidth = 2.2,
      lineend = "round",
      linejoin = "round"
    ) +
    ggplot2::geom_point(
      data = st,
      ggplot2::aes(x, y),
      shape = 21,
      size = 5.5,
      stroke = 1.6,
      fill = st$fill,
      colour = st$ring
    ) +
    ggplot2::geom_text(
      data = st,
      ggplot2::aes(lx, ly, label = label, hjust = hj, vjust = vj),
      size = 2.4,
      lineheight = 0.85,
      colour = ifelse(st$origin == "embryo only", "#6b6b6b", "#1c2b24")
    ) +
    ggplot2::scale_colour_manual(values = lineage_col, name = "Lineage") +
    ggplot2::scale_linetype_manual(
      values = c(`FALSE` = "solid", `TRUE` = "22"),
      guide = "none"
    ) +
    ggplot2::scale_x_continuous(
      breaks = NULL,
      expand = ggplot2::expansion(add = 0.25)
    ) +
    ggplot2::scale_y_continuous(
      breaks = NULL,
      expand = ggplot2::expansion(add = c(0.4, 0.9))
    ) +
    ggplot2::labs(x = "Developmental order (left to right)", y = NULL) +
    theme_slide() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      legend.position = "bottom"
    )
}
