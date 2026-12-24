#' Default to the second argument when the first is empty.
#'
#' @param x Primary value.
#' @param y Fallback used when `x` is `NULL`, has length zero, or is
#'   all `NA`.
#' @return `x` when it is usable, otherwise `y`.
`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0L || all(is.na(x))) y else x
}

#' Stop unless the OpenBLAS kernel gives correct factorisations.
#'
#' On this workstation (Ubuntu 22.04, OpenBLAS 0.3.20, AVX-512 CPU) the
#' default kernel returns wrong `chol()`, `solve()` and `eigen()` results
#' without an error; `OPENBLAS_CORETYPE=Haswell` is correct
#' (`DeCovarT/scripts/failed_reports/openblas_launchpad_comment.md`). The
#' variable is read when the library is loaded, so it must be set in the
#' shell that starts R. The check is the test of that report: the
#' Cholesky factor and the eigen-decomposition of the AR(1) matrix
#' `0.5^|i - j|`. Passing it does not exclude the rarer `eigen()`
#' failures that the report found under other kernels than Haswell.
#'
#' @param n Size of the test matrix. Default `64`.
#' @param tol Largest accepted reconstruction error. Default `1e-10`.
#' @return The reconstruction error, invisibly.
check_blas_kernel <- function(n = 64L, tol = 1e-10) {
  a <- 0.5^abs(outer(seq_len(n), seq_len(n), "-"))
  r <- tryCatch(chol(a), error = function(e) NULL)
  eg <- tryCatch(eigen(a, symmetric = TRUE), error = function(e) NULL)
  err <- if (is.null(r) || is.null(eg)) {
    Inf
  } else {
    max(
      abs(crossprod(r) - a),
      abs(eg$vectors %*% (eg$values * t(eg$vectors)) - a)
    )
  }
  if (!is.finite(err) || err > tol) {
    stop(
      "chol() or eigen() is wrong under this BLAS kernel (error ",
      signif(err, 3),
      "; OPENBLAS_CORETYPE = '",
      Sys.getenv("OPENBLAS_CORETYPE"),
      "'). Start R with OPENBLAS_CORETYPE=Haswell.",
      call. = FALSE
    )
  }
  invisible(err)
}

#' Pull a dense or sparse assay layer from a Seurat object.
#'
#' Tries the Seurat v5 `layer` argument first, then the v4 `slot`
#' argument, so the same call works on both object generations.
#'
#' @param seu A Seurat object.
#' @param assay Assay name, for example `"RNA"` or `"SCT"`.
#' @param layer Layer or slot name, for example `"counts"` or
#'   `"scale.data"`.
#' @return The requested matrix (typically genes by cells).
assay_matrix <- function(seu, assay, layer) {
  got <- tryCatch(
    SeuratObject::GetAssayData(
      object = seu,
      assay = assay,
      layer = layer
    ),
    error = function(e) NULL
  )
  if (is.null(got)) {
    got <- SeuratObject::GetAssayData(
      object = seu,
      assay = assay,
      slot = layer
    )
  }
  got
}

#' Pairwise Jaccard indices and membership patterns of named sets.
#'
#' Used to compare gene sets: the flags of the tail statements, or the
#' panels of the omnibus rank and of the classifiers.
#'
#' @param sets Named list of character vectors.
#' @return A list with `jaccard` (sets by sets matrix,
#'   `|A n B| / |A u B|`, `NA` when both are empty), `intersection`
#'   (sets by sets matrix of `|A n B|`), and `patterns`, an UpSet-style
#'   table with one logical column per set and `n`, the number of
#'   elements with exactly that membership pattern (largest first).
set_overlap <- function(sets) {
  if (!is.list(sets) || is.null(names(sets)) || any(names(sets) == "")) {
    stop("`sets` must be a named list of character vectors.")
  }
  sets <- lapply(sets, function(s) unique(as.character(s)))
  k <- length(sets)
  inter <- matrix(
    0L,
    k,
    k,
    dimnames = list(names(sets), names(sets))
  )
  jac <- matrix(NA_real_, k, k, dimnames = dimnames(inter))
  for (a in seq_len(k)) {
    for (b in seq_len(k)) {
      n_int <- length(intersect(sets[[a]], sets[[b]]))
      n_uni <- length(union(sets[[a]], sets[[b]]))
      inter[a, b] <- n_int
      jac[a, b] <- if (n_uni > 0L) n_int / n_uni else NA_real_
    }
  }
  universe <- unique(unlist(sets, use.names = FALSE))
  if (length(universe) == 0L) {
    patterns <- data.frame(n = integer())
  } else {
    member <- vapply(
      sets,
      function(s) universe %in% s,
      logical(length(universe))
    )
    member <- matrix(
      member,
      nrow = length(universe),
      dimnames = list(NULL, names(sets))
    )
    key <- apply(member, 1L, function(r) paste(as.integer(r), collapse = ""))
    counts <- table(key)
    first <- member[match(names(counts), key), , drop = FALSE]
    patterns <- data.frame(first, n = as.integer(counts), check.names = FALSE)
    patterns <- patterns[order(-patterns$n), , drop = FALSE]
    rownames(patterns) <- NULL
  }
  list(jaccard = jac, intersection = inter, patterns = patterns)
}

#' Plot theme of the feature-selection figures.
#'
#' `theme_minimal()` with the grid, type and white background of the
#' book's other figures (`scripts/05_01_vis_early_wnt_compositions.R`).
#'
#' @param base_size Base font size. Default `11` (multi-panel figures).
#' @param base_family Font family. Default Noto Sans when installed, else the
#'   system `sans` resolution (`systemfonts`).
#' @return A ggplot2 theme.
theme_slide <- function(base_size = 11, base_family = NULL) {
  if (is.null(base_family)) {
    families <- systemfonts::system_fonts()$family
    base_family <- if ("Noto Sans" %in% families) {
      "Noto Sans"
    } else {
      systemfonts::font_info(family = "sans")$family[[1L]]
    }
  }
  ggplot2::theme_minimal(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = "#e6e1d8"),
      plot.title = ggplot2::element_text(face = "bold", colour = "#0e4d3a"),
      plot.subtitle = ggplot2::element_text(colour = "#3d4a42"),
      axis.title = ggplot2::element_text(colour = "#1c2b24"),
      strip.text = ggplot2::element_text(face = "bold", colour = "#0e4d3a"),
      legend.position = "bottom",
      plot.title.position = "plot",
      panel.spacing = ggplot2::unit(1.2, "lines"),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA)
    )
}

#' Spread direct labels so that they do not overlap.
#'
#' Moves the positions `y` apart, keeping their order, so that two
#' neighbours are at least `min_gap` apart; used to place the labels of
#' several lines at their right end (data-visualisation rule #41).
#'
#' @param y Numeric positions (same scale as the axis).
#' @param min_gap Smallest distance between two labels.
#' @return The adjusted positions, in the input order.
spread_labels <- function(y, min_gap) {
  o <- order(y)
  z <- y[o]
  for (k in seq_along(z)[-1L]) {
    z[k] <- max(z[k], z[k - 1L] + min_gap)
  }
  # Re-centre so the block keeps the mean position of the input.
  z <- z - (mean(z) - mean(y[o]))
  out <- y
  out[o] <- z
  out
}

#' Format a count with a thousands separator.
#'
#' @param x Numbers.
#' @return Character vector, for example `"6,604"`.
fmt_n <- function(x) format(round(x), big.mark = ",", trim = TRUE)

#' Cell-type colours of the Suppinger annotation.
#'
#' Nested scheme: one hue per lineage family (`colour_lineage`), and a
#' luminance step of that hue per type (`colour`).
#'
#' @param path CSV with columns `celltypeannotation`, `lineage` and
#'   `colour`.
#' @return Named character vector of colours, in the row order of the
#'   file (lineages in differentiation order).
celltype_colours <- function(
  path = file.path("data", "dictionaries", "suppinger_celltype_colours.csv")
) {
  tab <- utils::read.csv(path, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
  stats::setNames(tab$colour, tab$celltypeannotation)
}

#' Colour dictionary for discrete axis labels.
#'
#' Suppinger cell types, then Suppinger lineages, then Pijuan-Sala classes,
#' then Pijuan-Sala lineages. The first row wins when two entries share a
#' name. The batch dictionary has shapes and no colours, so it is not read.
#'
#' @return Data frame with columns `name` and `colour`.
axis_colour_table <- function() {
  read_dict <- function(name) {
    utils::read.csv(
      file.path(here::here(), "data", "dictionaries", name),
      stringsAsFactors = FALSE,
      fileEncoding = "UTF-8"
    )
  }
  sup <- read_dict("suppinger_celltype_colours.csv")
  pij <- read_dict("pijuan_sala_class_colours.csv")
  lineage_rows <- function(name, colour) {
    data.frame(
      name = unique(name),
      colour = colour[match(unique(name), name)],
      stringsAsFactors = FALSE
    )
  }
  rbind(
    data.frame(name = sup$celltypeannotation, colour = sup$colour, stringsAsFactors = FALSE),
    lineage_rows(sup$lineage, sup$colour_lineage),
    data.frame(name = pij$class, colour = pij$colour, stringsAsFactors = FALSE),
    lineage_rows(pij$lineage, pij$colour_lineage)
  )
}

#' Match one axis label to a dictionary colour.
#'
#' Exact name first. Otherwise the longest dictionary name that is a
#' prefix of `label` and is not followed by a letter, so `Epiblast`
#' does not take the colour of `Epiblast/primitive streak`, while
#' `Epiblast (n = 12)` still takes the Epiblast colour.
#'
#' @param label One axis label.
#' @param tab Output of [axis_colour_table()].
#' @return One row of `tab`, or `NULL`.
match_axis_label <- function(label, tab) {
  exact <- which(tab$name == label)
  if (length(exact) > 0L) {
    return(tab[exact[[1L]], ])
  }
  n <- nchar(tab$name)
  next_char <- substr(label, n + 1L, n + 1L)
  ok <- n > 0L & startsWith(label, tab$name) & (nchar(label) == n | !grepl("[[:alpha:]]", next_char))
  if (!any(ok)) {
    return(NULL)
  }
  i <- which(ok)
  tab[i[which.max(n[i])], ]
}

#' Marquee span for one discrete axis label.
#'
#' @param label Axis label.
#' @param tab Output of [axis_colour_table()].
#' @param bold Dictionary names to set in bold.
#' @return A marquee string. Unmatched labels are returned unchanged.
span_axis_label <- function(label, tab, bold = character()) {
  hit <- match_axis_label(label, tab)
  if (is.null(hit)) {
    return(label)
  }
  body <- if (hit$name %in% bold) sprintf("**%s**", label) else label
  # `{#8C0062 text}` is the marquee hex span; the dictionary colour already
  # carries the leading hash.
  sprintf("{#%s %s}", sub("^#", "", hit$colour), body)
}

#' Coloured text for a discrete axis of cell types, lineages or classes.
#'
#' Wrap each label that matches [axis_colour_table()] in a marquee colour
#' span and return the `element_marquee()` theme for `axis`. Numeric axes
#' stay in ink: do not add this theme to them. Batch labels are not
#' recoloured.
#'
#' @param axis `"y"` or `"x"`.
#' @param bold Dictionary names whose labels are bold. A label is bold
#'   when the matched dictionary name is in `bold`.
#' @return A list with `labels` (a function for `scale_*_discrete`) and
#'   `theme` (add it after `theme_slide()`).
coloured_axis_labels <- function(axis = c("y", "x"), bold = character()) {
  axis <- match.arg(axis)
  tab <- axis_colour_table()
  labels <- function(x) {
    vapply(x, span_axis_label, character(1), tab = tab, bold = bold, USE.NAMES = FALSE)
  }
  families <- systemfonts::system_fonts()$family
  family <- if ("Noto Sans" %in% families) "Noto Sans" else NULL
  element <- marquee::element_marquee(family = family, hjust = if (axis == "y") 1 else 0.5)
  theme <- if (axis == "y") {
    ggplot2::theme(axis.text.y = element)
  } else {
    ggplot2::theme(axis.text.x = element)
  }
  list(labels = labels, theme = theme)
}

#' Lineage family of each Suppinger cell type.
#'
#' @inheritParams celltype_colours
#' @return Factor named by cell type, levels in the order of the file.
celltype_lineages <- function(
  path = file.path("data", "dictionaries", "suppinger_celltype_colours.csv")
) {
  tab <- utils::read.csv(path, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
  stats::setNames(
    factor(tab$lineage, levels = unique(tab$lineage)),
    tab$celltypeannotation
  )
}

#' Convert an SVG of svglite to PDF with Inkscape, text as paths.
#'
#' The style sheet of svglite gives every path a black stroke, and with
#' Inkscape 1.4.3 (not 1.1.2) the outlines of the text take it too. In the
#' converted copy the rule is restricted to the paths that svglite has drawn.
#'
#' @param svg,pdf Paths of the source and of the file to write.
#' @return `pdf`, invisibly. An error when Inkscape fails.
svg_to_pdf <- function(svg, pdf) {
  copy <- tempfile(fileext = ".svg")
  on.exit(unlink(copy))
  lines <- readLines(svg, encoding = "UTF-8", warn = FALSE)
  lines <- gsub("<path ", "<path class='drawn' ", lines, fixed = TRUE)
  lines <- sub(".svglite path,", ".svglite path.drawn,", lines, fixed = TRUE)
  writeLines(lines, copy, useBytes = TRUE)
  status <- system2(
    "inkscape",
    c(
      shQuote(copy),
      "--export-text-to-path",
      "--export-type=pdf",
      "-o",
      shQuote(pdf)
    ),
    stdout = FALSE,
    stderr = FALSE
  )
  if (!identical(status, 0L) || !file.exists(pdf)) {
    stop("Inkscape could not convert ", svg, " to PDF.")
  }
  invisible(pdf)
}

#' Save one figure as SVG and PDF (archive) and PNG (book).
#'
#' The SVG (`svglite`) and the PDF made from it by Inkscape (text as
#' paths) go to `pdf_dir`, the PNG (`ragg`, white background) to
#' `png_dir`, both named `name`. When `data` is given it is saved as
#' `<pdf_dir>/<name>.rds`: the minimal data needed to redraw the figure.
#'
#' @param plot A ggplot or patchwork object.
#' @param name File name without extension.
#' @param pdf_dir,png_dir Output folders, created when missing.
#' @param width,height Size in inches.
#' @param dpi PNG resolution. Default `300`.
#' @param data Optional data behind the figure (a data frame, or a named
#'   list of data frames and settings). Default `NULL`: no RDS.
#' @return The paths written, invisibly.
save_figure <- function(
  plot,
  name,
  pdf_dir,
  png_dir = file.path("docs", "images", "feature_selection"),
  width = 8,
  height = 6,
  dpi = 300,
  data = NULL
) {
  dir.create(pdf_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(png_dir, recursive = TRUE, showWarnings = FALSE)
  svg_path <- file.path(pdf_dir, paste0(name, ".svg"))
  pdf_path <- file.path(pdf_dir, paste0(name, ".pdf"))
  png_path <- file.path(png_dir, paste0(name, ".png"))
  # SVG first; the PDF is drawn from it by Inkscape with text as paths.
  ggplot2::ggsave(
    svg_path,
    plot,
    width = width,
    height = height,
    device = svglite::svglite,
    bg = "white"
  )
  svg_to_pdf(svg_path, pdf_path)
  ggplot2::ggsave(
    png_path,
    plot,
    width = width,
    height = height,
    dpi = dpi,
    device = ragg::agg_png,
    bg = "white"
  )
  paths <- c(svg = svg_path, pdf = pdf_path, png = png_path)
  if (!is.null(data)) {
    paths[["rds"]] <- file.path(pdf_dir, paste0(name, ".rds"))
    saveRDS(data, paths[["rds"]])
  }
  invisible(paths)
}

#' Append one line to the progress file of a background run.
#'
#' Tab-separated: timestamp, `kind`, `slot`, then `...`. The main process
#' writes `plan` lines (slot, number of tasks, workers) and the workers
#' `done` lines (slot, task, elapsed seconds, status, message); one short
#' `cat(append = TRUE)` per line, so forked workers do not interleave.
#' Read by `scripts/utils/progress_report.R`.
#'
#' @param file Path of the progress file; `NULL` does nothing.
#' @param kind `"plan"` or `"done"`.
#' @param slot Slot label, e.g. `"96h / welch"`.
#' @param ... Further fields.
#' @return `NULL`, invisibly.
log_progress <- function(file, kind, slot, ...) {
  if (is.null(file)) {
    return(invisible(NULL))
  }
  fields <- vapply(
    c(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), kind, slot, list(...)),
    function(x) gsub("[\t\n]", " ", paste(as.character(x), collapse = " ")),
    character(1)
  )
  # One string, one write: forked workers then do not split a line.
  cat(paste0(paste(fields, collapse = "\t"), "\n"), file = file, append = TRUE)
  invisible(NULL)
}

#' Progress file of a script run started today, in `logs/`.
#'
#' @param script Script name without extension.
#' @return The path, after creating `logs/`.
progress_path <- function(script) {
  dir.create("logs", showWarnings = FALSE)
  file.path("logs", paste0(script, "_", Sys.Date(), ".progress.tsv"))
}

#' Output folders of one single-cell reference.
#'
#' `"suppinger"` returns the folders of the book (`output/...`). Any other
#' reference, such as `"ps2019_knowledge"` (Pijuan-Sala atlases,
#' scripts/02_07_stats_pijuan_reference.R), gets the same layout under
#' `output/references/<reference>/`.
#'
#' @param reference Reference name.
#' @param root Repository root.
#' @return Named list of paths: `tier_01`, `tier_02`, `plugin`, `cv`,
#'   `deconvolution`.
reference_dirs <- function(reference = "suppinger", root = here::here()) {
  if (
    !is.character(reference) ||
      length(reference) != 1L ||
      !grepl("^[a-z0-9_]+$", reference)
  ) {
    stop("`reference` must be one lower-case name, for example \"suppinger\".")
  }
  base <- if (reference == "suppinger") {
    file.path(root, "output")
  } else {
    file.path(root, "output", "references", reference)
  }
  list(
    tier_01 = file.path(base, "feature_selection", "tier_01"),
    tier_02 = file.path(base, "feature_selection", "tier_02"),
    plugin = file.path(base, "grn", "plugin"),
    cv = file.path(base, "grn", "cv"),
    deconvolution = file.path(base, "deconvolution")
  )
}
