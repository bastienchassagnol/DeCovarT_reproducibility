# mkdir -p logs
# nohup Rscript --no-save --no-restore \
#   scripts/02_07_vis_pijuan_reference.R \
#   > "logs/02_07_vis_pijuan_reference_$(date +%F).log" 2>&1 &
#
# Figures of chapter 01 (Pijuan-Sala section) from the outputs of
# scripts/02_07_stats_pijuan_reference.R:
#   pijuan_composition_bars       share of each class, Suppinger vs atlases
#   pijuan_composition_alluvial   the same shares across the three times
#   pijuan_kinship_tree           lineage > Suppinger-level class > atlas label
#   pijuan_expression_tree        pseudo-bulk similarity of the atlas labels
#   pijuan_projection_pca/_umap   each reference on its own gated genes
#   pijuan_joint_umap             Suppinger and atlas cells, uncorrected
#   pijuan_gastruloid_on_atlas    Suppinger cells on the atlas PCA
# SVG, PDF and RDS in output/references/pijuan_sala/figures/, PNG in
# docs/images/pijuan_sala/.

root <- here::here()
suppressPackageStartupMessages(library(Matrix))
source(file.path(root, "R", "02_00_utils.R"))
source(file.path(root, "R", "02_01_vis_quality_control.R"))
source(file.path(root, "R", "02_07_stats_pijuan_reference.R"))
source(file.path(root, "R", "02_07_vis_pijuan_reference.R"))

time_levels <- c("48h", "72h", "96h")
seed <- 20261128L
dict_dir <- file.path(root, "data", "dictionaries")
shared_dir <- file.path(root, "output", "references", "pijuan_sala")
fig_dir <- file.path(shared_dir, "figures")
png_dir <- file.path(root, "docs", "images", "pijuan_sala")
save_fig <- function(plot, name, width, height, data) {
  save_figure(
    plot,
    name,
    fig_dir,
    png_dir,
    width = width,
    height = height,
    data = data
  )
}
time_label <- function(tm) sub("h$", " h", tm)

pal <- pijuan_colours(dict_dir)
map <- utils::read.csv(
  file.path(dict_dir, "pijuan_sala_celltype_map.csv"),
  stringsAsFactors = FALSE,
  na.strings = c("", "NA"),
  fileEncoding = "UTF-8"
)
map$class <- ifelse(
  is.na(map$suppinger_type),
  map$spillover_class,
  map$suppinger_type
)
windows <- pijuan_stage_windows()
window_text <- paste(
  vapply(
    windows,
    function(s) paste0(sub("^E", "E", s[1L]), "–", sub("^E", "", s[length(s)])),
    ""
  ),
  collapse = " | "
)

suppinger <- readRDS(file.path(
  reference_dirs("suppinger", root)$tier_01,
  "scored_slots.rds"
))
atlas_slots <- lapply(
  c(ps2019 = "ps2019_spillover", ps2024 = "ps2024_spillover"),
  function(ref) {
    readRDS(file.path(reference_dirs(ref, root)$tier_01, "scored_slots.rds"))
  }
)

# ==========================================================================
# SECTION 1 · Compositions ----
# ==========================================================================

atlas_comp <- utils::read.csv(
  file.path(shared_dir, "atlas_compositions.csv"),
  stringsAsFactors = FALSE,
  na.strings = c("", "NA"),
  fileEncoding = "UTF-8"
)
atlas_comp$class <- ifelse(
  is.na(atlas_comp$suppinger_type),
  atlas_comp$spillover_class,
  atlas_comp$suppinger_type
)
sup_cv <- suppinger$cell_values
comp <- rbind(
  data.frame(
    reference = "Suppinger",
    time = sup_cv$time_point,
    class = sup_cv$cell_type,
    cells = 1L
  ),
  data.frame(
    reference = atlas_comp$atlas,
    time = atlas_comp$time,
    class = atlas_comp$class,
    cells = atlas_comp$cells
  )
)
comp <- stats::aggregate(
  cells ~ reference + time + class,
  data = comp,
  FUN = sum
)
comp$share <- comp$cells /
  stats::ave(comp$cells, comp$reference, comp$time, FUN = sum)
comp$time <- factor(time_label(comp$time), levels = time_label(time_levels))
classes <- names(pal$colours)[names(pal$colours) %in% comp$class]
stopifnot(all(comp$class %in% classes))

bars <- plot_composition_bars(comp, classes) +
  ggplot2::labs(
    title = "Embryo windows hold extra-embryonic and lateral classes that gastruloids lack",
    subtitle = paste0(
      "Cells per class and time; atlas windows ",
      window_text,
      " (Suppinger: all labelled cells at 48, 72, 96 h)"
    )
  )
save_fig(bars, "pijuan_composition_bars", 12, 9, comp)

comp$facet <- factor(
  ifelse(
    comp$reference == "Suppinger",
    "Suppinger gastruloids",
    paste0(comp$reference, " embryos")
  ),
  levels = c("Suppinger gastruloids", "ps2019 embryos", "ps2024 embryos")
)
alluvial <- plot_composition_alluvial(comp, pal) +
  ggplot2::labs(
    title = "Gastruloids move from epiblast to paraxial mesoderm; embryo windows stay mixed",
    subtitle = paste0(
      "Ribbons join the same class across times (no transitions between classes); ",
      "classes under 2 % at every time are merged into Other. Atlas windows ",
      window_text
    )
  )
save_fig(alluvial, "pijuan_composition_alluvial", 13, 11, comp)

# ==========================================================================
# SECTION 2 · Kinship and expression trees ----
# ==========================================================================

present <- split(atlas_comp$celltype_atlas, atlas_comp$atlas)
kin <- patchwork::wrap_plots(
  plot_kinship_tree(
    map[map$atlas == "ps2019", ],
    present$ps2019,
    pal,
    "ps2019 (37 labels)"
  ),
  plot_kinship_tree(
    map[map$atlas == "ps2024", ],
    present$ps2024,
    pal,
    "ps2024 (88 labels)"
  ),
  ncol = 2L,
  widths = c(1, 1)
) +
  patchwork::plot_annotation(
    title = "Atlas labels aggregated at the level of the Suppinger annotation",
    subtitle = "Lineage > Suppinger type or spill-over class > atlas label; bold: aggregated into a Suppinger type; faded: absent from the stage windows",
    theme = theme_slide()
  )
save_fig(kin, "pijuan_kinship_tree", 13, 15, map)

trees <- lapply(c("ps2019", "ps2024"), function(atlas) {
  pseudo <- readRDS(file.path(shared_dir, paste0("pseudobulk_", atlas, ".rds")))
  plot_expression_tree(
    pseudo,
    map[map$atlas == atlas, ],
    keep_genes = pseudo$genes$ensembl_id,
    pal = pal,
    title = atlas
  )
})
expr <- patchwork::wrap_plots(lapply(trees, `[[`, "plot"), ncol = 2L) +
  patchwork::plot_annotation(
    title = "Aggregated labels do not always sit together in expression",
    subtitle = "Pseudo-bulk log2(CPM + 1) of each label over the stage windows; 2,000 most variable genes; 1 - Pearson, average linkage; bold: aggregated into a Suppinger type",
    theme = theme_slide()
  )
save_fig(expr, "pijuan_expression_tree", 13, 14, lapply(trees, `[[`, "data"))

# ==========================================================================
# SECTION 3 · Projections ----
# ==========================================================================

gated <- function(slots, tm) {
  g <- slots$presence[[tm]]
  intersect(g$gene[g$pass], rownames(slots$slots[[tm]]$counts))
}
refs <- list(
  Suppinger = suppinger,
  ps2019 = atlas_slots$ps2019,
  ps2024 = atlas_slots$ps2024
)
# Projections are cached (output/references/_cache/, not in Git): a
# figure-only change does not recompute nine residual matrices.
proj_cache <- file.path(root, "output", "references", "_cache", "projections.rds")
proj <- if (file.exists(proj_cache)) readRDS(proj_cache) else list()
for (tm in time_levels) {
  for (ref in names(refs)) {
    if (!is.null(proj[[paste(ref, tm)]])) {
      next
    }
    slot <- refs[[ref]]$slots[[tm]]
    genes <- gated(refs[[ref]], tm)
    x <- projection_input(
      slot$counts[genes, , drop = FALSE],
      slot$library_size / stats::median(slot$library_size)
    )
    p <- project_slot_light(x, slot$cell_type, seed = seed)
    p$scores$label <- p$scores$cell_type
    p$scores$reference <- ref
    p$scores$time <- tm
    proj[[paste(ref, tm)]] <- p
    message("Projection ", ref, " ", tm, ": ", ncol(x), " genes")
  }
}
saveRDS(proj, proj_cache)
present_classes <- unique(unlist(lapply(proj, function(p) p$scores$label)))
scale_cls <- celltype_scale(
  pal$colours,
  pal$lineages,
  present_classes,
  numbered = FALSE
)
# One faceted plot (one legend) rather than nine patched panels.
panel_grid <- function(method) {
  d <- do.call(rbind, lapply(proj, function(p) {
    sc <- p$scores
    sc$panel <- if (method == "pca") {
      sprintf(
        "%s %s, %s genes\nPC1 %.1f %%, PC2 %.1f %%",
        sc$reference[[1L]], time_label(sc$time[[1L]]),
        format(p$n_genes, big.mark = ","), p$pca_explained[1L], p$pca_explained[2L]
      )
    } else {
      sprintf("%s %s: %s genes", sc$reference[[1L]], time_label(sc$time[[1L]]),
              format(p$n_genes, big.mark = ","))
    }
    sc
  }))
  d$panel <- factor(d$panel, levels = unique(d$panel))
  d <- d[order(-table(d$label)[d$label]), , drop = FALSE]
  cols <- if (method == "pca") c("pc1", "pc2") else c("umap1", "umap2")
  ggplot2::ggplot(d, ggplot2::aes(.data[[cols[1L]]], .data[[cols[2L]]], colour = label)) +
    ggplot2::geom_point(size = 0.3, alpha = 0.4) +
    ggplot2::facet_wrap(~panel, ncol = 3L, scales = "free") +
    celltype_scale(pal$colours, pal$lineages, present_classes, numbered = FALSE) +
    class_legend(pal, "colour", ncol = 1L) +
    ggplot2::labs(
      x = if (method == "pca") "PC1" else "UMAP 1",
      y = if (method == "pca") "PC2" else "UMAP 2",
      colour = NULL
    ) +
    theme_slide() +
    ggplot2::theme(aspect.ratio = 1, legend.position = "right")
}
proj_data <- do.call(
  rbind,
  lapply(proj, function(p) {
    p$scores[, c("reference", "time", "label", "pc1", "pc2", "umap1", "umap2")]
  })
)
save_fig(
  panel_grid("pca") +
    ggplot2::labs(
      title = "Each reference on its own gated genes: PCA",
      subtitle = "Pearson residuals of M0, centred, not scaled; columns: Suppinger, ps2019, ps2024 (spill-over classes); rows: 48, 72, 96 h"
    ),
  "pijuan_projection_pca",
  14,
  12.5,
  proj_data
)
save_fig(
  panel_grid("umap") +
    ggplot2::labs(
      title = "Each reference on its own gated genes: UMAP",
      subtitle = "Nonlinear embedding of the first 30 principal components; columns: Suppinger, ps2019, ps2024; rows: 48, 72, 96 h"
    ),
  "pijuan_projection_umap",
  14,
  12.5,
  proj_data
)

# Joint embedding without batch correction, shifted log on shared genes.
joint <- list()
for (tm in time_levels) {
  genes <- Reduce(
    intersect,
    lapply(refs, function(r) rownames(r$slots[[tm]]$counts))
  )
  genes <- intersect(genes, unique(unlist(lapply(refs, gated, tm = tm))))
  cnt <- do.call(
    cbind,
    lapply(refs, function(r) r$slots[[tm]]$counts[genes, , drop = FALSE])
  )
  lib <- unlist(lapply(refs, function(r) r$slots[[tm]]$library_size))
  x <- projection_input(cnt, lib / stats::median(lib), input = "shifted_log")
  pc <- irlba::prcomp_irlba(x, n = 30L, center = TRUE, scale. = FALSE)
  um <- withr::with_seed(
    seed,
    uwot::umap(pc$x, n_neighbors = 30L, min_dist = 0.3, n_threads = 1L)
  )
  joint[[tm]] <- data.frame(
    umap1 = um[, 1L],
    umap2 = um[, 2L],
    reference = rep(
      names(refs),
      vapply(refs, function(r) ncol(r$slots[[tm]]$counts), 1L)
    ),
    class = unlist(lapply(refs, function(r) r$slots[[tm]]$cell_type)),
    time = tm,
    n_genes = length(genes)
  )
}
joint_df <- do.call(rbind, joint)
joint_df$time <- factor(
  time_label(joint_df$time),
  levels = time_label(time_levels)
)
jr <- ggplot2::ggplot(
  joint_df[sample(nrow(joint_df)), ],
  ggplot2::aes(umap1, umap2, colour = reference)
) +
  ggplot2::geom_point(size = 0.3, alpha = 0.4) +
  ggplot2::facet_wrap(~time, nrow = 1L, scales = "free") +
  ggplot2::scale_colour_manual(values = reference_colours()) +
  ggplot2::guides(
    colour = ggplot2::guide_legend(override.aes = list(size = 2.5, alpha = 1))
  ) +
  ggplot2::labs(x = "UMAP 1", y = "UMAP 2", colour = NULL) +
  theme_slide()
jc <- ggplot2::ggplot(
  joint_df[order(-table(joint_df$class)[joint_df$class]), ],
  ggplot2::aes(umap1, umap2, colour = class)
) +
  ggplot2::geom_point(size = 0.3, alpha = 0.4) +
  ggplot2::facet_wrap(~time, nrow = 1L, scales = "free") +
  celltype_scale(
    pal$colours,
    pal$lineages,
    unique(joint_df$class),
    numbered = FALSE
  ) +
  class_legend(pal, "colour", ncol = 1L) +
  ggplot2::labs(x = "UMAP 1", y = "UMAP 2", colour = NULL) +
  theme_slide() +
  ggplot2::theme(legend.position = "right")
save_fig(
  patchwork::wrap_plots(jr, jc, ncol = 1L) +
    patchwork::plot_annotation(
      title = "Without correction, gastruloid and embryo cells separate by data set first",
      subtitle = "UMAP (nonlinear) of 30 principal components of log1p(x / s) on the genes gated in at least one reference; top: data set, bottom: class",
      theme = theme_slide()
    ),
  "pijuan_joint_umap",
  14,
  11,
  joint_df
)

# Suppinger cells on the PCA of each atlas.
onto_atlas <- list()
for (tm in time_levels) {
  for (atlas in names(atlas_slots)) {
    a <- atlas_slots[[atlas]]$slots[[tm]]
    s <- suppinger$slots[[tm]]
    genes <- intersect(gated(atlas_slots[[atlas]], tm), rownames(s$counts))
    xa <- projection_input(
      a$counts[genes, , drop = FALSE],
      a$library_size / stats::median(a$library_size),
      "shifted_log"
    )
    xs <- projection_input(
      s$counts[genes, , drop = FALSE],
      s$library_size / stats::median(s$library_size),
      "shifted_log"
    )
    pc <- irlba::prcomp_irlba(xa, n = 2L, center = TRUE, scale. = FALSE)
    ps <- scale(xs, center = pc$center, scale = FALSE) %*% pc$rotation
    pct <- 100 * pc$sdev[1:2]^2 / sum(apply(xa, 2L, stats::var))
    onto_atlas[[paste(atlas, tm)]] <- rbind(
      data.frame(
        pc1 = pc$x[, 1L],
        pc2 = pc$x[, 2L],
        source = "atlas",
        class = a$cell_type
      ),
      data.frame(
        pc1 = ps[, 1L],
        pc2 = ps[, 2L],
        source = "Suppinger",
        class = s$cell_type
      )
    ) |>
      transform(
        atlas = atlas,
        time = tm,
        n_genes = length(genes),
        pc1_pct = pct[1L],
        pc2_pct = pct[2L]
      )
  }
}
oa <- do.call(rbind, onto_atlas)
oa$panel <- sprintf(
  "%s %s (PC1 %.1f %%, PC2 %.1f %%)",
  oa$atlas,
  time_label(oa$time),
  oa$pc1_pct,
  oa$pc2_pct
)
oa$panel <- factor(
  oa$panel,
  levels = unique(oa$panel[order(oa$time, oa$atlas)])
)
gp <- ggplot2::ggplot(oa, ggplot2::aes(pc1, pc2)) +
  ggplot2::geom_point(
    data = oa[oa$source == "atlas", ],
    colour = "#cfcfcf",
    size = 0.3,
    alpha = 0.4
  ) +
  ggplot2::geom_point(
    data = oa[oa$source == "Suppinger", ],
    ggplot2::aes(colour = class),
    size = 0.4,
    alpha = 0.5
  ) +
  ggplot2::facet_wrap(~panel, ncol = 2L, scales = "free") +
  celltype_scale(
    pal$colours,
    pal$lineages,
    unique(oa$class[oa$source == "Suppinger"]),
    numbered = FALSE
  ) +
  class_legend(pal, "colour", ncol = 1L) +
  ggplot2::labs(x = "PC1 of the atlas", y = "PC2 of the atlas", colour = NULL) +
  theme_slide() +
  ggplot2::theme(legend.position = "right")
save_fig(
  gp +
    ggplot2::labs(
      title = "Gastruloid cells projected on the embryo atlas PCA",
      subtitle = "PCA of log1p(x / s) of the atlas slot (grey) on its gated genes; Suppinger cells centred on the atlas means and rotated by its loadings"
    ),
  "pijuan_gastruloid_on_atlas",
  11,
  13,
  oa
)
message("Wrote ", fig_dir)
