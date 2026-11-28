# Rscript --no-save --no-restore scripts/02_07_vis_composition_all_times.R
#
# Composition figures of chapter 01 from
# output/references/pijuan_sala/compositions_all_times.csv
# (scripts/02_07_stats_composition_all_times.R):
#   pijuan_alluvial_all_times_suppinger  page 1: SBR (top) and B-S (bottom),
#                                        every time point, author labels
#   pijuan_alluvial_all_times_atlases    page 2: ps2019 (top), ps2024
#                                        (bottom), every stage, class level
#   pijuan_alluvial_all_times.pdf        the two pages joined (pdfunite)
#   pijuan_composition_mosaic            matched slots: column width = cells,
#                                        tile height = share
#   pijuan_kinship_metro                 kinship of the classes as a metro
#                                        map (after Qiu et al. 2022 Fig. 5d)
# SVG, PDF and RDS in output/references/pijuan_sala/figures/, PNG in
# docs/images/pijuan_sala/.

root <- here::here()
source(file.path(root, "R", "02_00_utils.R"))
source(file.path(root, "R", "02_01_vis_quality_control.R"))
source(file.path(root, "R", "02_07_stats_pijuan_reference.R"))
source(file.path(root, "R", "02_07_vis_pijuan_reference.R"))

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
pal <- pijuan_colours(dict_dir)
comp <- utils::read.csv(
  file.path(shared_dir, "compositions_all_times.csv"),
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8",
  na.strings = c("", "NA")
)
stopifnot(all(comp$class %in% names(pal$colours)))

# Shares per panel; time is a factor ordered by its numeric value, so each
# facet (free x scale) shows its own time points in order.
shares <- function(d, panel) {
  d$facet <- panel
  d <- stats::aggregate(
    cells ~ facet + time + time_value + class,
    data = d,
    FUN = sum
  )
  d$share <- d$cells / stats::ave(d$cells, d$facet, d$time, FUN = sum)
  d$reference <- d$facet
  d
}
order_time <- function(d) {
  lev <- unique(d$time[order(d$time_value)])
  d$time <- factor(d$time, levels = lev)
  d
}

# ==========================================================================
# SECTION 1 · Alluvials over every time slot (two pages) ----
# ==========================================================================

sup <- comp[comp$dataset == "Suppinger", ]
page1 <- order_time(rbind(
  shares(sup[sup$line == "SBR", ], "SBR gastruloids"),
  shares(sup[sup$line == "B-S", ], "B-S gastruloids")
))
page1$facet <- factor(page1$facet, c("SBR gastruloids", "B-S gastruloids"))
p1 <- plot_composition_alluvial(
  page1,
  pal,
  min_share = 0,
  nrow = 2L,
  scales = "free_x"
) +
  ggplot2::labs(
    title = "Suppinger gastruloids leave pluripotency for the streak and paraxial mesoderm",
    subtitle = paste(
      "Every sampled time of each cell line (hours after aggregation), author labels;",
      "ribbons join the same class across times, not transitions between classes"
    )
  )
save_fig(p1, "pijuan_alluvial_all_times_suppinger", 14, 11, page1)

atl <- comp[comp$dataset != "Suppinger", ]
page2 <- order_time(rbind(
  shares(atl[atl$dataset == "ps2019", ], "ps2019 embryos (E6.5-E8.5)"),
  shares(atl[atl$dataset == "ps2024", ], "ps2024 embryos (E6.5-E9.5)")
))
page2$facet <- factor(
  page2$facet,
  c("ps2019 embryos (E6.5-E8.5)", "ps2024 embryos (E6.5-E9.5)")
)
p2 <- plot_composition_alluvial(
  page2,
  pal,
  min_share = 0,
  nrow = 2L,
  scales = "free_x"
) +
  ggplot2::labs(
    title = "Embryo stages diversify into neural, lateral, blood and extra-embryonic classes",
    subtitle = paste(
      "Every stage (embryonic day), atlas labels aggregated to the Suppinger type",
      "or spill-over class; mixed-stage samples left out"
    )
  )
save_fig(p2, "pijuan_alluvial_all_times_atlases", 14, 11, page2)
joined <- file.path(fig_dir, "pijuan_alluvial_all_times.pdf")
status <- system2(
  "pdfunite",
  c(
    file.path(fig_dir, "pijuan_alluvial_all_times_suppinger.pdf"),
    file.path(fig_dir, "pijuan_alluvial_all_times_atlases.pdf"),
    joined
  )
)
stopifnot(identical(status, 0L), file.exists(joined))

# ==========================================================================
# SECTION 2 · Mosaic of the matched slots ----
# ==========================================================================

windows <- pijuan_stage_windows()
win_lab <- vapply(
  windows,
  function(s) paste0(s[1L], "-", sub("^E", "", s[length(s)])),
  ""
)
slot_of <- function(d) {
  ifelse(
    d$dataset == "Suppinger",
    ifelse(
      d$time %in% c("48 h", "72 h", "96 h"),
      sub(" h$", "h", d$time),
      NA
    ),
    stage_to_time(d$time)
  )
}
comp$slot_time <- slot_of(comp)
m <- comp[!is.na(comp$slot_time), ]
m$reference <- factor(
  ifelse(m$dataset == "Suppinger", "Suppinger gastruloids", paste(m$dataset, "embryos")),
  c("Suppinger gastruloids", "ps2019 embryos", "ps2024 embryos")
)
m$slot <- ifelse(
  m$dataset == "Suppinger",
  sub("h$", " h", m$slot_time),
  win_lab[m$slot_time]
)
m$slot <- factor(m$slot, unique(c(c("48 h", "72 h", "96 h"), win_lab)))
mosaic <- plot_composition_mosaic(m, pal) +
  ggplot2::labs(
    title = "Embryo windows hold more cells and more classes than the matched gastruloid slots",
    subtitle = paste(
      "Matched slots only (48 h | 72 h | 96 h against",
      paste(win_lab, collapse = " | "),
      "); Suppinger 48 h pools both lines; tiles labelled from 5 %"
    )
  )
save_fig(
  mosaic,
  "pijuan_composition_mosaic",
  14,
  12,
  m[, c("reference", "slot", "class", "cells")]
)

# ==========================================================================
# SECTION 3 · Kinship as a metro map ----
# ==========================================================================

stations <- utils::read.csv(
  file.path(dict_dir, "pijuan_sala_metro_stations.csv"),
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8"
)
edges <- utils::read.csv(
  file.path(dict_dir, "pijuan_sala_class_edges.csv"),
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8"
)
min_cells <- 20L
firsts <- function(d) {
  a <- stats::aggregate(cells ~ class + time + time_value, d, sum)
  a <- a[a$cells >= min_cells, ]
  a <- a[order(a$time_value), ]
  a[!duplicated(a$class), c("class", "time")]
}
fa <- firsts(comp[comp$dataset == "ps2024", ])
fs <- firsts(comp[comp$dataset == "Suppinger", ])
first <- data.frame(
  class = stations$class,
  first_atlas = fa$time[match(stations$class, fa$class)],
  first_suppinger = fs$time[match(stations$class, fs$class)]
)
metro <- plot_kinship_metro(stations, edges, first, pal) +
  ggplot2::labs(
    title = "Gastruloid states lie on the epiblast-streak-paraxial line; embryo-only classes branch off it",
    subtitle = paste(
      "Filled: Suppinger type with an atlas counterpart; white: gastruloid only;",
      "grey ring: embryo only (spill-over). Labels: first time with",
      min_cells,
      "cells (ps2024 | Suppinger). Dashed: putative"
    ),
    caption = paste(
      "Layout after Qiu et al. 2022 (Fig. 5d). Embryo edges: Qiu et al. 2022 and the",
      "Pijuan-Sala papers; gastruloid edges: Suppinger et al. 2023 and the author's",
      "putative lineage (data/dictionaries/pijuan_sala_class_edges.csv). Artefacts not shown."
    )
  )
save_fig(
  metro,
  "pijuan_kinship_metro",
  14,
  9,
  list(stations = stations, edges = edges, first = first)
)
