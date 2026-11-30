# Rscript --no-save --no-restore scripts/02_08_vis_composition_coda.R
#
# Figures of the compositional comparison Suppinger vs ps2024
# (scripts/02_08_stats_composition_coda.R), output/references/pijuan_sala/coda/:
#   pijuan_sccoda_matched   page 1: classes present in both references
#   pijuan_sccoda_all       page 2: every class (pluripotency, blood, ...)
#   pijuan_sccoda.pdf       the two pages joined
# Effects are log2 fold changes of ps2024 against Suppinger (scCODA final
# parameter / ln 2) with their 95 % equal-tailed intervals; slots from top
# to bottom by increasing development (48 h, 72 h, 96 h).

root <- here::here()
source(file.path(root, "R", "02_00_utils.R"))
source(file.path(root, "R", "02_01_vis_quality_control.R"))
source(file.path(root, "R", "02_07_stats_pijuan_reference.R"))
source(file.path(root, "R", "02_07_vis_pijuan_reference.R"))

dict_dir <- file.path(root, "data", "dictionaries")
shared_dir <- file.path(root, "output", "references", "pijuan_sala")
coda_dir <- file.path(shared_dir, "coda")
fig_dir <- file.path(shared_dir, "figures")
png_dir <- file.path(root, "docs", "images", "pijuan_sala")
pal <- pijuan_colours(dict_dir)
# Inverse of ascii_key() in 02_08_stats: the only non-ASCII class names.
from_ascii <- function(x) {
  full <- names(pal$colours)
  key <- gsub("ï", "i", full)
  ifelse(x %in% key, full[match(x, key)], x)
}
windows <- pijuan_stage_windows()
slot_lab <- function(sl) {
  vapply(
    sl,
    function(x) {
      w <- windows[[x]]
      paste0(sub("h$", " h", x), " | ", w[1L], "-", sub("^E", "", w[length(w)]))
    },
    "",
    USE.NAMES = FALSE
  )
}
slots <- c("48h", "72h", "96h")

read_effects <- function(set) {
  do.call(
    rbind,
    lapply(slots, function(sl) {
      f <- file.path(coda_dir, paste0("sccoda_", set, "_", sl, "_effects.csv"))
      if (!file.exists(f)) {
        return(NULL)
      }
      e <- utils::read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
      lo <- grep("lower", names(e), value = TRUE)[1L]
      hi <- grep("upper", names(e), value = TRUE)[1L]
      stopifnot(grepl("95", lo), grepl("95", hi))
      data.frame(
        slot = sl,
        class = from_ascii(e[["Cell Type"]]),
        effect = e[["Final Parameter"]] / log(2),
        lo = e[[lo]] / log(2),
        hi = e[[hi]] / log(2),
        inclusion = e[["Inclusion probability"]],
        credible = e[["Final Parameter"]] != 0
      )
    })
  )
}

plot_effects <- function(e, title, subtitle) {
  # The effects are log-ratios against the reference class of each slot:
  # it is named in the strip.
  ref <- vapply(
    e$slot,
    function(sl) {
      f <- file.path(coda_dir, paste0("sccoda_", set_now, "_", sl, "_sampling.csv"))
      from_ascii(utils::read.csv(f)$reference_class)
    },
    ""
  )
  lev <- unique(paste0(slot_lab(e$slot), "\nreference: ", ref)[order(match(e$slot, slots))])
  e$slot <- factor(paste0(slot_lab(e$slot), "\nreference: ", ref), lev)
  e$class <- factor(e$class, rev(names(pal$colours)))
  ggplot2::ggplot(e, ggplot2::aes(effect, class)) +
    ggplot2::geom_vline(xintercept = 0, colour = "#9a9a9a", linewidth = 0.4) +
    ggplot2::geom_linerange(
      ggplot2::aes(xmin = lo, xmax = hi, colour = class),
      linewidth = 0.8
    ) +
    ggplot2::geom_point(
      ggplot2::aes(colour = class, shape = credible),
      size = 2.6,
      fill = "white",
      stroke = 0.9
    ) +
    ggplot2::facet_grid(slot ~ ., scales = "free_y", space = "free_y") +
    ggplot2::theme(strip.text.y = ggplot2::element_text(angle = 0, hjust = 0)) +
    ggplot2::scale_shape_manual(
      values = c(`TRUE` = 16, `FALSE` = 21),
      labels = c(`TRUE` = "credible (FDR 0.05)", `FALSE` = "not credible"),
      name = NULL
    ) +
    ggplot2::scale_colour_manual(values = pal$colours, guide = "none") +
    ggplot2::scale_y_discrete(labels = coloured_axis_labels("y")$labels) +
    ggplot2::labs(
      x = "log2 fold change, ps2024 embryos against Suppinger gastruloids",
      y = NULL,
      title = title,
      subtitle = subtitle
    ) +
    theme_slide() +
    coloured_axis_labels("y")$theme +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank(),
      legend.position = "bottom"
    )
}

sub_common <- paste0(
  "scCODA on 5 random pseudo-replicates per reference and slot (technical, not biological: ",
  "the intervals understate the uncertainty).\nEffects are relative to the reference class ",
  "of the slot (automatic choice, effect 0); bar: 95 % interval"
)
set_now <- "matched"
em <- read_effects("matched")
p1 <- plot_effects(
  em,
  "At 96 h, against pre-somitic mesoderm, embryos hold less caudal mesoderm and more somite front and gut",
  paste0(sub_common, ". Classes present in both references; 48 h (Epiblast) and 72 h (Primitive streak) have one each and are not tested")
)
save_figure(p1, "pijuan_sccoda_matched", fig_dir, png_dir, width = 13, height = 4.5, data = em)
set_now <- "all"
ea <- read_effects("all")
p2 <- plot_effects(
  ea,
  "Embryo windows hold more streak, mesoderm, neural and extra-embryonic cells, and fewer pluripotent and caudal cells",
  paste0(sub_common, ". Every class; a class absent from one reference enters as zeros")
)
save_figure(p2, "pijuan_sccoda_all", fig_dir, png_dir, width = 14, height = 12, data = ea)
status <- system2(
  "pdfunite",
  c(
    file.path(fig_dir, "pijuan_sccoda_matched.pdf"),
    file.path(fig_dir, "pijuan_sccoda_all.pdf"),
    file.path(fig_dir, "pijuan_sccoda.pdf")
  )
)
stopifnot(identical(status, 0L))
