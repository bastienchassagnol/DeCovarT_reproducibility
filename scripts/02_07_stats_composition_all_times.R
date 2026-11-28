# Rscript --no-save --no-restore scripts/02_07_stats_composition_all_times.R
#
# Cell counts per class at every sampled time, for the composition figures
# of chapter 01 (alluvials over all time slots, mosaic of the matched
# slots) and the compositional tests (02_08):
#   Suppinger   every time point of each cell line (B-S, SBR), author label
#               (celltypeannotation); metadata of the GSE229513 object only
#   ps2019      every stage E6.5-E8.5, label aggregated to the class level
#   ps2024      every stage E6.5-E9.5, idem
# Class level of the atlases = the Suppinger type when the map gives one,
# otherwise the spill-over class (strategy "spillover" of
# aggregate_atlas_labels()). Cells without a label (doublets, stripped
# nuclei) and the mixed-stage samples are left out.
#
# Outputs, output/references/pijuan_sala/:
#   suppinger_cell_metadata.csv  cache of the object metadata (no counts)
#   compositions_all_times.csv   dataset, line, time, time_value, unit,
#                                class, label, cells

root <- here::here()
source(file.path(root, "R", "02_07_stats_pijuan_reference.R"))
dict_dir <- file.path(root, "data", "dictionaries")
raw_root <- file.path(root, "data", "raw")
cache_root <- file.path(root, "output", "references", "_cache")
out_dir <- file.path(root, "output", "references", "pijuan_sala")
atlases <- c(
  ps2019 = "pijuan_sala_2019_atlas",
  ps2024 = "pijuan_sala_extended_atlas"
)

meta_path <- file.path(out_dir, "suppinger_cell_metadata.csv")
if (!file.exists(meta_path)) {
  # 14.5 GB object: read once, keep the three metadata columns.
  seu <- readRDS(file.path(raw_root, "GSE229513_gastruloidsobject.rds"))
  m <- seu@meta.data
  rm(seu)
  gc()
  utils::write.csv(
    data.frame(
      cell = rownames(m),
      timepoints = as.character(m$timepoints),
      batch = as.character(m$batch),
      celltypeannotation = as.character(m$celltypeannotation)
    ),
    meta_path,
    row.names = FALSE,
    fileEncoding = "UTF-8"
  )
}
sm <- utils::read.csv(
  meta_path,
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8",
  na.strings = c("", "NA")
)
lines <- c(batch1 = "B-S", batch2 = "SBR") # suppinger_metadata_dictionary.csv
stopifnot(all(sm$batch %in% names(lines)))
sm <- sm[!is.na(sm$celltypeannotation), , drop = FALSE]
hours <- as.integer(gsub("[^0-9]", "", sm$timepoints))
sup <- stats::aggregate(
  cells ~ line + time_value + class,
  data = data.frame(
    line = unname(lines[sm$batch]),
    time_value = hours,
    class = sm$celltypeannotation,
    cells = 1L
  ),
  FUN = sum
)
sup$dataset <- "Suppinger"
sup$unit <- "h"
sup$label <- sup$class

map <- utils::read.csv(
  file.path(dict_dir, "pijuan_sala_celltype_map.csv"),
  stringsAsFactors = FALSE,
  na.strings = c("", "NA")
)
atl <- do.call(
  rbind,
  lapply(names(atlases), function(a) {
    cells <- atlas_cell_table(
      a,
      file.path(raw_root, atlases[[a]]),
      file.path(cache_root, a)
    )
    keep <- !is.na(cells$label) & grepl("^E[0-9.]+$", cells$stage)
    cells <- cells[keep, , drop = FALSE]
    d <- data.frame(
      label = cells$label,
      class = aggregate_atlas_labels(
        cells$label,
        map[map$atlas == a, ],
        "spillover"
      ),
      time_value = as.numeric(sub("^E", "", cells$stage)),
      cells = 1L
    )
    stopifnot(!anyNA(d$class))
    out <- stats::aggregate(cells ~ label + class + time_value, d, sum)
    out$dataset <- a
    out$line <- NA_character_
    out$unit <- "E"
    out
  })
)
comp <- rbind(
  sup[, c("dataset", "line", "time_value", "unit", "class", "label", "cells")],
  atl[, c("dataset", "line", "time_value", "unit", "class", "label", "cells")]
)
comp$time <- ifelse(
  comp$unit == "h",
  paste0(comp$time_value, " h"),
  paste0("E", comp$time_value)
)
comp <- comp[
  order(comp$dataset, comp$line, comp$time_value, -comp$cells),
  c("dataset", "line", "time", "time_value", "unit", "class", "label", "cells")
]
utils::write.csv(
  comp,
  file.path(out_dir, "compositions_all_times.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)
print(stats::aggregate(
  cells ~ dataset + line + time,
  comp,
  sum,
  na.action = stats::na.pass
))
