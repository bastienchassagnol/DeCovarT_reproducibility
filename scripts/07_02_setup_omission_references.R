# Rscript --no-save --no-restore scripts/07_02_setup_omission_references.R [panel=fixed]
#
# Reduced Suppinger references at 96 h for the omission benchmark of
# chapter 7 (#sec-sens-misspec): the Suppinger tier (i) slot of 96 h with
# some scored types removed, cumulatively from the rarest, plus caudal
# mesoderm alone:
#   supp96_minus_sdf          without Somite differentiation front (0.6 %)
#   supp96_minus_sdf_ect      ... and Ectopic pluripotency (2.4 %)
#   supp96_minus_sdf_ect_gut  ... and Gut (2.8 %)
#   supp96_minus_caudal       without Caudal mesoderm (21.5 %)
# Each reference keeps every cell of the retained types and the 96 h slot
# only, then goes through the Suppinger pipeline: permuted Welch gate
# (02_02), moments (03_05), deconvolution of the six 96 h bulks (04_01).
# Writes output/references/<reference>/feature_selection/tier_01/
#   scored_slots.rds  slots (96h), shared, time_levels
#   cell_counts.csv   time_point, cell_type, cells, scored
#
# With `panel=fixed` it writes supp96_minus_<tag>_fixed instead: the same
# cells, with the Welch panel of the full Suppinger reference at 96 h
# (5,893 genes) copied to tier_02/selected_96h.csv, so the gate (02_02) is
# skipped and the deconvolution uses the panel of the full reference. This
# arm separates the effect of the missing type from that of the re-selected
# panel.

root <- here::here()
suppressPackageStartupMessages(library(Matrix))
source(file.path(root, "R", "02_00_utils.R"))

omission_scenarios <- list(
  sdf = "Somite differentiation front",
  sdf_ect = c("Somite differentiation front", "Ectopic pluripotency"),
  sdf_ect_gut = c("Somite differentiation front", "Ectopic pluripotency", "Gut"),
  caudal = "Caudal mesoderm"
)
tm <- "96h"
panel <- sub("^panel=", "", grep("^panel=", commandArgs(trailingOnly = TRUE), value = TRUE)[1L])
if (is.na(panel)) panel <- "reselected"
stopifnot(panel %in% c("reselected", "fixed"))
supp <- reference_dirs("suppinger", root)
slots <- readRDS(file.path(supp$tier_01, "scored_slots.rds"))
sl <- slots$slots[[tm]]
counts <- utils::read.csv(file.path(supp$tier_01, "cell_counts.csv"),
  stringsAsFactors = FALSE, fileEncoding = "UTF-8")

for (tag in names(omission_scenarios)) {
  removed <- omission_scenarios[[tag]]
  stopifnot(all(removed %in% sl$scored_types))
  keep <- !sl$cell_type %in% removed
  red <- sl
  red$counts <- sl$counts[, keep, drop = FALSE]
  red$cell_type <- sl$cell_type[keep]
  red$batch <- sl$batch[keep]
  red$library_size <- sl$library_size[keep]
  red$cells <- sl$cells[keep]
  if (length(sl$time_point) == length(sl$cell_type)) red$time_point <- sl$time_point[keep]
  red$scored_types <- setdiff(sl$scored_types, removed)
  stopifnot(
    ncol(red$counts) == sum(keep), length(red$cells) == sum(keep),
    setequal(unique(red$cell_type), red$scored_types)
  )
  ref <- paste0("supp96_minus_", tag, if (panel == "fixed") "_fixed")
  dirs <- reference_dirs(ref, root)
  dir.create(dirs$tier_01, recursive = TRUE, showWarnings = FALSE)
  if (panel == "fixed") {
    dir.create(dirs$tier_02, recursive = TRUE, showWarnings = FALSE)
    stopifnot(file.copy(file.path(supp$tier_02, paste0("selected_", tm, ".csv")),
      file.path(dirs$tier_02, paste0("selected_", tm, ".csv")), overwrite = TRUE))
  }
  saveRDS(list(slots = stats::setNames(list(red), tm), shared = slots$shared, time_levels = tm),
    file.path(dirs$tier_01, "scored_slots.rds"))
  cc <- counts[counts$time_point == tm & !counts$cell_type %in% removed, , drop = FALSE]
  utils::write.csv(cc, file.path(dirs$tier_01, "cell_counts.csv"), row.names = FALSE,
    fileEncoding = "UTF-8")
  message(ref, ": ", sum(keep), " cells, types ", paste(red$scored_types, collapse = "; "))
}
