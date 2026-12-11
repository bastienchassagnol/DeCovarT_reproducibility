# Rscript --no-save --no-restore scripts/04_07_setup_misspecified_references.R
#
# Four ps2024 references for the misspecification benchmark of Figure 4
# (panels j and k) and of chapter 7. All four reuse the tier (i) slots of
# ps2024_knowledge or ps2024_spillover: per time, a simple random draw of
# as many atlas cells as Suppinger has scored cells, so the atlas
# composition is kept and the cost of the permuted gate matches Suppinger
# (scripts/02_07_stats_pijuan_reference.R, draw_cells()).
#   ps2024_<strategy>_wg     panel re-selected with the Suppinger gate
#                            (permuted Welch G, BH 0.05) by
#                            scripts/02_02_stats_cross_cell_consistency.R
#   ps2024_<strategy>_fixed  the Suppinger Welch panel, restricted to the
#                            genes that pass the presence gate in the atlas
#                            slot (written here as tier (ii))
# Tier (i) files are hard links, not copies.

root <- here::here()
suppressPackageStartupMessages(library(Matrix))
source(file.path(root, "R", "02_00_utils.R"))
source(file.path(root, "R", "02_01_stats_quality_control.R"))

time_levels <- c("48h", "72h", "96h")
supp <- reference_dirs("suppinger", root)
for (strategy in c("knowledge", "spillover")) {
  from <- reference_dirs(paste0("ps2024_", strategy), root)
  for (variant in c("wg", "fixed")) {
    to <- reference_dirs(paste("ps2024", strategy, variant, sep = "_"), root)
    dir.create(to$tier_01, recursive = TRUE, showWarnings = FALSE)
    for (f in c("scored_slots.rds", "cell_counts.csv", "gene_filter_summary.csv")) {
      dest <- file.path(to$tier_01, f)
      if (!file.exists(dest)) {
        stopifnot(file.link(file.path(from$tier_01, f), dest))
      }
    }
  }
  slots <- readRDS(file.path(from$tier_01, "scored_slots.rds"))
  fixed <- reference_dirs(paste0("ps2024_", strategy, "_fixed"), root)
  dir.create(fixed$tier_02, recursive = TRUE, showWarnings = FALSE)
  for (tm in time_levels) {
    sl <- slots$slots[[tm]]
    keep <- sl$cell_type %in% sl$scored_types
    gate <- presence_gate(sl$counts[, keep, drop = FALSE], sl$cell_type[keep])
    sel <- utils::read.csv(
      file.path(supp$tier_02, paste0("selected_", tm, ".csv")),
      stringsAsFactors = FALSE,
      fileEncoding = "UTF-8"
    )
    out <- sel[sel$gene %in% gate$gene[gate$pass], , drop = FALSE]
    message(strategy, " ", tm, ": ", nrow(out), " of ", nrow(sel),
      " Suppinger Welch genes pass the atlas presence gate.")
    stopifnot(nrow(out) > 0L)
    utils::write.csv(out, file.path(fixed$tier_02, paste0("selected_", tm, ".csv")),
      row.names = FALSE, fileEncoding = "UTF-8")
  }
}
