# mkdir -p logs
# setsid nohup Rscript --no-save --no-restore \
#   scripts/02_09_stats_gene_information.R \
#   > "logs/02_09_stats_gene_information_$(date +%F).log" 2>&1 < /dev/null &
#
# Gene-level information diagnostics of the Suppinger panels (appendix
# #sec-fs-information of chapter 2), per bulk-matched time:
#   - gene classes: filtered early (< 20 non-zero cells), perfect markers
#     (enough cells but absent from one type), other presence-gate
#     failures, kept by the permuted Welch G gate, rejected by it;
#   - normalised entropy of the mean profile (size-factor normalised
#     counts, types weighted equally), every gene;
#   - BUB entropies and mutual information I(X; C) on raw counts with
#     balanced draws of cells per type, genes with >= 20 non-zero cells;
#   - 1D Wasserstein distances between types on NB Pearson residuals of
#     the intercept-only model, genes that pass the presence gate.
# Output: output/feature_selection/tier_02/information/gene_information_<t>.csv

root <- here::here()
suppressPackageStartupMessages(library(Matrix))
source(file.path(root, "R", "02_00_utils.R"))
source(file.path(root, "R", "02_01_vis_quality_control.R"))
source(file.path(root, "R", "02_09_stats_gene_information.R"))

min_cells_total <- 20L # as in the presence gate of 02_02
n_per_type <- 150L
n_draws <- 10L
seed_draws <- 20261209L

tier_dir <- file.path(root, "output", "feature_selection", "tier_02")
out_dir <- file.path(tier_dir, "information")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
res <- readRDS(file.path(tier_dir, "cross_cell.rds"))
prepared <- readRDS(
  file.path(root, "output", "feature_selection", "tier_01", "scored_slots.rds")
)

for (tm in prepared$time_levels) {
  t0 <- Sys.time()
  slot <- prepared$slots[[tm]]
  tests <- res$tests[[tm]]
  sf <- res$sf[[tm]][colnames(slot$counts)]
  stopifnot(!anyNA(sf), all(tests$gene %in% rownames(slot$counts)))
  counts <- slot$counts[tests$gene, , drop = FALSE]
  cell_type <- as.character(slot$cell_type)
  types <- sort(unique(cell_type))
  selected <- read.csv(file.path(tier_dir, sprintf("selected_%s.csv", tm)))$gene

  n_detected <- Matrix::rowSums(counts > 0)
  type_cells <- vapply(types, function(t) {
    Matrix::rowSums(counts[, cell_type == t, drop = FALSE] > 0)
  }, numeric(nrow(counts)))
  class <- ifelse(
    n_detected < min_cells_total,
    "filtered early",
    ifelse(
      !tests$pass_presence & apply(type_cells, 1L, min) == 0,
      "perfect marker",
      ifelse(
        !tests$pass_presence,
        "other gate failure",
        ifelse(tests$gene %in% selected, "Welch selected", "Welch rejected")
      )
    )
  )
  stopifnot(sum(class == "Welch selected") == length(selected))

  norm <- Matrix::t(Matrix::t(counts) / sf)
  mu <- vapply(types, function(t) {
    Matrix::rowMeans(norm[, cell_type == t, drop = FALSE])
  }, numeric(nrow(counts)))
  out <- data.frame(
    gene = tests$gene,
    time_point = tm,
    class = class,
    n_detected = n_detected,
    entropy = mean_profile_entropy(mu),
    welch_perm_stat = tests$welch_perm_stat,
    deviance_r2 = tests$deviance_r2,
    stringsAsFactors = FALSE
  )
  message(sprintf("[%s] %d genes, %d types; classes: %s", tm, nrow(out),
    length(types), paste(names(table(class)), table(class), collapse = ", ")))

  keep_mi <- n_detected >= min_cells_total
  mi <- mutual_information_bub(
    counts[keep_mi, , drop = FALSE],
    cell_type,
    n_per_type = n_per_type,
    n_draws = n_draws,
    seed = seed_draws
  )
  message(sprintf("[%s] BUB mutual information done (%d genes, %d cells per type), %.1f min",
    tm, nrow(mi), mi$n_per_type[1L], as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  out <- merge(out, mi, by = "gene", all.x = TRUE, sort = FALSE)

  keep_w <- out$gene[out$class %in% c("Welch selected", "Welch rejected")]
  resid <- pearson_residuals_m0(counts[keep_w, , drop = FALSE], sf)
  w1 <- wasserstein_by_type(resid, cell_type)
  rm(resid)
  message(sprintf("[%s] Wasserstein distances done (%d genes), %.1f min", tm,
    nrow(w1), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  out <- merge(out, w1, by = "gene", all.x = TRUE, sort = FALSE)
  out <- out[order(out$class, -out$welch_perm_stat), ]
  utils::write.csv(out, file.path(out_dir, sprintf("gene_information_%s.csv", tm)),
    row.names = FALSE)
}

print(sessionInfo())
