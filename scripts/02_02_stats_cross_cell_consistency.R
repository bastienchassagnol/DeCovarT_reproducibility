# mkdir -p logs
# nohup Rscript --no-save --no-restore \
#   scripts/02_02_stats_cross_cell_consistency.R [reference=ps2019_knowledge] \
#   [tests=welch gate_test=welch n_select=3000 rank_by=pval] \
#   > "logs/02_02_stats_cross_cell_consistency_$(date +%F).log" 2>&1 &
#
# Tier (ii): glmGamPoi::glm_gp() fits of M0 and M1,
# four tests of the type effect, BH gate on the Freedman-Lane permuted
# Welch G (labels permuted within batch, which matters at 48 h where
# the two cell lines are pooled), rank by deviance R^2. Does not call
# Seurat::SCTransform().
#
# Optional arguments, defaults = the Suppinger run of the book:
#   tests=a,b      tests computed (default lr,anova_vst,ql_f,welch_perm)
#   gate_test=     test behind the BH gate (default welch_perm)
#   n_perm=        permutations of welch_perm (default 2000)
#   n_select=      cap on the panel (default Inf)
#   rank_by=       deviance_r2 (default) or pval (then deviance R^2)
# The atlas references use the analytic Welch gate capped at 3,000 genes.

# ==========================================================================
# SECTION 0 · Dependencies and paths ----
# ==========================================================================

root <- here::here()
suppressPackageStartupMessages(library(Matrix))
source(file.path(root, "R", "02_00_utils.R"))
source(file.path(root, "R", "02_01_stats_quality_control.R"))
source(file.path(root, "R", "02_02_stats_cross_cell.R"))

cli_args <- commandArgs(trailingOnly = TRUE)
cli_value <- function(key, default) {
  hit <- grep(paste0("^", key, "="), cli_args, value = TRUE)
  if (length(hit) == 0L) default else sub(paste0("^", key, "="), "", hit[1L])
}
n_perm <- as.integer(cli_value("n_perm", 2000L))
fdr <- 0.05
min_cells_total <- 20L # Luecken and Theis (2019): smallest type of interest
min_cells_type <- 2L
n_select <- as.numeric(cli_value("n_select", Inf)) # default: no cap
gate_test <- cli_value("gate_test", "welch_perm")
tests_used <- strsplit(
  cli_value("tests", "lr,anova_vst,ql_f,welch_perm"),
  ",",
  fixed = TRUE
)[[1L]]
rank_by <- cli_value("rank_by", "deviance_r2")
stopifnot(
  gate_test %in% tests_used,
  rank_by %in% c("deviance_r2", "pval"),
  !is.na(n_select),
  n_select > 0
)
seed_fit <- 20261101L
seed_null_labels <- 20261102L
seed_null_fit <- 20261103L

# Optional `reference=<name>` (default `suppinger`): another single-cell
# reference built by scripts/02_07_stats_pijuan_reference.R.
reference <- cli_value("reference", "suppinger")
dirs <- reference_dirs(reference, root)
slots_path <- file.path(dirs$tier_01, "scored_slots.rds")
out_dir <- dirs$tier_02
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(slots_path)) {
  stop(
    "Missing ",
    slots_path,
    ". Run scripts/02_01_stats_quality_control.R first."
  )
}

prepared <- readRDS(slots_path)
times <- prepared$time_levels
sf <- lapply(prepared$slots, function(slot) {
  slot$library_size / stats::median(slot$library_size)
})

# Labels drawn within a stratum keep that stratum's type counts.
permute_within <- function(labels, strata) {
  out <- labels
  for (idx in split(seq_along(labels), strata)) {
    out[idx] <- labels[idx][sample.int(length(idx))]
  }
  out
}

# ==========================================================================
# SECTION 1 · Fits, agreement, calibration, rank ----
# ==========================================================================

tests <- lapply(times, function(tm) {
  slot <- prepared$slots[[tm]]
  compare_type_effect_tests(
    slot$counts,
    slot$cell_type,
    size_factors = sf[[tm]],
    n_perm = n_perm,
    seed = seed_fit,
    strata = slot$batch,
    fdr = fdr,
    min_cells_total = min_cells_total,
    min_cells_type = min_cells_type,
    tests = tests_used
  )
})
names(tests) <- times

gate_pass <- paste0(gate_test, "_pass")
tau_all <- lapply(tests, type_test_kendall, tests = tests_used)
tau_gated <- lapply(tests, function(res) {
  type_test_kendall(res, tests = tests_used, genes = res[[gate_pass]])
})

# Null by construction: one within-batch permutation of the labels.
null_tests <- lapply(times, function(tm) {
  slot <- prepared$slots[[tm]]
  null_labels <- withr::with_seed(
    seed_null_labels,
    permute_within(slot$cell_type, slot$batch)
  )
  res_null <- compare_type_effect_tests(
    slot$counts,
    null_labels,
    size_factors = sf[[tm]],
    n_perm = n_perm,
    seed = seed_null_fit,
    strata = slot$batch,
    fdr = fdr,
    min_cells_total = min_cells_total,
    min_cells_type = min_cells_type,
    tests = tests_used
  )
  keep <- c("gene", grep("_pval$", names(res_null), value = TRUE))
  res_null[res_null$pass_presence, keep, drop = FALSE]
})
names(null_tests) <- times
calibration <- lapply(times, function(tm) {
  out <- type_test_calibration(null_tests[[tm]], tests = tests_used)
  out$time_point <- tm
  out
})

# The rank reuses the fits and permutations above.
ranked <- lapply(times, function(tm) {
  rank_genes_omnibus(
    fdr = fdr,
    n_select = n_select,
    gate_test = gate_test,
    results = tests[[tm]],
    rank_by = rank_by
  )
})
names(ranked) <- times
# The panel holds min(n_select, BH hits) genes, all within the FDR, in
# rank order (p-value first when rank_by = "pval").
for (tm in times) {
  r <- ranked[[tm]]
  sel <- r[r$selected %in% TRUE, , drop = FALSE]
  sel <- sel[order(sel$rank), , drop = FALSE]
  stopifnot(
    nrow(sel) == min(n_select, sum(r$pass_fdr & is.finite(r$deviance_r2))),
    all(sel$adj_pval <= fdr),
    rank_by != "pval" || !is.unsorted(sel$pval)
  )
}

write_out <- function(x, name, row_names = FALSE) {
  utils::write.csv(
    x,
    file.path(out_dir, name),
    row.names = row_names,
    fileEncoding = "UTF-8"
  )
}

# Small summaries cited by the chapter; every full table is in the RDS.
for (tm in times) {
  r <- ranked[[tm]]
  sel <- r[r$selected %in% TRUE, , drop = FALSE]
  write_out(
    sel[
      order(sel$rank),
      c("gene", "rank", "deviance_r2", "pval", "adj_pval", "overdispersion")
    ],
    paste0("selected_", tm, ".csv")
  )
  # Stricter tier, reported only: genes whose observed G was not reached by
  # any of the B permuted G* of the same gene (p at the floor 1 / (B + 1)).
  at_floor <- sel$pval <= 1 / (n_perm + 1) + 1e-12
  if (gate_test == "welch_perm") {
    write_out(
      sel[
        order(sel$rank),
        c("gene", "rank", "deviance_r2", "pval", "adj_pval", "overdispersion")
      ][at_floor[order(sel$rank)], , drop = FALSE],
      paste0("selected_floor_", tm, ".csv")
    )
  }
  write_out(
    as.data.frame(tau_all[[tm]]),
    paste0("kendall_", tm, ".csv"),
    row_names = TRUE
  )
}
calibration_tbl <- do.call(rbind, calibration)
write_out(calibration_tbl, "calibration.csv")

# Floor of the permutation p-value and the BH condition for the genes
# at the floor: all of them pass iff n_floor >= m / (fdr (n_perm + 1)).
floor_tbl <- if (gate_test == "welch_perm") {
  do.call(
    rbind,
    lapply(times, function(tm) {
      r <- tests[[tm]]
      p <- r[[paste0(gate_test, "_pval")]]
      p <- p[!is.na(p)]
      data.frame(
        time_point = tm,
        genes_tested = length(p),
        p_floor = 1 / (n_perm + 1),
        genes_at_floor = sum(p <= 1 / (n_perm + 1) + 1e-12),
        floor_genes_needed = length(p) / (fdr * (n_perm + 1)),
        genes_passing = sum(r[[gate_pass]], na.rm = TRUE),
        stringsAsFactors = FALSE
      )
    })
  )
}
# Estimated FDR of the floor set with pi0 = 1: a null gene lands at the
# floor with probability 1 / (B + 1), so about m / (B + 1) null genes are
# expected there.
if (!is.null(floor_tbl)) {
  floor_tbl$floor_fdr_estimate <- floor_tbl$genes_tested *
    floor_tbl$p_floor /
    floor_tbl$genes_at_floor
  write_out(floor_tbl, "permutation_floor.csv")
}

panel <- unique(unlist(lapply(ranked, function(res) res$gene[res$selected])))
saveRDS(
  list(
    tests = tests,
    ranked = ranked,
    tau_all = tau_all,
    tau_gated = tau_gated,
    calibration = calibration_tbl,
    null_tests = null_tests,
    permutation_floor = floor_tbl,
    panel = panel,
    sf = sf
  ),
  file.path(out_dir, "cross_cell.rds")
)
# Counts the book table reads. The gene-level RDS stays out of git.
counts <- do.call(rbind, lapply(names(ranked), function(tm) {
  d <- ranked[[tm]]
  cal <- calibration_tbl[
    calibration_tbl$time_point == tm & calibration_tbl$level == 0.05 &
      calibration_tbl$test == gate_test,
  ]
  if (nrow(cal) != 1L) {
    stop("cross_cell.csv expects one level-0.05 calibration row at ", tm)
  }
  data.frame(
    time_point = tm,
    n_pass_presence = sum(d$pass_presence),
    n_pass_fdr = sum(d$pass_fdr, na.rm = TRUE),
    n_selected = sum(d$selected),
    fraction_below = cal$fraction_below,
    stringsAsFactors = FALSE
  )
}))
write_out(counts, "cross_cell.csv")
message("Selected genes, any time: ", length(panel))
