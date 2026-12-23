# Rscript --no-save --no-restore scripts/04_06_stats_pijuan_summary.R
#
# Deconvolution of the Suppinger bulks with the Pijuan-Sala references,
# against the Suppinger reference (proof of concept). Reads the
# proportions_long.csv of each run of scripts/04_01_stats_deconvolution.R
# (Welch panel) and keeps one variant per method:
#   DeCovarT shrinkage   free scales, level by the summed bulk likelihood
#   DeCovarT factor      rank 12, free scales
#   Diagonal likelihood  DeCovarT at lambda = 1 (no gene-gene covariance)
#   15 comparators       DeMixSC wNNLS for DeMixSC (not the aligned variant)
# Each estimate is scored against the Suppinger scored-cell fractions of
# its time (standard-Wnt replicates only) on the union of the classes:
# an atlas class with no scored Suppinger cell is observed at zero, and a
# Suppinger type the reference cannot estimate (pluripotency states) is
# estimated at zero.
#
# Outputs, output/references/pijuan_sala/:
#   pijuan_estimates.csv  estimates of both protocols, zero-filled
#   pijuan_metrics.csv    one row per method x reference x CTL replicate
#   pijuan_summary.csv    means per method x reference x time, with the
#                         spill-over mass and the share no class can carry

root <- here::here()
source(file.path(root, "R", "02_00_utils.R"))
source(file.path(root, "R", "04_01_stats_deconvolution.R"))

refs <- c(
  "suppinger",
  "ps2019_knowledge",
  "ps2019_spillover",
  "ps2024_knowledge",
  "ps2024_spillover",
  # Figure 4 j, k: same tier (i) draw, Suppinger gate (wg) or Suppinger panel (fixed)
  "ps2024_knowledge_wg",
  "ps2024_spillover_wg",
  "ps2024_knowledge_fixed",
  "ps2024_spillover_fixed"
)
time_levels <- c("48h", "72h", "96h")
shared_dir <- file.path(root, "output", "references", "pijuan_sala")
dir.create(shared_dir, recursive = TRUE, showWarnings = FALSE)

comparators <- c(
  "BayesPrism",
  "CIBERSORT",
  "DICEPro (K + 1)",
  "DECALS",
  "DeMixSC wNNLS",
  "DWLS",
  "GLS (feasible)",
  "LSEI",
  "MEAD (pseudo-individuals)",
  "NNLS",
  "ReDeconv",
  "RLM",
  "RNA-Sieve",
  "SCDC",
  "WLS (feasible)"
)
keep_methods <- c(
  stats::setNames(paste(comparators, "| welch"), comparators),
  "DeCovarT shrinkage" = "DeCovarT shrinkage, bulk likelihood | welch",
  "Diagonal likelihood" = "DeCovarT shrinkage: lambda 1.000 | welch",
  "DeCovarT factor (rank 12)" = "DeCovarT factor analysis: rank 12 | welch"
)

suppinger_types <- utils::read.csv(
  file.path(root, "data", "dictionaries", "suppinger_celltype_colours.csv"),
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8"
)$celltypeannotation
observed <- observed_scored_fractions(file.path(
  reference_dirs("suppinger", root)$tier_01,
  "cell_counts.csv"
))

estimates <- do.call(
  rbind,
  lapply(refs, function(ref) {
    path <- file.path(
      reference_dirs(ref, root)$deconvolution,
      "proportions_long.csv"
    )
    if (!file.exists(path)) {
      warning("Missing ", path, "; reference skipped.")
      return(NULL)
    }
    d <- utils::read.csv(path, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
    d <- d[d$method %in% keep_methods, , drop = FALSE]
    d$method <- names(keep_methods)[match(d$method, keep_methods)]
    scored <- utils::read.csv(
      file.path(reference_dirs(ref, root)$tier_01, "cell_counts.csv"),
      stringsAsFactors = FALSE,
      fileEncoding = "UTF-8"
    )
    scored <- scored[scored$scored, , drop = FALSE]
    # Zero-fill: the Suppinger types of a time that the reference lacks.
    grid <- unique(d[, c("method", "sample_id", "time", "arm", "replicate")])
    missing <- do.call(
      rbind,
      lapply(seq_len(nrow(grid)), function(i) {
        g <- grid[i, ]
        types <- setdiff(
          observed$cell_type[observed$time == g$time],
          d$cell_type[d$method == g$method & d$sample_id == g$sample_id]
        )
        if (length(types) == 0L) {
          return(NULL)
        }
        data.frame(
          g,
          cell_type = types,
          proportion = 0,
          estimable = FALSE,
          row.names = NULL
        )
      })
    )
    d <- d[, c(
      "method",
      "sample_id",
      "time",
      "arm",
      "replicate",
      "cell_type",
      "proportion"
    )]
    d$estimable <- TRUE
    d <- rbind(d, missing)
    # A failed fit (NA estimates, e.g. the free-scale start of DeCovarT is
    # limited to 12 classes) is a failure of the whole sample: its zero-filled
    # rows must not be scored on their own.
    failed <- stats::ave(
      is.na(d$proportion) & d$estimable,
      d$method,
      d$sample_id,
      FUN = any
    )
    d$proportion[failed > 0] <- NA_real_
    d$reference <- ref
    d$in_reference <- paste(d$time, d$cell_type) %in%
      paste(scored$time_point, scored$cell_type)
    d
  })
)
estimates$suppinger_type <- estimates$cell_type %in% suppinger_types
utils::write.csv(
  estimates,
  file.path(shared_dir, "pijuan_estimates.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# Metrics on the standard-Wnt replicates, union of classes.
standard <- estimates[estimates$arm == "standard", , drop = FALSE]
obs_full <- unique(standard[, c("time", "cell_type")])
obs_full$observed <- observed$observed[match(
  paste(obs_full$time, obs_full$cell_type),
  paste(observed$time, observed$cell_type)
)]
obs_full$observed[is.na(obs_full$observed)] <- 0
metrics <- do.call(
  rbind,
  lapply(split(standard, standard$reference), function(d) {
    m <- benchmark_metrics(d, obs_full)
    m$reference <- d$reference[[1L]]
    m
  })
)
utils::write.csv(
  metrics,
  file.path(shared_dir, "pijuan_metrics.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

spill <- stats::aggregate(
  proportion ~ reference + method + time + sample_id,
  data = transform(standard, proportion = proportion * !suppinger_type),
  FUN = sum
)
names(spill)[names(spill) == "proportion"] <- "spillover_mass"
lost <- do.call(
  rbind,
  lapply(split(standard, standard$reference), function(d) {
    out <- stats::aggregate(
      in_reference ~ time + cell_type,
      data = d,
      FUN = function(x) any(x)
    )
    out <- out[!out$in_reference, , drop = FALSE]
    share <- observed$observed[match(
      paste(out$time, out$cell_type),
      paste(observed$time, observed$cell_type)
    )]
    data.frame(
      reference = d$reference[[1L]],
      time = time_levels,
      observed_not_estimable = vapply(
        time_levels,
        function(tm) sum(share[out$time == tm], na.rm = TRUE),
        0
      ),
      types_not_estimable = vapply(
        time_levels,
        function(tm) {
          paste(out$cell_type[out$time == tm & !is.na(share)], collapse = "; ")
        },
        ""
      )
    )
  })
)
summary <- merge(
  stats::aggregate(
    cbind(rmse, aitchison, pearson) ~ reference + method + time,
    data = metrics,
    FUN = mean,
    na.action = stats::na.pass
  ),
  stats::aggregate(
    spillover_mass ~ reference + method + time,
    data = spill,
    FUN = mean
  )
)
summary <- merge(summary, lost, all.x = TRUE)
fails <- stats::aggregate(
  rmse ~ reference + method + time,
  data = transform(metrics, rmse = !is.finite(rmse)),
  FUN = sum
)
names(fails)[names(fails) == "rmse"] <- "failed_replicates"
summary <- merge(summary, fails, all.x = TRUE)
summary <- summary[order(summary$time, summary$reference, summary$rmse), ]
utils::write.csv(
  summary,
  file.path(shared_dir, "pijuan_summary.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)
print(
  summary[, c(
    "reference",
    "time",
    "method",
    "rmse",
    "aitchison",
    "spillover_mass"
  )],
  digits = 3
)
