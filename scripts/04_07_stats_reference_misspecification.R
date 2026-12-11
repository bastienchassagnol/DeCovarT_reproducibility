# Rscript --no-save --no-restore scripts/04_07_stats_reference_misspecification.R
#
# Reference misspecification of the Suppinger deconvolution (Figure 4 j):
# error of every method with the Suppinger reference and with the
# Pijuan-Sala references, split into the part that no estimate summing to
# one can avoid and the rest. Reads pijuan_estimates.csv of
# scripts/04_06_stats_pijuan_summary.R (standard-Wnt replicates).
#
# Evaluation classes at a time, the same for every reference:
#   - each scored Suppinger type outside the three pluripotency states;
#   - "Pluripotency (merged)": naive, exiting-naive and ectopic
#     pluripotency, which no atlas class carries; DICEPro's unknown
#     component is counted here;
#   - "Other classes": every other estimated class (atlas-only classes and
#     Suppinger types with no scored cell at that time), truth 0.
# With C classes and a set M of classes the method cannot estimate (true
# masses a_k, A = sum a_k), the smallest RMSE of an estimate on the simplex
# is LB = sqrt((sum a_k^2 + A^2 / (C - |M|)) / C); for one missing class
# this is a / sqrt(C - 1) (ledger check V60i). The avoidable RMSE is
# sqrt(RMSE^2 - LB^2).
#
# Outputs, output/references/pijuan_sala/:
#   misspecification_metrics.csv  one row per method x reference x replicate
#   misspecification_summary.csv  means over the three replicates
#   misspecification_classes.csv  signed error per evaluation class

root <- here::here()
source(file.path(root, "R", "02_00_utils.R"))
source(file.path(root, "R", "04_01_stats_deconvolution.R"))

shared_dir <- file.path(root, "output", "references", "pijuan_sala")
est <- utils::read.csv(file.path(shared_dir, "pijuan_estimates.csv"),
  stringsAsFactors = FALSE, fileEncoding = "UTF-8")
est <- est[est$arm == "standard", , drop = FALSE]
observed <- observed_scored_fractions(file.path(
  reference_dirs("suppinger", root)$tier_01, "cell_counts.csv"))
pluri <- c("Naïve pluripotency", "Exiting naïve pluripotency", "Ectopic pluripotency")
merged <- "Pluripotency (merged)"
other <- "Other classes"
unknown_methods <- "DICEPro (K + 1)"

# Smallest RMSE on the simplex when the classes in `missing` are fixed at 0.
rmse_bound <- function(truth, missing) {
  C <- length(truth)
  a <- truth[missing]
  if (!length(a) || sum(a) == 0) {
    return(0)
  }
  sqrt((sum(a^2) + sum(a)^2 / (C - length(a))) / C)
}
# Self-check: the bound is reached by spreading the missing mass evenly.
local({
  truth <- c(0.5, 0.3, 0.2, 0)
  e <- c(0, 0.3 + 0.5 / 3, 0.2 + 0.5 / 3, 0.5 / 3)
  stopifnot(abs(sqrt(mean((e - truth)^2)) - rmse_bound(truth, 1L)) < 1e-12,
    abs(rmse_bound(truth, 1L) - 0.5 / sqrt(3)) < 1e-12)
})

keys <- unique(est[, c("method", "reference", "sample_id", "time", "replicate")])
per_sample <- lapply(seq_len(nrow(keys)), function(k) {
  key <- keys[k, ]
  d <- est[est$method == key$method & est$reference == key$reference &
    est$sample_id == key$sample_id, , drop = FALSE]
  if (anyNA(d$proportion)) {
    return(NULL)
  }
  obs <- observed[observed$time == key$time, ]
  named <- setdiff(obs$cell_type, pluri)
  has_pluri <- any(obs$cell_type %in% pluri)
  classes <- c(named, if (has_pluri) merged, other)
  truth <- stats::setNames(numeric(length(classes)), classes)
  truth[named] <- obs$observed[match(named, obs$cell_type)]
  if (has_pluri) truth[merged] <- sum(obs$observed[obs$cell_type %in% pluri])
  value <- stats::setNames(d$proportion, d$cell_type)
  estimable <- stats::setNames(d$estimable, d$cell_type)
  estimate <- stats::setNames(numeric(length(classes)), classes)
  estimate[named] <- ifelse(named %in% names(value), value[named], 0)
  in_pluri <- names(value) %in% c(pluri, "Unknown")
  if (has_pluri) estimate[merged] <- sum(value[in_pluri])
  estimate[other] <- sum(value[!names(value) %in% c(named, pluri, "Unknown")])
  if (!has_pluri && "Unknown" %in% names(value)) {
    estimate[other] <- estimate[other] + value[["Unknown"]]
  }
  can <- stats::setNames(rep(TRUE, length(classes)), classes)
  can[named] <- named %in% names(estimable) & estimable[named] %in% TRUE
  if (has_pluri) {
    can[merged] <- key$method %in% unknown_methods ||
      any(estimable[intersect(pluri, names(estimable))] %in% TRUE)
  }
  stopifnot(abs(sum(truth) - 1) < 1e-8, abs(sum(estimate) - 1) < 1e-6)
  err <- estimate - truth
  rmse <- sqrt(mean(err^2))
  lb <- rmse_bound(truth, which(!can))
  stopifnot(lb <= rmse + 1e-9)
  list(
    metrics = data.frame(key, classes = length(classes),
      missing_classes = paste(classes[!can], collapse = "; "),
      missing_mass = sum(truth[!can]), other_mass = unname(estimate[other]),
      rmse = rmse, lower_bound = lb, avoidable = sqrt(max(rmse^2 - lb^2, 0)),
      stringsAsFactors = FALSE, row.names = NULL),
    classes = data.frame(key, class = classes, truth = unname(truth),
      estimate = unname(estimate), error = unname(err), estimable = unname(can),
      stringsAsFactors = FALSE, row.names = NULL)
  )
})
per_sample <- Filter(Negate(is.null), per_sample)
metrics <- do.call(rbind, lapply(per_sample, `[[`, "metrics"))
classes <- do.call(rbind, lapply(per_sample, `[[`, "classes"))
summary <- stats::aggregate(
  cbind(rmse, lower_bound, avoidable, missing_mass, other_mass) ~ method + reference + time,
  metrics, mean)
summary$replicates <- stats::aggregate(rmse ~ method + reference + time, metrics, length)$rmse
write_out <- function(x, name) {
  utils::write.csv(x, file.path(shared_dir, name), row.names = FALSE, fileEncoding = "UTF-8")
}
write_out(metrics, "misspecification_metrics.csv")
write_out(summary, "misspecification_summary.csv")
write_out(classes, "misspecification_classes.csv")
message("Rows: ", nrow(metrics), " (", length(unique(metrics$method)), " methods, ",
  length(unique(metrics$reference)), " references)")
print(stats::aggregate(cbind(rmse, lower_bound, avoidable) ~ reference + time, summary, median))
