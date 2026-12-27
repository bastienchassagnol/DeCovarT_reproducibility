# OPENBLAS_NUM_THREADS=1 Rscript --no-save --no-restore \
#   scripts/04_11_stats_reference_log_odds.R cores=13
#
# Arguments: reference=suppinger,ps2024_knowledge_wg,ps2024_spillover_wg
#            cores=6
#
# Early pulse against control (Figure 4 j): change of the log odds
# log{p / (1 - p)} of every cell type, with its 95% profile likelihood-ratio
# interval and its Wald interval, for each single-cell reference
# (DeCovarT::contrast_composition_groups(estimand = "log_odds")). The group
# fits are those stored by scripts/04_07_stats_reference_ilr.R (Gaussian
# approximation of each bulk likelihood, one between-batch variance per arm);
# no bulk likelihood is evaluated here.
#
# Output, output/early_wnt_inference/references/<reference>/:
#   contrasts_log_odds.csv; shift_share, distance between the estimates of the
#     two routes, as a share of the half-width of the hybrid interval.

root <- here::here()
source(file.path(root, "R", "04_07_stats_reference_ilr.R"))
cli <- commandArgs(trailingOnly = TRUE)
cli_value <- function(key, default) {
  hit <- grep(paste0("^", key, "="), cli, value = TRUE)
  if (length(hit) == 0L) {
    return(default)
  }
  strsplit(sub(paste0("^", key, "="), "", hit[[1L]]), ",", fixed = TRUE)[[1L]]
}
references <- cli_value("reference", c("suppinger", "ps2024_knowledge_wg", "ps2024_spillover_wg"))
cores <- as.integer(cli_value("cores", "6"))

for (reference in references) {
  dir <- file.path(root, "output", "early_wnt_inference", "references", reference)
  out <- list()
  for (path in list.files(dir, "^groups_.*[.]rds$", full.names = TRUE)) {
    tm <- sub("^groups_(.*)[.]rds$", "\\1", basename(path))
    groups <- readRDS(path)
    inputs <- readRDS(file.path(dir, paste0("inputs_", tm, ".rds")))
    interval <- function(route, method) {
      cbind(reference = reference, time = tm, route = route,
        DeCovarT::contrast_composition_groups(groups[[route]], method,
          estimand = "log_odds", cores = cores),
        parts = paste(inputs$types, collapse = "; "),
        dropped = paste(inputs$dropped, collapse = "; "), row.names = NULL)
    }
    routes <- c(gaussian = "gaussian", hybrid = "hybrid")
    both <- lapply(routes, interval, method = "profile")
    # With two parts the deviance has a closed form given the variances: it must
    # equal the cut-off at both ends.
    if (nrow(both$hybrid) == 2L) {
      for (route in routes) {
        r <- both[[route]][1L, ]
        ends <- vapply(c(r$lower, r$upper), function(v) deviance_two_parts(groups[[route]], v), 0)
        stopifnot(abs(ends - stats::qchisq(0.95, 1)) < 0.02)
      }
      message("two-part check holds: ", reference, " ", tm)
    }
    shift <- abs(both$gaussian$estimate - both$hybrid$estimate) /
      ((both$hybrid$upper - both$hybrid$lower) / 2)
    wald <- lapply(routes, function(route) {
      cbind(interval(route, "wald"), shift_share = NA_real_)
    })
    out <- c(out, lapply(both, function(r) cbind(r, shift_share = shift)), wald)
  }
  out <- do.call(rbind, unname(out))
  utils::write.csv(out, file.path(dir, "contrasts_log_odds.csv"), row.names = FALSE,
    fileEncoding = "UTF-8")
}
