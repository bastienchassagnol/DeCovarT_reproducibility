# OPENBLAS_NUM_THREADS=1 Rscript --no-save --no-restore \
#   scripts/04_11_stats_reference_log_odds.R cores=13
#
# Arguments: reference=suppinger,ps2024_knowledge_wg,ps2024_spillover_wg
#            cores=6
#
# Early pulse against control (Figure 4 j): change of the log odds
# log{p / (1 - p)} of every cell type, with its 95% profile likelihood-ratio
# interval (and the Wald interval of SI Figure b), for each single-cell reference. The group fits are those stored by
# scripts/04_07_stats_reference_ilr.R (Gaussian approximation of each bulk
# likelihood, one between-batch variance per arm); no bulk likelihood is
# evaluated here. contrast_log_odds() of R/04_07_stats_reference_ilr.R.
#
# Output, output/early_wnt_inference/references/<reference>/:
#   contrasts_log_odds.csv, columns of contrasts_ilr.csv plus
#   shift_share, distance between the estimates of the two routes, as a share
#     of the half-width of the hybrid interval;
#   min_deviance, lowest deviance met on the way (must not be below zero).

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
  ilr <- utils::read.csv(file.path(dir, "contrasts_ilr.csv"), fileEncoding = "UTF-8")
  out <- list()
  for (path in list.files(dir, "^groups_.*[.]rds$", full.names = TRUE)) {
    tm <- sub("^groups_(.*)[.]rds$", "\\1", basename(path))
    groups <- readRDS(path)
    stored <- ilr[ilr$time == tm & ilr$method == "profile", ]
    both <- lapply(c(gaussian = "gaussian", hybrid = "hybrid"), function(route) {
      r <- contrast_log_odds(groups[[route]], cores = cores)
      cbind(reference = reference, time = tm, route = route, r,
        stored[stored$route == route, c("parts", "dropped")][1L, ], row.names = NULL)
    })
    # With two parts the log odds are sqrt(2) times the ILR pivot, and the
    # deviance has a closed form given the variances: it must equal the cut-off
    # at both ends.
    if (nrow(both$hybrid) == 2L) {
      for (route in names(both)) {
        r <- both[[route]][1L, ]
        pivot <- stored$estimate[stored$route == route & stored$cell_type == r$cell_type]
        ends <- vapply(c(r$lower, r$upper), function(v) deviance_two_parts(groups[[route]], v), 0)
        stopifnot(all.equal(r$estimate, sqrt(2) * pivot, tolerance = 1e-6),
          abs(ends - stats::qchisq(0.95, 1)) < 0.01)
      }
      message("two-part check holds: ", reference, " ", tm)
    }
    shift <- abs(both$gaussian$estimate - both$hybrid$estimate) /
      ((both$hybrid$upper - both$hybrid$lower) / 2)
    wald <- lapply(names(both), function(route) {
      r <- wald_log_odds(groups[[route]])
      if (!is.null(r)) {
        cbind(both[[route]][c("reference", "time", "route")], r,
          both[[route]][c("parts", "dropped")], shift_share = NA_real_)
      }
    })
    out <- c(out, lapply(both, function(r) cbind(r, shift_share = shift)), wald)
  }
  out <- do.call(rbind, unname(out))
  stopifnot(out$min_deviance[out$method == "profile"] > -1e-3)
  utils::write.csv(out, file.path(dir, "contrasts_log_odds.csv"), row.names = FALSE,
    fileEncoding = "UTF-8")
}
