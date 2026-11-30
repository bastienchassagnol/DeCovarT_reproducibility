# OPENBLAS_NUM_THREADS=1 setsid nohup Rscript --no-save --no-restore \
#   scripts/05_02_stats_early_wnt_firth_faces.R \
#   > "logs/05_02_early_wnt_firth_faces_$(date +%F).log" 2>&1 &
#
# Arguments: times=48h,72h,96h  workers=6
#
# Bulks whose Newton fit (05_02_stats_early_wnt_newton_fits.R) runs to a
# face of the simplex have a singular profile Hessian: no ILR estimate
# or covariance U_i exists there (vignette 2.2, #sec-sc-tests). For those
# bulks only, the Firth-penalised fit (DeCovarT::fit_firth_single_cell(),
# Jeffreys penalty on the profile information, always interior) gives
# the ILR estimate, and U_i is the inverse of minus the profile Hessian at
# that estimate (the "firth" interval of confint_single_cell()). Stored as
# `firth` inside the fit of the bulk; 05_04 uses it when `vcov_rho` is
# not finite.

root <- here::here()
suppressPackageStartupMessages(library(Matrix))
source(file.path(root, "R", "02_00_utils.R"))
source(file.path(root, "R", "02_01_stats_quality_control.R"))
source(file.path(root, "R", "03_01_stats_covariance_estimation.R"))
source(file.path(root, "R", "04_01_stats_deconvolution.R"))

cli <- commandArgs(trailingOnly = TRUE)
cli_value <- function(key, default) {
  hit <- grep(paste0("^", key, "="), cli, value = TRUE)
  if (length(hit) == 0L) default else strsplit(sub(paste0("^", key, "="), "", hit[[1L]]), ",")[[1L]]
}
run_times <- cli_value("times", c("48h", "72h", "96h"))
n_workers <- as.integer(cli_value("workers", "6"))
dirs <- reference_dirs("suppinger", root)
out_dir <- file.path(root, "output", "early_wnt_inference")
progress <- file.path(out_dir, "progress.tsv")
htseq <- read_bulk_htseq(file.path(root, "data", "raw",
  "GSE229386_AllHTSeqCountsWithGeneNames.txt.gz"))
slots <- readRDS(file.path(dirs$tier_01, "scored_slots.rds"))

on_face <- function(f) !(is.matrix(f$vcov_rho) && all(is.finite(f$vcov_rho)))

for (tm in run_times) {
  path <- file.path(out_dir, paste0("fits_newton_", tm, ".rds"))
  fits <- readRDS(path)
  todo <- names(fits)[vapply(fits, function(f) on_face(f) && is.null(f$firth), logical(1))]
  if (length(todo) == 0L) next
  moments <- readRDS(file.path(dirs$plugin, paste0("moments_", tm, "_welch.rds")))
  mu <- moments$mu
  sigma <- build_sigma(moments, "shrinkage", lambda = fits[[1L]]$lambda)
  bulk <- bulk_symbol_counts(htseq, slots$shared, moments$genes)[moments$genes, , drop = FALSE]
  log_progress(progress, "plan", paste("firth", tm), length(todo))
  res <- parallel::mclapply(todo, function(sid) {
    t0 <- proc.time()[["elapsed"]]
    y <- as.numeric(bulk[, sid])
    fi <- DeCovarT::fit_firth_single_cell(y, mu, sigma)
    h <- DeCovarT::hessian_profile_loglik_single_cell_ilr(fi$rho, y, mu, sigma)
    u <- tryCatch(solve(-h), error = function(e) NULL)
    out <- list(p = fi$coefficients, rho = unname(fi$rho), vcov_rho = u,
      loglik = fi$loglik, convergence = fi$convergence,
      elapsed_sec = proc.time()[["elapsed"]] - t0)
    log_progress(progress, "done", paste("firth", tm, sid), round(out$elapsed_sec))
    out
  }, mc.cores = min(n_workers, length(todo)), mc.preschedule = FALSE)
  names(res) <- todo
  fits <- readRDS(path)
  for (sid in todo) {
    if (!inherits(res[[sid]], "try-error")) fits[[sid]]$firth <- res[[sid]]
  }
  saveRDS(fits, path)
}
log_progress(progress, "done", "firth all")
