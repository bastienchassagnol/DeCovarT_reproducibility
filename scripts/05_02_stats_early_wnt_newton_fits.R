# mkdir -p logs
# OPENBLAS_NUM_THREADS=1 setsid nohup Rscript --no-save --no-restore \
#   scripts/05_02_stats_early_wnt_newton_fits.R \
#   > "logs/05_02_early_wnt_newton_fits_$(date +%F).log" 2>&1 &
#
# Optional arguments: times=48h,72h,96h  workers=6
#
# Newton refits of the 36 Suppinger bulks (3 standard-Wnt + 3 early-Wnt
# replicates at 48, 72 and 96 h) at the selected shrinkage level of the
# Welch panel (lambda_selection.csv, family "shrinkage", selected by the
# summed profile likelihood: 0.1, 0.5, 0.5), keeping what the stored
# sweep dropped: rho, vcov_rho (inverse observed profile Hessian, Schur
# complement over c and phi), vcov, the scales and the log-likelihood.
# Newton starts at the stored L-BFGS-B estimate of the same sample and
# level (newton_warm of chapter 4, which reached the six-start optimum
# in every 48 h and 72 h fit). The expected-information covariance of
# rho is computed at the Newton estimate as a check.
#
# Inputs: output/grn/plugin/moments_<time>_welch.rds,
#   output/deconvolution/lambda_selection.csv,
#   output/deconvolution/fits/<time>/shrinkage.rds,
#   data/raw/GSE229386_AllHTSeqCountsWithGeneNames.txt.gz,
#   output/feature_selection/tier_01/scored_slots.rds
# Outputs: output/early_wnt_inference/fits_newton_<time>.rds (one list
#   per sample), output/early_wnt_inference/estimates_newton.csv

root <- here::here()
suppressPackageStartupMessages(library(Matrix))
source(file.path(root, "R", "02_00_utils.R"))
source(file.path(root, "R", "02_01_stats_quality_control.R"))
source(file.path(root, "R", "03_01_stats_covariance_estimation.R"))
source(file.path(root, "R", "04_01_stats_deconvolution.R"))

cli <- commandArgs(trailingOnly = TRUE)
cli_value <- function(key, default) {
  hit <- grep(paste0("^", key, "="), cli, value = TRUE)
  if (length(hit) == 0L) {
    return(default)
  }
  strsplit(sub(paste0("^", key, "="), "", hit[[1L]]), ",", fixed = TRUE)[[1L]]
}
run_times <- cli_value("times", c("48h", "72h", "96h"))
n_workers <- as.integer(cli_value("workers", "6"))
gene_set <- "welch"

dirs <- reference_dirs("suppinger", root)
out_dir <- file.path(root, "output", "early_wnt_inference")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
progress <- file.path(out_dir, "progress.tsv")

lsel <- utils::read.csv(file.path(dirs$deconvolution, "lambda_selection.csv"))
lsel <- lsel[lsel$gene_set == gene_set & lsel$family == "shrinkage" &
  lsel$selected_profile %in% c(TRUE, "TRUE"), ]
htseq <- read_bulk_htseq(file.path(
  root, "data", "raw", "GSE229386_AllHTSeqCountsWithGeneNames.txt.gz"
))
design <- bulk_sample_design(colnames(htseq$counts))
slots <- readRDS(file.path(dirs$tier_01, "scored_slots.rds"))

for (tm in run_times) {
  out_path <- file.path(out_dir, paste0("fits_newton_", tm, ".rds"))
  if (file.exists(out_path)) {
    message("Skip ", tm, ": ", out_path, " exists.")
    next
  }
  # Both arms select the same level on the Welch panel; one reference.
  lambda <- unique(lsel$tuning[lsel$time == tm])
  stopifnot(length(lambda) == 1L, !is.na(lambda))
  moments <- readRDS(file.path(dirs$plugin, paste0("moments_", tm, "_", gene_set, ".rds")))
  genes <- moments$genes
  mu <- moments$mu
  sigma <- build_sigma(moments, "shrinkage", lambda = lambda)
  bulk <- bulk_symbol_counts(htseq, slots$shared, genes)[genes, , drop = FALSE]
  samples <- design$sample_id[design$time == tm]
  start <- readRDS(file.path(dirs$deconvolution, "fits", tm, "shrinkage.rds"))$estimates
  start <- start[start$gene_set == gene_set & abs(start$tuning - lambda) < 1e-9 &
    start$family == "shrinkage", ]
  log_progress(progress, "plan", paste("newton", tm), length(samples), lambda, length(genes))
  fits <- parallel::mclapply(samples, function(sid) {
    t0 <- proc.time()[["elapsed"]]
    s <- start[start$sample_id == sid, ]
    p0 <- stats::setNames(s$proportion, s$cell_type)[colnames(mu)]
    y <- as.numeric(bulk[, sid])
    fit <- tryCatch(
      DeCovarT::deconvolute_single_cell(y, mu, sigma, optimiser = "newton",
        initial_p = DeCovarT:::starting_simplex(ncol(mu), p0, colnames(mu))),
      error = function(e) e
    )
    if (inherits(fit, "error")) {
      fit <- DeCovarT::deconvolute_single_cell(y, mu, sigma, optimiser = "newton",
        initial_p = "lbfgsb")
    }
    expected <- tryCatch(
      DeCovarT::expected_vcov_single_cell(fit$p, y, mu, sigma)$vcov_rho,
      error = function(e) NULL
    )
    res <- list(
      sample_id = sid, time = tm, lambda = lambda,
      arm = design$arm[design$sample_id == sid],
      p = fit$p, rho = fit$rho, vcov_rho = fit$vcov_rho, vcov = fit$vcov,
      vcov_rho_expected = expected, vcov_nuisance = fit$vcov_nuisance,
      mean_scale = fit$mean_scale, variance_scale = fit$variance_scale,
      loglik = fit$loglik, convergence = fit$convergence,
      message = fit$message, p_lbfgsb = p0,
      elapsed_sec = proc.time()[["elapsed"]] - t0
    )
    log_progress(progress, "done", paste("newton", tm, sid),
      round(res$elapsed_sec), res$loglik)
    res
  }, mc.cores = min(n_workers, length(samples)), mc.preschedule = FALSE)
  names(fits) <- samples
  bad <- vapply(fits, inherits, logical(1), "try-error")
  if (any(bad)) {
    stop("Failed fits at ", tm, ": ", paste(samples[bad], collapse = ", "))
  }
  saveRDS(fits, out_path)
}

est <- do.call(rbind, lapply(run_times, function(tm) {
  fits <- readRDS(file.path(out_dir, paste0("fits_newton_", tm, ".rds")))
  do.call(rbind, lapply(fits, function(f) {
    se <- if (is.matrix(f$vcov)) sqrt(pmax(diag(f$vcov), 0)) else NA_real_
    data.frame(
      time = f$time, sample_id = f$sample_id, arm = f$arm, lambda = f$lambda,
      cell_type = names(f$p), p_newton = as.numeric(f$p), se_newton = se,
      p_lbfgsb = as.numeric(f$p_lbfgsb[names(f$p)]), loglik = f$loglik,
      convergence = f$convergence, stringsAsFactors = FALSE
    )
  }))
}))
utils::write.csv(est, file.path(out_dir, "estimates_newton.csv"), row.names = FALSE,
  fileEncoding = "UTF-8")
log_progress(progress, "done", "newton all")
writeLines(capture.output(sessionInfo()), file.path(out_dir, "session_info_newton.txt"))
