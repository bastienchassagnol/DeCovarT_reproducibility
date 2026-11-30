# mkdir -p logs
# OPENBLAS_NUM_THREADS=1 setsid nohup Rscript --no-save --no-restore \
#   scripts/05_06_stats_nuisance_profile.R \
#   > "logs/05_06_nuisance_profile_$(date +%F).log" 2>&1 &
#
# Optional arguments: times=48h,72h,96h  workers=2
#
# 95% profile likelihood intervals for the two per-bulk nuisance scales
# that the composition fit maximises in closed form:
#   phi_i  covariance scale
#   a_i    capture ratio, phi_i / c_i
# At a trial value of one scale the bulk log-likelihood is maximised over
# the composition and over the other scale. A value is inside the interval
# when 2 * (maximised log-likelihood - profiled log-likelihood) is at most
# the 95% point of chi-square with 1 degree of freedom.
# c at fixed composition and fixed a solves a quadratic (phi = a * c).
# c at fixed composition and free phi is the GLS coefficient, which does
# not depend on phi. The composition step is a Newton fit at those scales.
#
# Inputs: output/early_wnt_inference/fits_newton_<time>.rds and the same
#   moments, counts and lambda as scripts/05_02_stats_early_wnt_newton_fits.R
# Output: output/early_wnt_inference/nuisance_profile.csv
#   Rows for times not in this run are kept.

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
n_workers <- as.integer(cli_value("workers", "2"))
gene_set <- "welch"
cutoff <- stats::qchisq(0.95, df = 1)

dirs <- reference_dirs("suppinger", root)
out_dir <- file.path(root, "output", "early_wnt_inference")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
progress <- file.path(out_dir, "progress.tsv")
out_csv <- file.path(out_dir, "nuisance_profile.csv")

lsel <- utils::read.csv(file.path(dirs$deconvolution, "lambda_selection.csv"))
lsel <- lsel[lsel$gene_set == gene_set & lsel$family == "shrinkage" &
  lsel$selected_profile %in% c(TRUE, "TRUE"), ]
htseq <- read_bulk_htseq(file.path(
  root, "data", "raw", "GSE229386_AllHTSeqCountsWithGeneNames.txt.gz"
))
slots <- readRDS(file.path(dirs$tier_01, "scored_slots.rds"))

# c given p and a, with phi = a * c. Quadratic from d ell / d c = 0.
c_at_fixed_a <- function(p, y, mu, sigma, a) {
  factor <- DeCovarT:::.mixture_factorisation(as.numeric(p), sigma)
  wy <- backsolve(factor$chol, y, transpose = TRUE)
  wm <- backsolve(factor$chol, drop(mu %*% p), transpose = TRUE)
  ywy <- sum(wy * wy)
  mwm <- sum(wm * wm)
  (-length(y) * a + sqrt((length(y) * a)^2 + 4 * mwm * ywy)) / (2 * mwm)
}

# One Newton step at scales rebuilt from the constraint, then a second if
# the composition moved. Returns the profiled log-likelihood.
profile_once <- function(y, mu, sigma, p0, scale_at) {
  p <- p0
  ll <- NA_real_
  scales <- NULL
  for (step in 1:2) {
    scales <- scale_at(p)
    fit <- DeCovarT::deconvolute_single_cell(
      y, mu, sigma,
      mean_scale = scales$mean_scale,
      variance_scale = scales$variance_scale,
      optimiser = "newton",
      initial_p = p
    )
    ll <- fit$loglik
    if (max(abs(fit$p - p)) < 1e-4) {
      p <- fit$p
      break
    }
    p <- fit$p
  }
  # Rebuild the constrained scales at the composition Newton returned.
  scales <- scale_at(p)
  list(
    loglik = DeCovarT::loglik_single_cell(
      p, y, mu, sigma, scales$mean_scale, scales$variance_scale
    ),
    p = p
  )
}

# Lower and upper roots of deviance(theta) = cutoff, on a positive parameter.
profile_bounds <- function(estimate, deviance_at) {
  target <- function(x) deviance_at(x) - cutoff
  bracket <- function(grow) {
    previous <- estimate
    x <- estimate
    for (k in seq_len(12L)) {
      x <- estimate * grow^k
      d <- target(x)
      if (is.na(d)) {
        return(c(NA_real_, NA_real_))
      }
      if (d >= 0) {
        return(sort(c(previous, x)))
      }
      previous <- x
    }
    c(NA_real_, NA_real_)
  }
  # Conditional chi-square width is about 8% at G = 1360; start inside that
  # and widen. grow < 1 searches below the estimate.
  lo <- bracket(0.85)
  hi <- bracket(1 / 0.85)
  lower <- if (anyNA(lo)) NA_real_ else stats::uniroot(target, lo, tol = 1e-4)$root
  upper <- if (anyNA(hi)) NA_real_ else stats::uniroot(target, hi, tol = 1e-4)$root
  c(lower = lower, upper = upper)
}

one_sample <- function(f, y, mu, sigma) {
  p0 <- f$p
  c_hat <- f$mean_scale
  phi_hat <- f$variance_scale
  a_hat <- phi_hat / c_hat
  # The reference is the Newton log-likelihood. Profiling at the fitted
  # scales has to recover it; a shortfall is recorded and the reference
  # stays the Newton value, so a shortfall makes the interval conservative.
  recovered <- profile_once(y, mu, sigma, p0, function(p) {
    list(mean_scale = c_hat, variance_scale = phi_hat)
  })$loglik
  ll_max <- f$loglik
  deviance <- function(ll) 2 * (ll_max - ll)

  phi_bounds <- profile_bounds(phi_hat, function(phi) {
    deviance(profile_once(y, mu, sigma, p0, function(p) {
      sc <- DeCovarT::single_cell_nuisance_scales(y, mu, sigma, p = p)
      list(mean_scale = sc$mean_scale, variance_scale = phi)
    })$loglik)
  })
  a_bounds <- profile_bounds(a_hat, function(a) {
    deviance(profile_once(y, mu, sigma, p0, function(p) {
      c_try <- c_at_fixed_a(p, y, mu, sigma, a)
      list(mean_scale = c_try, variance_scale = a * c_try)
    })$loglik)
  })
  data.frame(
    time = f$time,
    sample_id = f$sample_id,
    arm = f$arm,
    parameter = c("variance_scale", "platform_scale_a"),
    estimate = c(phi_hat, a_hat),
    lower = c(phi_bounds[["lower"]], a_bounds[["lower"]]),
    upper = c(phi_bounds[["upper"]], a_bounds[["upper"]]),
    loglik = ll_max,
    loglik_recovered = recovered,
    stringsAsFactors = FALSE
  )
}

rows <- lapply(run_times, function(tm) {
  fit_path <- file.path(out_dir, paste0("fits_newton_", tm, ".rds"))
  if (!file.exists(fit_path)) {
    stop("Missing ", fit_path)
  }
  lambda <- unique(lsel$tuning[lsel$time == tm])
  stopifnot(length(lambda) == 1L, !is.na(lambda))
  moments <- readRDS(file.path(dirs$plugin, paste0("moments_", tm, "_", gene_set, ".rds")))
  genes <- moments$genes
  mu <- moments$mu
  sigma <- build_sigma(moments, "shrinkage", lambda = lambda)
  bulk <- bulk_symbol_counts(htseq, slots$shared, genes)[genes, , drop = FALSE]
  fits <- readRDS(fit_path)
  log_progress(progress, "plan", paste("nuisance profile", tm), length(fits))
  out <- parallel::mclapply(fits, function(f) {
    t0 <- proc.time()[["elapsed"]]
    row <- one_sample(f, as.numeric(bulk[, f$sample_id]), mu, sigma)
    log_progress(progress, "done", paste("nuisance profile", tm, f$sample_id),
      round(proc.time()[["elapsed"]] - t0))
    row
  }, mc.cores = min(n_workers, length(fits)), mc.preschedule = FALSE)
  bad <- vapply(out, inherits, logical(1), "try-error")
  if (any(bad)) {
    stop("Profile failed at ", tm, ": ", paste(names(fits)[bad], collapse = ", "))
  }
  do.call(rbind, out)
})

fresh <- do.call(rbind, rows)
if (file.exists(out_csv)) {
  old <- utils::read.csv(out_csv, stringsAsFactors = FALSE)
  old <- old[!old$time %in% run_times, , drop = FALSE]
  fresh <- rbind(old, fresh)
}
utils::write.csv(fresh, out_csv, row.names = FALSE, fileEncoding = "UTF-8")
log_progress(progress, "done", "nuisance profile", paste(run_times, collapse = ","))
