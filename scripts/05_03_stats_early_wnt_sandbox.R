# OPENBLAS_NUM_THREADS=1 setsid nohup Rscript --no-save --no-restore \
#   scripts/05_03_stats_early_wnt_sandbox.R \
#   > "logs/05_03_early_wnt_sandbox_$(date +%F).log" 2>&1 &
#
# Arguments: cores=<half the cores>  n_sub=200
#
# Accuracy and cost of the two integrals of the early-Wnt group model
# (chapter 5, #sec-ewnt-sandbox), on the Newton refits of 05_02:
#   A. the logistic-normal mean composition pi = E psi(beta + sd eps), by
#      Gauss-Hermite (tensor), Halton QMC, Monte Carlo and the
#      second-order delta method, against QMC with 2^16 points;
#   B. the integrated profile likelihood of one bulk,
#      log int exp(l*(rho) - l*(rho_hat)) phi(rho; m, tau^2 I) d rho,
#      by the Gaussian closed form (quadratic l*), Laplace at the mode of
#      the integrand, adaptive Gauss-Hermite and QMC importance sampling
#      on N(rho_hat, U), against QMC with 2^14 points; on a random subset
#      of n_sub genes (refitted) at 72 h (d = 2) and 96 h (d = 4), and on
#      the full Welch panel at 72 h for the cheap rules.
# The rule for the full panel is the cheapest node set whose largest
# error on the subset is below 0.05 log-likelihood units
# (sandbox_choice.csv), read by 05_04.
#
# Outputs (output/early_wnt_inference/): sandbox_mean.csv,
#   sandbox_marginal.csv, sandbox_choice.csv

root <- here::here()
suppressPackageStartupMessages(library(Matrix))
source(file.path(root, "R", "02_00_utils.R"))
source(file.path(root, "R", "02_01_stats_quality_control.R"))
source(file.path(root, "R", "03_01_stats_covariance_estimation.R"))
source(file.path(root, "R", "04_01_stats_deconvolution.R"))

cli <- commandArgs(trailingOnly = TRUE)
cli_value <- function(key, default) {
  hit <- grep(paste0("^", key, "="), cli, value = TRUE)
  if (length(hit) == 0L) default else sub(paste0("^", key, "="), "", hit[[1L]])
}
cores <- as.integer(cli_value("cores", floor(parallel::detectCores() / 2)))
n_sub <- as.integer(cli_value("n_sub", "200"))
seed <- 20261128L
out_dir <- file.path(root, "output", "early_wnt_inference")
progress <- file.path(out_dir, "progress.tsv")
dirs <- reference_dirs("suppinger", root)
tol <- 0.05

timed <- function(expr, reps = 1L) {
  t0 <- proc.time()[["elapsed"]]
  for (r in seq_len(reps)) val <- eval.parent(substitute(expr))
  list(value = val, sec = (proc.time()[["elapsed"]] - t0) / reps)
}

# A. Mean composition ---------------------------------------------------------
mean_rows <- list()
for (tm in c("72h", "96h")) {
  fits <- readRDS(file.path(out_dir, paste0("fits_newton_", tm, ".rds")))
  # Firth estimate for a bulk whose Newton fit is on a face.
  # Floored composition for a bulk whose Newton fit is on a face.
  rho <- do.call(rbind, lapply(fits, function(f) {
    if (is.matrix(f$vcov_rho) && all(is.finite(f$vcov_rho))) {
      return(f$rho)
    }
    pf <- pmax(f$p, 1e-4)
    DeCovarT::isometric_log_ratio(pf / sum(pf))
  }))
  d <- ncol(rho)
  V <- DeCovarT::helmert_basis(d + 1L)
  for (arm_loc in list(colMeans(rho[1:3, , drop = FALSE]), colMeans(rho[4:6, , drop = FALSE]))) {
    for (tau in c(0.25, 0.5, 1, 2)) {
      sdv <- rep(tau, d)
      ref <- DeCovarT:::.mean_comp_diag(arm_loc, sdv,
        DeCovarT::standard_normal_nodes(d, "qmc", n_draws = 2^16, seed = seed), V)
      rules <- c(
        lapply(c(3L, 5L, 7L, 9L), function(o) list(method = "gauss_hermite", order = o, n = o^d)),
        lapply(c(64L, 256L, 1024L, 4096L), function(n) list(method = "qmc", order = 0L, n = n)),
        lapply(c(64L, 256L, 1024L, 4096L), function(n) list(method = "mc", order = 0L, n = n))
      )
      for (r in rules) {
        nd <- DeCovarT::standard_normal_nodes(d, r$method, order = r$order, n_draws = r$n, seed = seed)
        tt <- timed(DeCovarT:::.mean_comp_diag(arm_loc, sdv, nd, V), reps = 20L)
        mean_rows[[length(mean_rows) + 1L]] <- data.frame(time = tm, d = d, tau = tau,
          method = r$method, order = r$order, n_nodes = nrow(nd$nodes),
          error = max(abs(tt$value - ref)), sec = tt$sec)
      }
      h <- DeCovarT::hessian_isometric_logistic(arm_loc, V)
      tt <- timed(DeCovarT::isometric_logistic(arm_loc, V) +
        0.5 * vapply(seq_len(d + 1L), function(i) sum(diag(h[, , i])) * tau^2, numeric(1)), reps = 20L)
      mean_rows[[length(mean_rows) + 1L]] <- data.frame(time = tm, d = d, tau = tau,
        method = "delta2", order = 0L, n_nodes = 1L, error = max(abs(tt$value - ref)), sec = tt$sec)
    }
  }
}
utils::write.csv(do.call(rbind, mean_rows), file.path(out_dir, "sandbox_mean.csv"),
  row.names = FALSE, fileEncoding = "UTF-8")
log_progress(progress, "done", "sandbox mean")

# B. Integrated profile likelihood -------------------------------------------
htseq <- read_bulk_htseq(file.path(root, "data", "raw",
  "GSE229386_AllHTSeqCountsWithGeneNames.txt.gz"))
slots <- readRDS(file.path(dirs$tier_01, "scored_slots.rds"))

log_marginal_nodes <- function(nd, m, tau) {
  z <- sweep(nd$nodes, 2L, m) / tau
  a <- nd$log_weight - 0.5 * ncol(z) * log(2 * pi) - ncol(z) * log(tau) - 0.5 * rowSums(z * z)
  mx <- max(a)
  mx + log(sum(exp(a - mx)))
}
log_marginal_gaussian <- function(rho_hat, U, m, tau) {
  # Quadratic l*: exp(l* - l*(rho_hat)) = (2 pi)^{d/2} |U|^{1/2} phi(rho; rho_hat, U).
  d <- length(m)
  S <- diag(tau^2, d) + U
  r <- rho_hat - m
  0.5 * d * log(2 * pi) + 0.5 * log(det(U)) -
    0.5 * d * log(2 * pi) - 0.5 * log(det(S)) - 0.5 * drop(crossprod(r, solve(S, r)))
}
log_marginal_laplace <- function(prof, ell_hat, m, tau, start) {
  d <- length(m)
  f <- function(r) -(prof(r) - ell_hat - 0.5 * sum((r - m)^2) / tau^2)
  o <- stats::optim(start, f, method = "BFGS")
  h <- stats::optimHess(o$par, f)
  -o$value - 0.5 * d * log(2 * pi) - d * log(tau) + 0.5 * d * log(2 * pi) -
    0.5 * determinant(h)$modulus[[1L]]
}

marg_rows <- list()
for (tm in c("72h", "96h", "72h_full")) {
  full_panel <- tm == "72h_full"
  tt <- sub("_full", "", tm)
  fits <- readRDS(file.path(out_dir, paste0("fits_newton_", tt, ".rds")))
  moments <- readRDS(file.path(dirs$plugin, paste0("moments_", tt, "_welch.rds")))
  sigma <- build_sigma(moments, "shrinkage", lambda = fits[[1L]]$lambda)
  genes <- moments$genes
  if (!full_panel) {
    genes <- withr::with_seed(seed, sort(sample(genes, n_sub)))
  }
  mu <- moments$mu[genes, , drop = FALSE]
  sg <- sigma[genes, genes, , drop = FALSE]
  bulk <- bulk_symbol_counts(htseq, slots$shared, moments$genes)[genes, , drop = FALSE]
  d <- ncol(mu) - 1L
  V <- DeCovarT::helmert_basis(d + 1L)
  rules <- if (full_panel) {
    list(list(method = "gauss_hermite", order = 3L, n = 0L),
      list(method = "gauss_hermite", order = 5L, n = 0L),
      list(method = "gauss_hermite", order = 9L, n = 0L))
  } else {
    c(lapply(c(3L, 5L, 7L), function(o) list(method = "gauss_hermite", order = o, n = 0L)),
      lapply(c(64L, 256L, 1024L), function(n) list(method = "qmc", order = 0L, n = n)),
      list(list(method = "qmc", order = 0L, n = 2^14)))
  }
  log_progress(progress, "plan", paste("sandbox marginal", tm), length(fits), length(genes))
  rows <- parallel::mclapply(names(fits), function(sid) {
    y <- as.numeric(bulk[, sid])
    if (full_panel) {
      rho_hat <- fits[[sid]]$rho
      U <- fits[[sid]]$vcov_rho
    } else {
      f <- DeCovarT::deconvolute_single_cell(y, mu, sg, optimiser = "newton",
        initial_p = DeCovarT:::starting_simplex(d + 1L, fits[[sid]]$p, colnames(mu)))
      rho_hat <- f$rho
      U <- f$vcov_rho
    }
    if (is.null(U) || any(!is.finite(U))) {
      return(NULL)
    }
    prof <- function(r) DeCovarT::profile_loglik_single_cell_ilr(r, y, mu, sg, V)
    ell_hat <- prof(rho_hat)
    points <- expand.grid(shift = c(0, 1), tau = c(0.1, 0.5))
    nd_list <- lapply(rules, function(r) {
      tt <- timed(DeCovarT::integration_nodes_single_cell(y, mu, sg, rho_hat, U,
        method = r$method, order = max(r$order, 1L), n_draws = max(r$n, 1L), seed = seed))
      list(rule = r, nodes = tt$value, sec = tt$sec)
    })
    out <- list()
    for (k in seq_len(nrow(points))) {
      m <- rho_hat + points$shift[[k]] * sqrt(diag(U))
      tau <- points$tau[[k]]
      vals <- vapply(nd_list, function(x) log_marginal_nodes(x$nodes, m, tau), numeric(1))
      ref <- vals[[length(vals)]]
      lap <- tryCatch(timed(log_marginal_laplace(prof, ell_hat, m, tau, rho_hat)),
        error = function(e) list(value = NA_real_, sec = NA_real_))
      gau <- log_marginal_gaussian(rho_hat, U, m, tau)
      out[[k]] <- rbind(
        data.frame(sample_id = sid, shift = points$shift[[k]], tau = tau,
          method = vapply(nd_list, function(x) x$rule$method, ""),
          order = vapply(nd_list, function(x) x$rule$order, 0L),
          n_nodes = vapply(nd_list, function(x) nrow(x$nodes$nodes), 0L),
          value = vals, reference = ref, sec = vapply(nd_list, `[[`, 0, "sec")),
        data.frame(sample_id = sid, shift = points$shift[[k]], tau = tau,
          method = c("gaussian", "laplace"), order = 0L, n_nodes = c(0L, NA_integer_),
          value = c(gau, lap$value), reference = ref, sec = c(0, lap$sec))
      )
    }
    do.call(rbind, out)
  }, mc.cores = min(cores, length(fits)), mc.preschedule = FALSE)
  rows <- do.call(rbind, rows)
  rows$time <- tt
  rows$panel <- if (full_panel) "full" else paste0("subset_", n_sub)
  rows$genes <- length(genes)
  rows$d <- d
  rows$error <- abs(rows$value - rows$reference)
  marg_rows[[tm]] <- rows
  log_progress(progress, "done", paste("sandbox marginal", tm))
}
marg <- do.call(rbind, marg_rows)
utils::write.csv(marg, file.path(out_dir, "sandbox_marginal.csv"), row.names = FALSE,
  fileEncoding = "UTF-8")

# Rule for the full panel: cheapest node set within tolerance on the subset.
sub <- marg[marg$panel != "full" & marg$n_nodes > 0 & marg$n_nodes < max(marg$n_nodes, na.rm = TRUE), ]
choice <- do.call(rbind, lapply(split(sub, sub$d), function(x) {
  agg <- stats::aggregate(error ~ method + order + n_nodes, x, max)
  agg <- agg[agg$error <= tol, ]
  if (nrow(agg) == 0L) {
    agg <- stats::aggregate(error ~ method + order + n_nodes, x, max)
    agg <- agg[which.min(agg$error), ]
  }
  agg <- agg[order(agg$n_nodes), ][1L, ]
  data.frame(d = x$d[[1L]], method = agg$method, order = agg$order,
    n_draws = ifelse(agg$method == "qmc", agg$n_nodes, 0L), n_nodes = agg$n_nodes,
    max_error = agg$error, tolerance = tol)
}))
choice$n_nodes_full <- ifelse(choice$method == "gauss_hermite", choice$order^choice$d, choice$n_draws)
# shortcut: at most 625 nodes per bulk on the full panel (about 2 h at 96 h); raise if the subset error stays above tolerance.
big <- choice$n_nodes_full > 625
choice[big, c("method", "order", "n_draws")] <- list("gauss_hermite", 5L, 0L)
choice$n_nodes_full[big] <- 5L^choice$d[big]
utils::write.csv(choice, file.path(out_dir, "sandbox_choice.csv"), row.names = FALSE,
  fileEncoding = "UTF-8")
log_progress(progress, "done", "sandbox all")
