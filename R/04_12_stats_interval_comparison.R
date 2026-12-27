# Early pulse against control: 95% intervals of the change of every cell type by
# methods that keep the deconvolution error of each bulk sample and by methods
# that take its estimate as exact (scripts/04_12_stats_interval_comparison.R).
# Every function returns one row per cell type and scale: `cell_type`, `scale`
# ("log_odds" or "proportion"), `estimate`, `lower`, `upper`.

# Estimand of DeCovarT::contrast_composition_groups() on each scale.
model_estimands <- c(log_odds = "log_odds", proportion = "central_proportion")

#' Log odds of every part, for compositions in rows.
log_odds_rows <- function(p) {
  out <- log(p) - log(rowSums(p) - p)
  colnames(out) <- colnames(p)
  out
}

#' Intervals of the two-level model of DeCovarT, both scales, at the centres
#' of the two laws.
#'
#' @param fit A full fit_composition_groups() model.
#' @param method "profile" or "wald".
model_intervals <- function(fit, method, level = 0.95, cores = 1L) {
  do.call(rbind, lapply(names(model_estimands), function(scale) {
    r <- DeCovarT::contrast_composition_groups(fit, method, level = level,
      estimand = model_estimands[[scale]], cores = cores)
    data.frame(cell_type = r$cell_type, scale = scale, r[c("estimate", "lower", "upper")])
  }))
}

#' Profile likelihood-ratio intervals with one threshold per cell type and scale.
#'
#' @param profile Rows of model_intervals(fit, "profile"), the starting bracket.
#' @param threshold Matrix, cell types in rows and scales in columns.
calibrated_intervals <- function(fit, profile, threshold, cores = 1L) {
  ends <- parallel::mclapply(seq_len(nrow(profile)), function(k) {
    r <- profile[k, ]
    j <- match(r$cell_type, fit$cell_types)
    excess <- function(v) {
      l <- DeCovarT:::.profile_contrast(fit, j, v, estimand = model_estimands[[r$scale]])$loglik
      2 * (fit$loglik - l) - threshold[j, r$scale]
    }
    vapply(c(r$lower, r$upper), function(end) {
      step <- end - r$estimate
      outer <- end
      while (excess(outer) < 0) {
        outer <- outer + 0.3 * step
        if (r$scale == "proportion") outer <- max(min(outer, 1 - 1e-6), 1e-6 - 1)
      }
      stats::uniroot(excess, sort(c(r$estimate, outer)), tol = 1e-3 * abs(step))$root
    }, 0)
  }, mc.cores = cores, mc.preschedule = FALSE)
  failed <- vapply(ends, inherits, logical(1), "try-error")
  if (any(failed)) stop("Calibrated interval failed: ", ends[failed][[1L]])
  ends <- do.call(rbind, ends)
  profile$lower <- ends[, 1L]
  profile$upper <- ends[, 2L]
  profile
}

#' Welch t-test and moderated t-test (limma), per cell type.
#'
#' The moderated test follows propeller: linear model on the transformed
#' proportions of all the cell types, variances shrunk to a common prior
#' (robust empirical Bayes, as in propeller, from three cell types on). The log
#' odds need proportions strictly between 0 and 1.
t_intervals <- function(p, group, method = c("welch", "moderated"), level = 0.95) {
  method <- match.arg(method)
  scales <- list(proportion = p)
  if (all(p > 1e-9 & p < 1 - 1e-9)) scales$log_odds <- log_odds_rows(p)
  do.call(rbind, lapply(names(scales), function(scale) {
    x <- scales[[scale]]
    if (method == "welch") {
      r <- t(apply(x, 2L, function(v) {
        tt <- stats::t.test(v[group == 1L], v[group == 0L], conf.level = level)
        c(diff(rev(tt$estimate)), tt$conf.int)
      }))
    } else {
      fit <- limma::eBayes(limma::lmFit(t(x), stats::model.matrix(~group)),
        robust = ncol(x) > 2L)
      half <- stats::qt(1 - (1 - level) / 2, fit$df.total) * sqrt(fit$s2.post) *
        fit$stdev.unscaled[, 2L]
      est <- fit$coefficients[, 2L]
      r <- cbind(est, est - half, est + half)
    }
    data.frame(cell_type = colnames(p), scale = scale, estimate = r[, 1L],
      lower = r[, 2L], upper = r[, 3L], row.names = NULL)
  }))
}

#' Dirichlet regression, one mean composition and one precision per arm.
#'
#' DirichletReg, alternative parametrisation: multinomial-logit means and log
#' precision. Wald intervals by the delta method.
dirichlet_intervals <- function(p, group, level = 0.95) {
  data <- data.frame(group = group)
  data$y <- suppressWarnings(DirichletReg::DR_data(p))
  fit <- DirichletReg::DirichReg(y ~ group | group, data, model = "alternative")
  # With identical samples in an arm its precision has no finite estimate.
  if (!fit$optimization$convergence %in% 1:2) {
    stop("no maximum: ", fit$optimization$message)
  }
  J <- ncol(p)
  # Coefficients of the means: (intercept, group) of every type but the base.
  k <- 2L * (J - 1L)
  base <- fit$base
  theta <- fit$coefficients[seq_len(k)]
  vcov <- fit$vcov[seq_len(k), seq_len(k), drop = FALSE]
  effect <- function(th, scale) {
    b <- matrix(0, 2L, J)
    b[, -base] <- th
    m <- rbind(exp(b[1L, ]), exp(b[1L, ] + b[2L, ]))
    m <- m / rowSums(m)
    if (scale == "log_odds") m <- log_odds_rows(m)
    m[2L, ] - m[1L, ]
  }
  z <- stats::qnorm(1 - (1 - level) / 2)
  do.call(rbind, lapply(c("log_odds", "proportion"), function(scale) {
    est <- effect(theta, scale)
    g <- vapply(seq_len(k), function(i) {
      h <- replace(numeric(k), i, 1e-5)
      (effect(theta + h, scale) - effect(theta - h, scale)) / 2e-5
    }, numeric(J))
    se <- sqrt(diag(g %*% vcov %*% t(g)))
    data.frame(cell_type = colnames(p), scale = scale, estimate = est,
      lower = est - z * se, upper = est + z * se, row.names = NULL)
  }))
}

#' sccomp on proportions: 95% credible intervals from the posterior draws of the
#' mean composition of each arm, sampled by Hamiltonian Monte Carlo.
#' Attribute `diagnostics`: largest R-hat of the coefficients and number of
#' divergent transitions.
#'
#' `stan_cache` is a folder of this project: a model compiled with another
#' version of cmdstanr, as the default folder of the user can hold, fails.
sccomp_intervals <- function(p, group, dir, stan_cache, seed = 1L, cores = 4L,
  level = 0.95) {
  long <- data.frame(
    sample = rep(rownames(p), ncol(p)),
    cell_group = rep(colnames(p), each = nrow(p)),
    proportion = as.numeric(p),
    arm = factor(rep(ifelse(group == 1L, "early", "control"), ncol(p)),
      levels = c("control", "early"))
  )
  est <- sccomp::sccomp_estimate(tibble::as_tibble(long), formula_composition = ~arm,
    sample = "sample", cell_group = "cell_group", abundance = "proportion",
    inference_method = "hmc", cores = cores, mcmc_seed = seed, verbose = FALSE,
    output_directory = dir, cache_stan_model = stan_cache,
    adapt_delta = 0.99)
  fit <- attr(est, "fit")
  types <- attr(est, "model_input")$y |> colnames()
  draws <- fit$draws("beta", format = "draws_matrix")
  beta <- function(row) {
    unclass(draws)[, sprintf("beta[%d,%d]", row, seq_along(types)), drop = FALSE]
  }
  softmax <- function(b) {
    e <- exp(b - apply(b, 1L, max))
    m <- e / rowSums(e)
    colnames(m) <- types
    m
  }
  m0 <- softmax(beta(1L))
  m1 <- softmax(beta(1L) + beta(2L))
  a <- (1 - level) / 2
  out <- do.call(rbind, lapply(c("log_odds", "proportion"), function(scale) {
    d <- if (scale == "log_odds") log_odds_rows(m1) - log_odds_rows(m0) else m1 - m0
    q <- apply(d, 2L, stats::quantile, probs = c(0.5, a, 1 - a))
    data.frame(cell_type = types, scale = scale, estimate = q[1L, ], lower = q[2L, ],
      upper = q[3L, ], row.names = NULL)
  }))
  s <- fit$summary("beta", "rhat")
  attr(out, "diagnostics") <- data.frame(rhat = max(s$rhat),
    divergent = sum(fit$diagnostic_summary(quiet = TRUE)$num_divergent))
  out
}

#' Likelihood ratios at the true change, over simulated sets of batches.
#'
#' The pseudo-observations are drawn from the law `truth` (a two-level fit) with
#' the error covariances of its bulk samples, and the model with one variance
#' per arm is fitted to each set. The unconstrained maximum needs no general
#' optimiser: the arms separate, and the location of an arm is a weighted mean
#' given its variance.
#'
#' @param truth Fit that gives the locations and variances of the simulation.
#' @param fit Fit with one variance per arm, whose set-up is reused.
#' @return Array: simulation, cell type, scale.
simulate_likelihood_ratios <- function(truth, fit, n_sim, cores, seed) {
  s <- fit$setup
  d <- s$d
  centre <- rbind(truth$beta0, truth$beta0 + truth$beta1)
  p <- exp(centre %*% t(s$V))
  p <- p / rowSums(p)
  change <- cbind(log_odds = diff(log_odds_rows(p))[1L, ], proportion = p[2L, ] - p[1L, ])
  spectra <- lapply(s$vcov_rho, eigen, symmetric = TRUE)
  arm_fit <- function(rho, arm) {
    at <- function(log_sd) {
      A <- matrix(0, d, d)
      b <- numeric(d)
      value <- 0
      inverse <- lapply(arm, function(i) {
        e <- spectra[[i]]
        w <- 1 / (e$values + exp(2 * log_sd))
        value <<- value + 0.5 * sum(log(w)) - 0.5 * d * log(2 * pi)
        e$vectors %*% (w * t(e$vectors))
      })
      for (k in seq_along(arm)) {
        A <- A + inverse[[k]]
        b <- b + inverse[[k]] %*% rho[arm[[k]], ]
      }
      beta <- drop(solve(A, b))
      for (k in seq_along(arm)) {
        r <- rho[arm[[k]], ] - beta
        value <- value - 0.5 * sum(r * (inverse[[k]] %*% r))
      }
      list(value = value, beta = beta)
    }
    grid <- c(-12, seq(-6, 3, by = 0.3))
    v <- vapply(grid, function(x) at(x)$value, 0)
    k <- which.max(v)
    best <- grid[[k]]
    if (k > 1L) {
      o <- stats::optimize(function(x) at(x)$value, c(max(grid[[k]] - 0.3, -12), grid[[k]] + 0.3),
        maximum = TRUE, tol = 1e-7)
      if (o$objective > v[[k]]) best <- o$maximum
    }
    c(at(best), log_sd = best)
  }
  # The arms of the stored fit give its own maximum back.
  own <- lapply(0:1, function(a) arm_fit(s$rho, which(s$group == a)))
  stopifnot(abs(own[[1L]]$value + own[[2L]]$value - fit$loglik) < 1e-3)
  sims <- DeCovarT:::.simulate_groups(truth, n_sim, seed)
  one <- function(rho) {
    a <- lapply(0:1, function(g) arm_fit(rho, which(s$group == g)))
    f <- fit
    f$setup$rho <- rho
    f$beta0 <- a[[1L]]$beta
    f$beta1 <- a[[2L]]$beta - a[[1L]]$beta
    f$par <- c(f$beta0, f$beta1, a[[1L]]$log_sd, a[[2L]]$log_sd)
    f$loglik <- a[[1L]]$value + a[[2L]]$value
    vapply(names(model_estimands), function(scale) {
      vapply(seq_len(d + 1L), function(j) {
        r <- DeCovarT:::.profile_contrast(f, j, change[j, scale], estimand = model_estimands[[scale]])
        2 * (f$loglik - r$loglik)
      }, 0)
    }, numeric(d + 1L))
  }
  out <- parallel::mclapply(sims, one, mc.cores = cores, mc.preschedule = FALSE)
  failed <- vapply(out, inherits, logical(1), "try-error")
  if (any(failed)) stop("Simulation failed: ", out[failed][[1L]])
  array(unlist(out), c(d + 1L, 2L, n_sim),
    list(fit$cell_types, names(model_estimands), NULL))
}
