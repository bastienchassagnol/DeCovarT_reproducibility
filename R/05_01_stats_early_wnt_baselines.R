# Baselines of the early-Wnt composition tests (chapter 5). The model-based
# tests are DeCovarT::test_composition_groups() and
# DeCovarT::contrast_composition_groups(); these treat each per-bulk
# estimate as an exact observation.

#' Plug-in MANOVA on the ILR estimates.
#'
#' With two groups the hypothesis matrix has rank one, so the four
#' statistics are monotone functions of Hotelling's T^2 and share one exact
#' F_{d, N-d-1} p-value under homoscedastic Gaussian errors.
#'
#' @param rho N x d matrix of ILR estimates.
#' @param group 0/1 indicator (1 = early Wnt).
#' @return Data frame: `test`, `statistic`, `approx_f`, `df1`, `df2`,
#'   `p_value`.
manova_tests <- function(rho, group) {
  D <- factor(group)
  rho <- as.matrix(rho)
  if (ncol(rho) == 1L) {
    # One coordinate: the four statistics reduce to the two-sample F = t^2.
    a <- summary(stats::aov(rho[, 1L] ~ D))[[1L]]
    f <- a[["F value"]][[1L]]
    df2 <- a[["Df"]][[2L]]
    l <- f / df2
    return(data.frame(test = c("Pillai", "Wilks", "Hotelling-Lawley", "Roy"),
      statistic = c(l / (1 + l), 1 / (1 + l), l, l), approx_f = f, df1 = 1, df2 = df2,
      p_value = a[["Pr(>F)"]][[1L]]))
  }
  fit <- stats::manova(rho ~ D)
  do.call(rbind, lapply(c("Pillai", "Wilks", "Hotelling-Lawley", "Roy"), function(tt) {
    s <- tryCatch(summary(fit, test = tt)$stats, error = function(e) NULL)
    if (is.null(s)) {
      return(data.frame(test = tt, statistic = NA, approx_f = NA, df1 = NA, df2 = NA,
        p_value = NA))
    }
    data.frame(test = tt, statistic = s[1L, 2L], approx_f = s[1L, 3L], df1 = s[1L, 4L],
      df2 = s[1L, 5L], p_value = s[1L, 6L])
  }))
}

#' Regularised Wald statistic on raw proportions.
#'
#' d = V'(pbar_1 - pbar_0); Sigma = S_1/N_1 + S_0/N_0 shrunk towards its
#' diagonal, (1 - gamma) Sigma + gamma diag(Sigma); T = d'(V' Sigma V)^{-1} d.
#' The empirical variances already hold biological and deconvolution
#' variation; no Fisher variance is added.
#'
#' @param p N x J matrix of estimated proportions.
#' @param group 0/1 indicator.
#' @param gamma Shrinkage towards the diagonal, in [0, 1].
#' @return The statistic.
regularised_wald <- function(p, group, gamma = 1) {
  V <- DeCovarT::helmert_basis(ncol(p))
  p1 <- p[group == 1L, , drop = FALSE]
  p0 <- p[group == 0L, , drop = FALSE]
  s <- stats::cov(p1) / nrow(p1) + stats::cov(p0) / nrow(p0)
  s <- (1 - gamma) * s + gamma * diag(diag(s), ncol(p))
  dd <- drop(crossprod(V, colMeans(p1) - colMeans(p0)))
  m <- crossprod(V, s %*% V)
  out <- tryCatch(drop(crossprod(dd, solve(m, dd))), error = function(e) NA_real_)
  out
}

#' Welch two-sample t-tests per type on raw proportions.
#'
#' @inheritParams regularised_wald
#' @param level Confidence level.
#' @return Data frame in the layout of DeCovarT::contrast_composition_groups().
welch_contrasts <- function(p, group, level = 0.95) {
  do.call(rbind, lapply(colnames(p), function(tp) {
    x1 <- p[group == 1L, tp]
    x0 <- p[group == 0L, tp]
    tt <- tryCatch(stats::t.test(x1, x0, var.equal = FALSE, conf.level = level),
      error = function(e) NULL)
    data.frame(
      cell_type = tp, estimand = "proportion", estimate = mean(x1) - mean(x0),
      lower = if (is.null(tt)) NA_real_ else tt$conf.int[[1L]],
      upper = if (is.null(tt)) NA_real_ else tt$conf.int[[2L]],
      p_value = if (is.null(tt)) NA_real_ else tt$p.value,
      method = "welch", lower_type = "welch", upper_type = "welch",
      stringsAsFactors = FALSE
    )
  }))
}

stopifnot(abs(regularised_wald(
  rbind(c(.5, .3, .2), c(.4, .4, .2), c(.6, .2, .2), c(.2, .5, .3), c(.3, .4, .3), c(.25, .45, .3)),
  c(0, 0, 0, 1, 1, 1)
)) > 0)

#' Integration nodes of one bulk's profile likelihood, parallel over nodes.
#'
#' Same weights as DeCovarT::integration_nodes_single_cell(), with any
#' proposal N(centre, L L'). Interior bulks use centre = rho_hat and
#' L L' = U; a bulk on a face has no U, and gets a broad proposal around a
#' floored composition, so that the flat profile likelihood towards the
#' face is integrated rather than approximated by a Gaussian.
#'
#' @param std Output of DeCovarT::standard_normal_nodes().
#' @param centre,lower Proposal mean and lower Cholesky factor.
#' @param y,mu,sigma Bulk, mean signature and covariance array.
#' @param cores Forked workers.
#' @return List with `nodes`, `log_weight`, `loglik_hat` (the largest
#'   node value, subtracted for stability).
nodes_from_proposal <- function(std, centre, lower, y, mu, sigma, cores = 1L) {
  d <- length(centre)
  V <- DeCovarT::helmert_basis(d + 1L)
  pts <- tcrossprod(std$nodes, lower) + rep(centre, each = nrow(std$nodes))
  chunks <- split(seq_len(nrow(pts)), cut(seq_len(nrow(pts)), min(cores, nrow(pts)), labels = FALSE))
  ell <- unlist(parallel::mclapply(chunks, function(idx) {
    vapply(idx, function(k) {
      DeCovarT::profile_loglik_single_cell_ilr(pts[k, ], y, mu, sigma, V)
    }, numeric(1))
  }, mc.cores = cores, mc.preschedule = FALSE), use.names = FALSE)
  ref <- max(ell[is.finite(ell)])
  log_phi <- -0.5 * d * log(2 * pi) - 0.5 * rowSums(std$nodes^2)
  list(
    nodes = pts,
    log_weight = log(std$weights) + (ell - ref) - log_phi + sum(log(diag(lower))),
    loglik_hat = ref
  )
}

#' Sub-composition of the parts present in every bulk of one time.
#'
#' A part with a Newton estimate below `zero` in any bulk of either arm is
#' dropped (it is tested on its own by the boundary likelihood-ratio test).
#' Log-ratios among the kept parts do not depend on the dropped ones
#' (subcompositional coherence; vignette 2.2, #sec-sc-groups-strategies).
#' Interior bulk: rho_K = V_K' log p_K and U_K = A U A' with
#' A = V_K' E_K (I - 1 p') V. Bulk on the face of the dropped parts: the
#' Newton fit of the reduced model without them (its maximum likelihood),
#' with its observed covariance. The expected-information covariance
#' (DeCovarT::expected_vcov_single_cell()) is returned beside the observed
#' one for every bulk.
#'
#' @param dat Output of `load_time()` of 05_04.
#' @param mu,sigma Mean signature and covariance array of the time.
#' @param bulk Bulk counts, genes by samples, columns named as `dat$fits`.
#' @param zero Threshold below which a proportion is on a face.
#' @param cores Forked workers (one bulk each).
#' @return `NULL` when fewer than two parts remain; otherwise a list with
#'   `types`, `dropped`, `rho` (N x (K-1)), `vcov_rho`, `vcov_rho_expected`
#'   (lists of N matrices), `p` (N x K, closed) and `source` per bulk.
subcomposition_inputs <- function(dat, mu, sigma, bulk, zero = 1e-6, cores = 1L) {
  keep <- colSums(dat$p < zero) == 0
  types <- dat$types[keep]
  if (length(types) < 2L) {
    return(NULL)
  }
  J <- length(dat$types)
  K <- length(types)
  V <- DeCovarT::helmert_basis(J)
  VK <- DeCovarT::helmert_basis(K)
  EK <- diag(J)[keep, , drop = FALSE]
  per_bulk <- parallel::mclapply(names(dat$fits), function(sid) {
    f <- dat$fits[[sid]]
    y <- as.numeric(bulk[, sid])
    p <- f$p[dat$types]
    if (!dat$face[[sid]] && all(p >= zero)) {
      A <- crossprod(VK, EK %*% (diag(J) - tcrossprod(rep(1, J), p)) %*% V)
      ex <- tryCatch(DeCovarT::expected_vcov_single_cell(p, y, mu, sigma)$vcov_rho,
        error = function(e) NULL)
      list(rho = drop(crossprod(VK, log(p[keep]))), U = A %*% f$vcov_rho %*% t(A),
        U_exp = if (is.null(ex)) NULL else A %*% ex %*% t(A),
        p = p[keep] / sum(p[keep]), source = "delta")
    } else {
      pk <- p[keep] / sum(p[keep])
      red <- tryCatch(
        DeCovarT::deconvolute_single_cell(y, mu[, keep, drop = FALSE], sigma[, , keep, drop = FALSE],
          optimiser = "newton", initial_p = DeCovarT:::starting_simplex(K, pk, types)),
        error = function(e) NULL
      )
      if (is.null(red) || !is.matrix(red$vcov_rho) || any(!is.finite(red$vcov_rho))) {
        return(list(rho = rep(NA_real_, K - 1L), U = NULL, U_exp = NULL, p = pk, source = "reduced, failed"))
      }
      ex <- tryCatch(DeCovarT::expected_vcov_single_cell(red$p, y, mu[, keep, drop = FALSE],
        sigma[, , keep, drop = FALSE])$vcov_rho, error = function(e) NULL)
      list(rho = unname(red$rho), U = red$vcov_rho, U_exp = ex, p = red$p, source = "reduced model")
    }
  }, mc.cores = min(cores, length(dat$fits)), mc.preschedule = FALSE)
  names(per_bulk) <- names(dat$fits)
  list(
    types = types,
    dropped = dat$types[!keep],
    rho = do.call(rbind, lapply(per_bulk, `[[`, "rho")),
    vcov_rho = lapply(per_bulk, `[[`, "U"),
    vcov_rho_expected = lapply(per_bulk, `[[`, "U_exp"),
    p = do.call(rbind, lapply(per_bulk, `[[`, "p")),
    source = vapply(per_bulk, `[[`, "", "source")
  )
}
