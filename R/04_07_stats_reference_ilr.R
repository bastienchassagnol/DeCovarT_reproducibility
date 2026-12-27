#' Early-Wnt ILR effects per single-cell reference (Figure 4 j) and the
#' adaptive Gauss-Hermite check of the Gaussian route.
#'
#' The group model of DeCovarT (fit_composition_groups()) integrates each
#' bulk's profile likelihood l*(rho) against the group law N(m_i, Xi). The
#' Gaussian route replaces l* by its quadratic expansion at the bulk
#' estimate rho_hat, which holds near rho_hat only. The hybrid fit below
#' keeps that expansion for the bulks whose integrand mode stays within
#' `delta_close` standard errors of rho_hat, and re-expands l* at the mode
#' of the integrand (Laplace point) for the other bulks, until the group
#' parameters stop moving.

#' Newton fits of every bulk on the parts present in all bulks.
#'
#' Parts below `zero` in any bulk are dropped and the reduced model is
#' refitted by Newton for every bulk; a part that reaches the face in the
#' reduced fit is dropped in turn. Every bulk then has an interior
#' estimate, its observed covariance and a profile likelihood in the same
#' coordinates, which the adaptive quadrature needs.
#'
#' @param p_start Bulks by parts matrix of starting proportions (rows
#'   named by sample).
#' @param bulk Genes by samples bulk counts.
#' @param mu,sigma Mean signature (genes by parts) and covariance array.
#' @param zero Face threshold.
#' @param cores Forked workers, one bulk each.
#' @return `NULL` when fewer than two parts remain; otherwise a list with
#'   `types`, `dropped`, `rho`, `vcov_rho` (list), `p`, `mu`, `sigma`.
reduced_newton_inputs <- function(p_start, bulk, mu, sigma, zero = 1e-6, cores = 1L) {
  types_all <- colnames(p_start)
  keep <- colSums(p_start < zero) == 0
  repeat {
    types <- types_all[keep]
    if (length(types) < 2L) {
      return(NULL)
    }
    mu_k <- mu[, types, drop = FALSE]
    sigma_k <- sigma[, , types, drop = FALSE]
    fits <- parallel::mclapply(rownames(p_start), function(sid) {
      p0 <- p_start[sid, types]
      p0 <- p0 / sum(p0)
      tryCatch(
        DeCovarT::deconvolute_single_cell(as.numeric(bulk[, sid]), mu_k, sigma_k,
          optimiser = "newton",
          initial_p = DeCovarT:::starting_simplex(length(types), p0, types)),
        error = function(e) NULL
      )
    }, mc.cores = min(cores, nrow(p_start)), mc.preschedule = FALSE)
    names(fits) <- rownames(p_start)
    if (any(vapply(fits, is.null, logical(1)))) {
      stop("A reduced Newton fit failed: ", paste(names(fits)[vapply(fits, is.null, logical(1))], collapse = ", "))
    }
    p <- do.call(rbind, lapply(fits, function(f) f$p[types]))
    ok_u <- vapply(fits, function(f) {
      is.matrix(f$vcov_rho) && all(is.finite(f$vcov_rho)) &&
        all(eigen(f$vcov_rho, symmetric = TRUE, only.values = TRUE)$values > 0)
    }, logical(1))
    face <- colSums(p < zero) > 0
    if (!any(face) && all(ok_u)) break
    if (!any(face)) {
      # A singular covariance without a part at the face: drop the
      # smallest part of the failing bulks.
      face <- seq_along(types) == which.min(colMeans(p[!ok_u, , drop = FALSE]))
    }
    keep[match(types[face], types_all)] <- FALSE
  }
  list(
    types = types,
    dropped = setdiff(types_all, types),
    rho = do.call(rbind, lapply(fits, function(f) unname(f$rho))),
    vcov_rho = lapply(fits, `[[`, "vcov_rho"),
    p = p,
    loglik = vapply(fits, `[[`, 0, "loglik"),
    mu = mu_k,
    sigma = sigma_k
  )
}

#' Displacement of the Gaussian-route integrand mode from rho_hat, in
#' standard errors: the mode is rho_hat + U (U + Xi)^{-1} (m - rho_hat).
#' @noRd
mode_displacement <- function(rho, U, m, Xi) {
  shift <- drop(U %*% solve(U + Xi, m - rho))
  sqrt(drop(crossprod(shift, solve(U, shift))))
}

#' Group means and covariances of a fit_composition_groups() fit.
#' @noRd
group_laws <- function(fit, group) {
  lapply(seq_along(group), function(i) {
    g <- group[[i]]
    list(
      m = fit$beta0 + fit$beta1 * g,
      Xi = diag(as.numeric(fit$sd[if (g == 1L) "treated" else "reference", ])^2,
        length(fit$beta0))
    )
  })
}

#' Hybrid group fit: Gaussian route near rho_hat, Laplace re-expansion away.
#'
#' Bulk i keeps its pseudo-observation (rho_hat_i, U_i) while its
#' integrand mode is within `delta_close` standard errors of rho_hat_i.
#' Otherwise l* is expanded at the mode rho*_i of
#' l*(rho) + log phi(rho; m_i, Xi): with K = -Hessian of l* at rho*_i and
#' its score g = Xi^{-1} (rho*_i - m_i), the quadratic expansion is the
#' Gaussian pseudo-observation (rho*_i + K^{-1} g, K^{-1}). A bulk that
#' has been re-expanded stays so. The loop stops when the group
#' parameters move by less than `tol`.
#'
#' @param red Output of [reduced_newton_inputs()].
#' @param bulk Genes by samples bulk counts (columns as `rownames(red$p)`).
#' @param group 0/1 per bulk (1 = early Wnt).
#' @param delta_close Displacement (standard errors) up to which the
#'   expansion at rho_hat is kept.
#' @param covariance Between-bulk covariance of the group model, passed to
#'   fit_composition_groups(); "spherical_group" gives one variance per arm.
#' @return A list with `fit` (the final fit_composition_groups() fit),
#'   `gaussian` (the plain Gaussian-route fit), `far` (logical per bulk),
#'   `iterations` and `trace`.
fit_groups_hybrid <- function(red, bulk, group, delta_close = 1,
                              covariance = "spherical_group", max_outer = 6L,
                              tol = 1e-3, cores = 1L, seed = 1L) {
  n <- nrow(red$rho)
  sids <- rownames(red$p)
  fit0 <- DeCovarT::fit_composition_groups(red$rho, red$vcov_rho, group,
    covariance = covariance, cell_types = red$types, seed = seed)
  fit <- fit0
  rho_ps <- red$rho
  u_ps <- red$vcov_rho
  far <- rep(FALSE, n)
  trace <- list()
  for (it in seq_len(max_outer)) {
    laws <- group_laws(fit, group)
    delta <- vapply(seq_len(n), function(i) {
      mode_displacement(red$rho[i, ], red$vcov_rho[[i]], laws[[i]]$m, laws[[i]]$Xi)
    }, numeric(1))
    far <- far | delta > delta_close
    trace[[it]] <- data.frame(iteration = it, sample_id = sids, delta = delta, far = far)
    if (!any(far)) break
    ex <- parallel::mclapply(which(far), function(i) {
      lap <- DeCovarT::log_marginal_single_cell(as.numeric(bulk[, sids[[i]]]), red$mu, red$sigma,
        red$rho[i, ], red$vcov_rho[[i]], laws[[i]]$m, laws[[i]]$Xi, method = "laplace")
      K <- lap$precision - solve(laws[[i]]$Xi)
      ev <- eigen((K + t(K)) / 2, symmetric = TRUE)
      # shortcut: floor a non-positive curvature of l* at 1e-6 of the largest; flag it.
      lam <- pmax(ev$values, 1e-6 * max(ev$values))
      K_inv <- ev$vectors %*% (t(ev$vectors) / lam)
      list(
        rho = drop(lap$mode + K_inv %*% solve(laws[[i]]$Xi, lap$mode - laws[[i]]$m)),
        U = (K_inv + t(K_inv)) / 2,
        floored = any(ev$values <= 0)
      )
    }, mc.cores = min(cores, sum(far)), mc.preschedule = FALSE)
    for (k in seq_along(ex)) {
      i <- which(far)[[k]]
      rho_ps[i, ] <- ex[[k]]$rho
      u_ps[[i]] <- ex[[k]]$U
    }
    trace[[it]]$floored <- FALSE
    trace[[it]]$floored[far] <- vapply(ex, `[[`, logical(1), "floored")
    new <- DeCovarT::fit_composition_groups(rho_ps, u_ps, group,
      covariance = covariance, cell_types = red$types, seed = seed)
    move <- max(abs(new$par - fit$par))
    fit <- new
    if (move < tol) break
  }
  list(fit = fit, gaussian = fit0, far = far, iterations = length(trace),
    trace = do.call(rbind, trace))
}

#' Log marginals of every bulk at a fit, by the Gaussian closed form,
#' Laplace and adaptive Gauss-Hermite (order `order`, skipped above
#' `max_nodes` nodes).
marginal_check <- function(red, bulk, fit, group, order = 3L, max_nodes = 300L, cores = 1L) {
  laws <- group_laws(fit, group)
  sids <- rownames(red$p)
  d <- ncol(red$rho)
  rows <- parallel::mclapply(seq_along(sids), function(i) {
    y <- as.numeric(bulk[, sids[[i]]])
    one <- function(method, ord = 1L) {
      t0 <- proc.time()[["elapsed"]]
      v <- tryCatch(DeCovarT::log_marginal_single_cell(y, red$mu, red$sigma, red$rho[i, ],
        red$vcov_rho[[i]], laws[[i]]$m, laws[[i]]$Xi, method = method, order = ord)$value,
        error = function(e) NA_real_)
      c(value = v, sec = proc.time()[["elapsed"]] - t0)
    }
    g <- one("gaussian")
    l <- one("laplace")
    a <- if (order^d <= max_nodes) one("adaptive", order) else c(value = NA_real_, sec = NA_real_)
    data.frame(
      sample_id = sids[[i]], group = group[[i]],
      delta = mode_displacement(red$rho[i, ], red$vcov_rho[[i]], laws[[i]]$m, laws[[i]]$Xi),
      gaussian = g[["value"]], laplace = l[["value"]], adaptive = a[["value"]],
      order = order, sec_laplace = l[["sec"]], sec_adaptive = a[["sec"]]
    )
  }, mc.cores = min(cores, length(sids)), mc.preschedule = FALSE)
  do.call(rbind, rows)
}

#' Two parts only: deviance of a change of the log odds of the first part,
#' computed without optimiser, on a grid of the two standard deviations.
#'
#' With one ILR coordinate the common location is a weighted mean, and the
#' log odds are sqrt(2) times that coordinate. Independent check of
#' DeCovarT::contrast_composition_groups(estimand = "log_odds").
deviance_two_parts <- function(fit, change) {
  s <- fit$setup
  stopifnot(s$d == 1L)
  sign_1 <- sign(s$V[1L, 1L])
  u <- unlist(s$vcov_rho)
  early <- s$group == 1L
  y <- s$rho[, 1L] - early * sign_1 * change / sqrt(2)
  sds <- c(exp(-12), exp(seq(-6, 3, by = 0.03)))
  value <- outer(sds, sds, Vectorize(function(a, b) {
    v <- u + ifelse(early, b, a)^2
    sum(stats::dnorm(y, sum(y / v) / sum(1 / v), sqrt(v), log = TRUE))
  }))
  2 * (fit$loglik - max(value))
}
