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

#' Log odds of part `j` against all the others at ILR coordinates `beta`:
#' (V beta)_j - log(sum over the other parts of exp(V beta)).
#' @noRd
log_odds_part <- function(beta, j, V) {
  eta <- drop(V %*% beta)
  m <- max(eta[-j])
  eta[[j]] - m - log(sum(exp(eta[-j] - m)))
}

#' Change of the log odds of every part between the arms, with its profile
#' likelihood-ratio interval.
#'
#' The estimand is h_j(beta_1) - h_j(beta_0), with beta_d the ILR location
#' of arm d and h_j the log odds of part j against all the others. Along
#' the pivot direction u_j, h_j(beta + t u_j) = h_j(beta) + t sqrt(J / (J - 1)),
#' so a given change fixes t and the other coordinates stay free. The
#' likelihood is that of the stored group fit (Gaussian marginals of its
#' pseudo-observations); no likelihood of a bulk is evaluated.
#'
#' The variance of each arm is fitted again at every value, from several
#' starting points: a variance at its floor (standard deviation exp(-12))
#' has no slope, and a fit that starts there never leaves it, which makes
#' the interval too narrow. DeCovarT::contrast_composition_groups() starts
#' from the full fit only and has that defect.
#'
#' @param fit A full fit_composition_groups() model with Gaussian marginals
#'   and one variance per arm (spherical_group).
#' @param level Level of the interval.
#' @param sd_starts Standard deviations from which the variance of each arm
#'   is started, all pairs, besides the full fit and the last constrained one.
#' @param cores Forked workers, one part each.
#' @return One row per part, with the columns of
#'   DeCovarT::contrast_composition_groups(), and `min_deviance`, the lowest
#'   deviance met (below zero, the full fit would not be the maximum).
contrast_log_odds <- function(fit, level = 0.95, sd_starts = c(0.05, 0.3, 1.5), cores = 1L) {
  s <- fit$setup
  stopifnot(inherits(fit, "decovart_groups"), fit$null == "none",
    s$marginal == "gaussian", s$covariance == "spherical_group")
  d <- s$d
  V <- s$V
  cut <- stats::qchisq(level, 1)
  slope <- sqrt((d + 1) / d)
  spectra <- lapply(s$vcov_rho, eigen, symmetric = TRUE)
  # Log-likelihood and its gradient in the locations (rows: arm) and log sd.
  loglik <- function(b, log_sd) {
    value <- 0
    g_b <- matrix(0, 2L, d)
    g_sd <- c(0, 0)
    for (i in seq_len(s$n)) {
      a <- s$group[[i]] + 1L
      tau2 <- exp(2 * log_sd[[a]])
      w <- 1 / (spectra[[i]]$values + tau2)
      z <- drop(crossprod(spectra[[i]]$vectors, s$rho[i, ] - b[a, ]))
      value <- value - 0.5 * (d * log(2 * pi) - sum(log(w)) + sum(w * z^2))
      g_b[a, ] <- g_b[a, ] + drop(spectra[[i]]$vectors %*% (w * z))
      g_sd[[a]] <- g_sd[[a]] + tau2 * (sum(w^2 * z^2) - sum(w))
    }
    list(value = value, b = g_b, sd = g_sd)
  }
  full_b <- rbind(fit$beta0, fit$beta0 + fit$beta1)
  full_sd <- fit$par[2L * d + 1:2]
  stopifnot(all.equal(loglik(full_b, full_sd)$value, fit$loglik, tolerance = 1e-6))
  h_grad <- function(beta, j) {
    eta <- drop(V %*% beta)
    q <- exp(eta - max(eta[-j]))
    q[[j]] <- 0
    V[j, ] - drop(crossprod(V, q / sum(q)))
  }
  pairs <- as.matrix(expand.grid(log(sd_starts), log(sd_starts)))
  one_part <- function(j) {
    u <- drop(crossprod(V, (seq_len(d + 1L) == j) - 1 / (d + 1)))
    u <- u / sqrt(sum(u^2))
    Q <- qr.Q(qr(cbind(u, diag(d))))[, -1L, drop = FALSE][, seq_len(d - 1L), drop = FALSE]
    i_b0 <- seq_len(d)
    i_sd <- d + 1:2
    i_a <- d + 2L + seq_len(d - 1L)
    # eta = (beta_0, log sd per arm, a), with beta_1 = Q a + t u.
    minus <- function(eta, change) {
      b0 <- eta[i_b0]
      w <- drop(Q %*% eta[i_a])
      b1 <- w + u * (log_odds_part(b0, j, V) + change - log_odds_part(w, j, V)) / slope
      l <- loglik(rbind(b0, b1), eta[i_sd])
      along <- sum(u * l$b[2L, ]) / slope
      list(value = -l$value, grad = -c(l$b[1L, ] + along * h_grad(b0, j), l$sd,
        drop(crossprod(Q, l$b[2L, ] - along * h_grad(w, j)))))
    }
    start <- c(full_b[1L, ], full_sd, drop(crossprod(Q, full_b[2L, ])))
    grid <- lapply(seq_len(nrow(pairs)), function(k) replace(start, i_sd, pairs[k, ]))
    is_sd <- seq_along(start) %in% i_sd
    deviance_at <- function(change, warm = NULL) {
      best <- NULL
      for (st in c(list(start), if (!is.null(warm)) list(warm), grid)) {
        o <- tryCatch(stats::optim(st, function(e) minus(e, change)$value,
          function(e) minus(e, change)$grad, method = "L-BFGS-B",
          lower = ifelse(is_sd, -12, -Inf), upper = ifelse(is_sd, 5, Inf),
          control = list(maxit = 2000L, factr = 1e4)), error = function(e) NULL)
        if (!is.null(o) && (is.null(best) || o$value < best$value)) best <- o
      }
      list(dev = 2 * (fit$loglik + best$value), par = best$par)
    }
    est <- log_odds_part(full_b[2L, ], j, V) - log_odds_part(full_b[1L, ], j, V)
    lowest <- deviance_at(est)$dev
    find_end <- function(direction) {
      inside <- est
      step <- 0.25
      warm <- NULL
      for (k in seq_len(25L)) {
        outside <- inside + direction * step
        r <- deviance_at(outside, warm)
        lowest <<- min(lowest, r$dev)
        if (r$dev > cut) {
          root <- stats::uniroot(function(v) deviance_at(v, r$par)$dev - cut,
            sort(c(inside, outside)), tol = 1e-4)$root
          return(list(value = root, type = "profile"))
        }
        inside <- outside
        warm <- r$par
        step <- 1.6 * step
      }
      list(value = inside, type = "boundary")
    }
    lower <- find_end(-1)
    upper <- find_end(1)
    data.frame(cell_type = fit$cell_types[[j]], estimand = "log_odds", estimate = est,
      lower = lower$value, upper = upper$value,
      p_value = stats::pchisq(max(deviance_at(0)$dev, 0), 1, lower.tail = FALSE),
      method = "profile", lower_type = lower$type, upper_type = upper$type,
      min_deviance = lowest)
  }
  rows <- parallel::mclapply(seq_along(fit$cell_types), one_part, mc.cores = cores,
    mc.preschedule = FALSE)
  failed <- vapply(rows, inherits, logical(1), "try-error")
  if (any(failed)) stop("Log odds failed: ", rows[failed][[1L]])
  do.call(rbind, rows)
}

#' Wald interval of the same change, by the delta method on the covariance of
#' the stored group fit. Columns of contrast_log_odds().
wald_log_odds <- function(fit, level = 0.95) {
  s <- fit$setup
  if (is.null(fit$vcov)) {
    return(NULL)
  }
  change <- function(theta) {
    b0 <- theta[seq_len(s$d)]
    b1 <- b0 + theta[s$d + seq_len(s$d)]
    vapply(seq_along(fit$cell_types), function(j) {
      log_odds_part(b1, j, s$V) - log_odds_part(b0, j, s$V)
    }, 0)
  }
  est <- change(fit$par)
  g <- DeCovarT:::.num_jacobian(change, fit$par)
  se <- sqrt(diag(g %*% fit$vcov %*% t(g)))
  z <- stats::qnorm(1 - (1 - level) / 2)
  data.frame(cell_type = fit$cell_types, estimand = "log_odds", estimate = est,
    lower = est - z * se, upper = est + z * se, p_value = 2 * stats::pnorm(-abs(est / se)),
    method = "wald", lower_type = "wald", upper_type = "wald", min_deviance = NA_real_)
}

#' Two parts only: deviance of a change of the log odds of the first part,
#' computed without optimiser, on a grid of the two standard deviations.
#'
#' With one ILR coordinate the common location is a weighted mean, and the
#' log odds are sqrt(2) times that coordinate. Independent check of
#' contrast_log_odds().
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
