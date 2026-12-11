#' Gene-level information diagnostics (appendix of chapter 2,
#' #sec-fs-information): entropy of the mean profile, BUB entropies and
#' mutual information between counts and cell type, 1D Wasserstein distance
#' between types on NB Pearson residuals.

#' Normalised Shannon entropy of the type means of each gene.
#'
#' Each type has the same weight: `q_j = mu_gj / sum_k mu_gk`, and the
#' entropy `-sum_j q_j log q_j` is divided by `log J`. A gene expressed in
#' one type only scores 0; a gene with equal means scores 1.
#'
#' @param mu Genes by types matrix of mean counts (non-negative).
#' @return Numeric vector, one value per gene (`NA` for an all-zero gene).
mean_profile_entropy <- function(mu) {
  mu <- as.matrix(mu)
  stopifnot(all(mu >= 0, na.rm = TRUE), ncol(mu) >= 2L)
  total <- rowSums(mu)
  q <- mu / total
  h <- -rowSums(ifelse(q > 0, q * log(q), 0))
  h[total <= 0] <- NA_real_
  h / log(ncol(mu))
}

#' Bernstein matrix `B[j, k] = C(N, j) p_k^j (1 - p_k)^(N - j)`, `p_k = k / N`.
#' @noRd
.bernstein_matrix <- function(n) {
  p <- (0:n) / n
  j <- 0:n
  lc <- lgamma(n + 1) - lgamma(j + 1) - lgamma(n - j + 1)
  b <- matrix(0, n + 1L, n + 1L)
  inner <- p[-c(1L, n + 1L)]
  b[, 2:n] <- exp(outer(lc, rep(1, n - 1L)) + outer(j, log(inner)) +
    outer(n - j, log1p(-inner)))
  b[1L, 1L] <- 1
  b[n + 1L, n + 1L] <- 1
  b
}

#' BUB coefficients of Paninski (2003) for `n` samples and `m` bins.
#'
#' Port of `_bub_coefficients()` in CardamomOT's `gandrillon.py` (itself a
#' port of M. Gaillard's R code): the coefficients `a_j` minimise a bound on
#' the bias and the variance of `sum_j a_j h_j`, where `h_j` is the number of
#' bins seen `j` times, over the first `k_max` coefficients.
#'
#' @param n Number of samples.
#' @param m Number of bins.
#' @param k_max Number of free coefficients (11 in CardamomOT).
#' @param bern Optional `.bernstein_matrix(n)`, reused across genes.
#' @return Numeric vector of length `n + 1`.
bub_coefficients <- function(n, m, k_max = 11L, bern = NULL) {
  k_max <- min(k_max, n)
  b <- if (is.null(bern)) .bernstein_matrix(n) else bern
  p <- (0:n) / n
  g <- ifelse(p < 1 / m, m, 1 / pmax(p, 1e-300))
  y_tot <- c(0, -p[-1L] * log(p[-1L]))
  a <- ifelse(p > 0, -p * log(p), 0) + (1 - p) / (2 * n)
  best <- list(mm = Inf, a = a)
  for (i in seq_len(k_max)) {
    h_exp <- drop(a[(i + 1L):(n + 1L)] %*% b[(i + 1L):(n + 1L), , drop = FALSE])
    yv <- g * (y_tot - h_exp)
    x <- t(g * t(b[seq_len(i), , drop = FALSE]))
    x <- t(x)
    dm <- -diag(i)
    if (i > 1L) dm[cbind(seq_len(i - 1L), 2:i)] <- 1
    u <- crossprod(x) + (n / 4) * crossprod(dm)
    u[i, i] <- u[i, i] + n / 4
    xy <- drop(crossprod(x, yv))
    xy[i] <- xy[i] + (n / 4) * a[i + 1L]
    a[seq_len(i)] <- drop(MASS::ginv(u) %*% xy)
    bias <- max(abs(2 * g * (y_tot - drop(a %*% b))))
    var_bound <- max((a - c(a[-1L], 0))^2)
    mm <- sqrt(bias^2 + n * var_bound)
    if (mm < best$mm) {
      best <- list(mm = mm, a = a)
    }
  }
  best$a
}

#' BUB entropy (nats) of integer counts, one gene.
#'
#' @param x Non-negative integer counts (one per cell).
#' @param coef_cache Environment caching the coefficients by number of bins.
#' @param bern Optional Bernstein matrix of `length(x)`.
#' @return Scalar entropy in nats.
bub_entropy <- function(x, coef_cache = NULL, bern = NULL) {
  x <- as.integer(round(x))
  n <- length(x)
  h <- tabulate(x + 1L)
  m <- length(h)
  seen <- tabulate(h[h > 0], nbins = n)
  hist_eff <- c(m - sum(h > 0), seen)
  key <- paste(n, m)
  a <- if (!is.null(coef_cache)) coef_cache[[key]]
  if (is.null(a)) {
    a <- bub_coefficients(n, m, bern = bern)
    if (!is.null(coef_cache)) assign(key, a, envir = coef_cache)
  }
  sum(a * hist_eff)
}

#' Mutual information between the counts of each gene and the cell type.
#'
#' Types get equal weight: `n_per_type` cells are drawn in every type, so
#' the pooled sample follows the uniform mixture and
#' `I(X; C) = H(X) - mean_j H(X | C = j)`, each entropy by BUB. The draw is
#' repeated `n_draws` times.
#'
#' @param counts Genes by cells integer counts.
#' @param cell_type One label per cell.
#' @param n_per_type Cells per type in a draw (at most the smallest type).
#' @param n_draws Number of balanced draws.
#' @param seed Seed of the draws.
#' @return Data frame: gene, h_x, h_x_given_c, mi (means over draws),
#'   mi_sd (standard deviation over draws), mi_norm (`mi / log J`).
mutual_information_bub <- function(counts, cell_type, n_per_type = 150L,
                                   n_draws = 10L, seed = 1L) {
  types <- sort(unique(cell_type))
  n_per_type <- min(n_per_type, min(table(cell_type)[types]))
  idx_type <- lapply(types, function(t) which(cell_type == t))
  n_pool <- n_per_type * length(types)
  bern_pool <- .bernstein_matrix(n_pool)
  bern_type <- .bernstein_matrix(n_per_type)
  cache_pool <- new.env()
  cache_type <- new.env()
  draws <- withr::with_seed(seed, lapply(seq_len(n_draws), function(b) {
    lapply(idx_type, function(i) sample(i, n_per_type))
  }))
  res <- lapply(draws, function(dr) {
    x <- as.matrix(counts[, unlist(dr), drop = FALSE])
    h_x <- apply(x, 1L, bub_entropy, coef_cache = cache_pool, bern = bern_pool)
    h_c <- vapply(seq_along(dr), function(k) {
      cols <- (k - 1L) * n_per_type + seq_len(n_per_type)
      apply(x[, cols, drop = FALSE], 1L, bub_entropy, coef_cache = cache_type, bern = bern_type)
    }, numeric(nrow(x)))
    cbind(h_x = h_x, h_c = rowMeans(matrix(h_c, nrow(x))))
  })
  h_x <- sapply(res, function(r) r[, "h_x"])
  h_c <- sapply(res, function(r) r[, "h_c"])
  mi <- matrix(h_x - h_c, nrow(counts))
  data.frame(
    gene = rownames(counts),
    h_x = rowMeans(matrix(h_x, nrow(counts))),
    h_x_given_c = rowMeans(matrix(h_c, nrow(counts))),
    mi = rowMeans(mi),
    mi_sd = apply(mi, 1L, stats::sd),
    mi_norm = rowMeans(mi) / log(length(types)),
    n_per_type = n_per_type,
    stringsAsFactors = FALSE
  )
}

#' Quantile function of each type on a fixed probability grid.
#' @noRd
.type_quantiles <- function(r, cell_type, types, probs) {
  vapply(types, function(t) {
    stats::quantile(r[cell_type == t], probs, names = FALSE, type = 1)
  }, numeric(length(probs)))
}

#' 1D Wasserstein distances between cell types on NB Pearson residuals.
#'
#' For each gene, `W1(j, k) = int_0^1 |F_j^{-1}(u) - F_k^{-1}(u)| du` on a
#' grid of `n_grid` probabilities, divided by the standard deviation of the
#' union of the two types (as CardamomOT scales its distances).
#' `d_max` is the largest pairwise distance (with the pair that drives it);
#' `d_bar` is the mean distance of the types to their equal-weight
#' barycentre, whose quantile function is the mean of the type quantile
#' functions, divided by the standard deviation of all cells.
#'
#' @param resid Genes by cells residuals.
#' @param cell_type One label per cell.
#' @param n_grid Probabilities of the grid (midpoints).
#' @return Data frame: gene, d_max, pair, d_bar.
wasserstein_by_type <- function(resid, cell_type, n_grid = 500L) {
  types <- sort(unique(cell_type))
  probs <- (seq_len(n_grid) - 0.5) / n_grid
  pairs <- utils::combn(length(types), 2L)
  out <- lapply(seq_len(nrow(resid)), function(g) {
    r <- resid[g, ]
    q <- .type_quantiles(r, cell_type, types, probs)
    w <- vapply(seq_len(ncol(pairs)), function(k) {
      a <- pairs[1L, k]
      b <- pairs[2L, k]
      s <- stats::sd(r[cell_type %in% types[c(a, b)]])
      if (s > 0) mean(abs(q[, a] - q[, b])) / s else 0
    }, numeric(1))
    bary <- rowMeans(q)
    s_all <- stats::sd(r)
    k <- which.max(w)
    data.frame(
      gene = rownames(resid)[g],
      d_max = w[k],
      pair = paste(types[pairs[, k]], collapse = " | "),
      d_bar = if (s_all > 0) mean(colMeans(abs(q - bary))) / s_all else 0,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, out)
}
