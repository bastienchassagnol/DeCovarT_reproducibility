# Helpers of the reference-omission benchmark (scripts/07_02_stats_omission.R).

#' Smallest RMSE of an estimate on the simplex when the classes in
#' `missing` are fixed at zero: sqrt((sum a_k^2 + A^2 / (C - |M|)) / C)
#' (ledger check V60i; same bound as scripts/04_07_stats_reference_misspecification.R).
#'
#' @param truth True fractions of the C classes.
#' @param missing Indices or names of the classes the reference lacks.
#' @return The bound.
rmse_bound <- function(truth, missing) {
  C <- length(truth)
  a <- truth[missing]
  if (!length(a) || sum(a) == 0) {
    return(0)
  }
  sqrt((sum(a^2) + sum(a)^2 / (C - length(a))) / C)
}

#' Aitchison distance between two compositions; parts below `delta`
#' (zeros, and solver residues such as 1e-25) are set to `delta` and the
#' others shrunk to keep the sum (multiplicative replacement).
#'
#' @param x,y Compositions on the same parts.
#' @param delta Value given to a zero part.
#' @return The distance (Euclidean distance of the clr coordinates).
aitchison_distance <- function(x, y, delta = 1e-4) {
  replace <- function(v) {
    v <- v / sum(v)
    z <- v < delta
    v[!z] <- v[!z] * (1 - sum(z) * delta)
    v[z] <- delta
    v
  }
  clr <- function(v) log(v) - mean(log(v))
  sqrt(sum((clr(replace(x)) - clr(replace(y)))^2))
}

#' Spill-over of one removal step: where the mass of the removed type k
#' goes, for one bulk.
#'
#' A_kj = (q_j^new - q_j^old) / q_k^old, the proportional closure
#' A0_kj = q_j^old / (1 - q_k^old) and the excess E_kj = A_kj - A0_kj
#' (rows of A and A0 sum to 1, rows of E to 0; ledger check V60k). A is not
#' defined when the old reference gives type k less than `min_mass`, nor A0
#' when it gives type k everything.
#'
#' @param old,new Named estimates of the reference before and after the
#'   removal; `new` lacks `removed`.
#' @param removed Name of the removed type.
#' @param min_mass Smallest old mass of `removed` for which A is reported.
#' @return Data frame, one row per type of `new`.
spill_step <- function(old, new, removed, min_mass = 1e-3) {
  stopifnot(removed %in% names(old), !removed %in% names(new),
    all(names(new) %in% names(old)))
  qk <- old[[removed]]
  delta <- new - old[names(new)]
  a0 <- if (1 - qk > 1e-6) old[names(new)] / (1 - qk) else rep(NA_real_, length(new))
  a <- if (qk >= min_mass) delta / qk else rep(NA_real_, length(new))
  data.frame(cell_type = names(new), q_removed = qk, q_old = unname(old[names(new)]),
    q_new = unname(new), delta = unname(delta), A = unname(a), A0 = unname(a0),
    E = unname(a - a0), stringsAsFactors = FALSE, row.names = NULL)
}

#' Mahalanobis and Gaussian 2-Wasserstein distances between two type laws
#' N(mu1, S1) and N(mu2, S2).
#'
#' Mahalanobis: Delta' ((S1 + S2) / 2)^-1 Delta, the square root reported.
#' W2^2 = ||Delta||^2 + tr S1 + tr S2 - 2 tr (S1^1/2 S2 S1^1/2)^1/2, the last
#' trace from the eigenvalues of R S2 R' with S1 = R'R (ledger group V8).
#' Diagonal covariances (vectors) use the closed forms.
#'
#' @param mu1,mu2 Mean profiles.
#' @param S1,S2 Covariance matrices, or variance vectors.
#' @return Named vector: mahalanobis, w2.
type_distances <- function(mu1, mu2, S1, S2) {
  d <- mu1 - mu2
  if (is.null(dim(S1))) {
    return(c(mahalanobis = sqrt(sum(d^2 / ((S1 + S2) / 2))),
      w2 = sqrt(sum(d^2) + sum((sqrt(S1) - sqrt(S2))^2))))
  }
  pooled <- chol((S1 + S2) / 2)
  maha <- sum(backsolve(pooled, d, transpose = TRUE)^2)
  R <- chol(S1)
  M <- R %*% S2 %*% t(R)
  ev <- pmax(eigen((M + t(M)) / 2, symmetric = TRUE, only.values = TRUE)$values, 0)
  w2 <- sum(d^2) + sum(diag(S1)) + sum(diag(S2)) - 2 * sum(sqrt(ev))
  c(mahalanobis = sqrt(maha), w2 = sqrt(max(w2, 0)))
}

#' Discrete Kantorovich coupling by log-domain Sinkhorn.
#'
#' Minimises <C, P> over the plans P with row sums `a` and column sums `b`
#' (mass may split), with an entropic term eps * sum P log P that is halved
#' until the transport cost moves by less than `tol` (warm start from the
#' previous potentials). The Hungarian algorithm does not apply: it needs
#' equal masses and a one-to-one plan.
#'
#' @param a,b Non-negative masses with the same total.
#' @param C Cost matrix, length(a) x length(b).
#' @param tol Change of the cost below which the halving stops.
#' @param eps_floor Smallest eps, relative to the cost range.
#' @param max_iter Sinkhorn iterations per eps.
#' @return The plan P, with attributes `cost` and `eps`.
sinkhorn_kantorovich <- function(a, b, C, tol = 1e-6, eps_floor = 1e-5, max_iter = 2e4) {
  stopifnot(length(a) == nrow(C), length(b) == ncol(C), abs(sum(a) - sum(b)) < 1e-8,
    all(a >= 0), all(b >= 0))
  P <- matrix(0, nrow(C), ncol(C), dimnames = dimnames(C))
  ia <- a > 0
  ib <- b > 0
  A <- a[ia]
  B <- b[ib]
  K <- C[ia, ib, drop = FALSE]
  span <- diff(range(K))
  if (span == 0) span <- 1
  row_lse <- function(M) { m <- apply(M, 1L, max); m + log(rowSums(exp(M - m))) }
  col_lse <- function(M) { m <- apply(M, 2L, max); m + log(colSums(exp(t(t(M) - m)))) }
  f <- numeric(length(A))
  g <- numeric(length(B))
  eps <- 0.1 * span
  cost_old <- Inf
  repeat {
    for (it in seq_len(max_iter)) {
      f <- eps * log(A) - eps * row_lse(t(t(-K) + g) / eps)
      g <- eps * log(B) - eps * col_lse((f - K) / eps)
      Q <- exp((outer(f, g, "+") - K) / eps)
      if (max(abs(rowSums(Q) - A)) < 1e-13) break
    }
    cost <- sum(Q * K)
    if (abs(cost - cost_old) < tol || eps < eps_floor * span) break
    cost_old <- cost
    eps <- eps / 2
  }
  P[ia, ib] <- Q
  structure(P, cost = cost, eps = eps)
}

# Self-checks of the coupling (plan of Stage 5): marginals, the 2 x 2 linear
# programme in closed form, and a zero-cost mapping that carries all mass.
local({
  a <- c(0.6, 0.4)
  b <- c(0.3, 0.7)
  for (C in list(matrix(c(0, 1, 1, 0), 2), matrix(c(1, 0, 0, 1), 2), matrix(c(0.2, 0.9, 0.5, 0.1), 2))) {
    P <- sinkhorn_kantorovich(a, b, C)
    stopifnot(max(abs(rowSums(P) - a)) < 1e-9, max(abs(colSums(P) - b)) < 1e-9)
    p11 <- if (C[1, 1] + C[2, 2] < C[1, 2] + C[2, 1]) min(a[1], b[1]) else max(0, a[1] - b[2])
    stopifnot(abs(P[1, 1] - p11) < 1e-6)
  }
  C <- rbind(c(0, 0, 1), c(1, 1, 0))
  P <- sinkhorn_kantorovich(c(0.7, 0.3), c(0.5, 0.2, 0.3), C)
  stopifnot(max(abs(P - rbind(c(0.5, 0.2, 0), c(0, 0, 0.3)))) < 1e-6)
  # Spill-over sums (V60k): rows of A and A0 sum to 1, rows of E to 0.
  s <- spill_step(c(x = 0.5, y = 0.3, k = 0.2), c(x = 0.6, y = 0.4), "k")
  stopifnot(abs(sum(s$A) - 1) < 1e-12, abs(sum(s$A0) - 1) < 1e-12, abs(sum(s$E)) < 1e-12)
  # Everything on the removed type: no closure to compare with.
  s <- spill_step(c(x = 0, y = 0, k = 1), c(x = 0.6, y = 0.4), "k")
  stopifnot(all(is.na(s$A0)), abs(sum(s$A) - 1) < 1e-12)
  # Distances: the matrix route equals the closed form on diagonal covariances.
  m <- type_distances(c(1, 2, 0), c(0, 1, 1), diag(c(1, 2, 3)), diag(c(2, 1, 1)))
  v <- type_distances(c(1, 2, 0), c(0, 1, 1), c(1, 2, 3), c(2, 1, 1))
  stopifnot(max(abs(m - v)) < 1e-10)
})
