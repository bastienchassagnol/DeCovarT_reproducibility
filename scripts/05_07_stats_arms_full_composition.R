# OPENBLAS_NUM_THREADS=1 setsid nohup Rscript --no-save --no-restore \
#   scripts/05_07_stats_arms_full_composition.R times=48h \
#   > "logs/05_07_arms_full_48h_$(date +%F).log" 2>&1 < /dev/null &
#
# Arguments: times=48h,72h,96h  cores=20  seed=1  design=150  tolerance=0.05
# draws=1024  scan=no  fit=new  reference=suppinger  nulls=yes
# A run resumes from its stored evaluations: when they are complete, draws=4096
# scan=yes gives the final tables in one round. `fit=stored` writes the tables
# again from the stored evaluations and fit, in about a minute; it goes through
# step 4 first when the integrals of a null hypothesis are not accurate enough.
#
# `reference=` takes another single-cell reference (ps2024_knowledge_wg,
# ps2024_spillover_wg: the embryo atlas with the matching classes or with every
# class, Figure 4j); its outputs go to a subfolder. `nulls=no` fits the full model
# and the intervals only: the laws of the null hypotheses are the widest, hence
# the hardest integrals, and Figure 4j does not use them.
#
# Early pulse against control, all cell types of the reference,
# integration error checked at every fit that is reported.
#
# Model of DeCovarT::fit_composition_groups(covariance = "spherical_group"):
# rho_i ~ N(m_g, tau_g^2 I) in ILR coordinates, and the likelihood of bulk i is
# its profile log-likelihood l_i(rho) integrated over this law. The fixed nodes
# of 05_04 miss the integral when the mass leaves the cloud, and the Gaussian
# route needs every type in every bulk. Here:
#   1. l_i is evaluated exactly on a design of compositions, zeros included as
#      proportions of 1e-7, and interpolated as a function of the proportions
#      (cubic radial basis functions, quadratic trend; one interpolator per
#      bulk). The design grows until the integrals under nine wide laws, which
#      reach the whole simplex, are right;
#   2. the integral at (m, tau) uses 1,024 quasi-random draws or more, three
#      quarters from a Student law with 5 degrees of freedom at the mode of the
#      integrand, one quarter from the group law; the full model, both omnibus
#      nulls and the profile likelihood-ratio intervals are fitted by SLSQP with
#      analytic gradients;
#   3. for each of these fits, fresh draws of the integrand of each bulk and of
#      the group law get the exact l_i. The log ratio of the exact and of the
#      interpolated integral (interpolation), plus the gap between the draws of
#      step 2 and four times as many new ones (rule), is the error of the
#      marginal. Above `tolerance` nats, the exact values join the design, the
#      number of draws doubles if the rule is at fault, and steps 1 to 3 run
#      again;
#   4. the laws of the null hypotheses are the widest. When their integrals only
#      are off, both nulls and the full model are fitted again from their
#      solutions, with four times as many draws;
#   5. a scan of each contrast over -0.9 to 0.9, from other starts, looks for
#      values outside the interval that the data do not reject. The interval is
#      extended to the outermost one;
#   6. a very wide law of one arm puts each of its batches at any pure cell type
#      with probability 1 / J, and leaves the common location to the other arm.
#      This limit bounds the statistic of the first null hypothesis, and counts
#      when the batches of an arm are close to a pure cell type (48 and 72 h).
#
# Outputs, output/early_wnt_inference/full_composition/[<reference>/]:
#   omnibus_<time>_<seed>.csv (`fitted`: statistic of the fits, whose
#   between-batch SD stops at 55; `limit`: that of step 6; `statistic`: the
#   smaller one), contrasts_<time>_<seed>.csv (with the deviance at zero change
#   and the lowest one outside the interval), scan_<time>_<seed>.csv,
#   vertices_<time>_<seed>.csv (log-likelihood of each bulk at each pure cell
#   type, below its maximum), integration_error_<time>_<seed>.csv,
#   evaluations_<time>_<seed>.rds, fit_<time>_<seed>.rds

root <- here::here()
source(file.path(root, "R", "02_00_utils.R"))
source(file.path(root, "R", "02_01_stats_quality_control.R"))
source(file.path(root, "R", "03_01_stats_covariance_estimation.R"))
source(file.path(root, "R", "04_01_stats_deconvolution.R"))

cli_value <- function(key, default) {
  hit <- grep(paste0("^", key, "="), commandArgs(TRUE), value = TRUE)
  if (!length(hit)) {
    return(default)
  }
  strsplit(sub("^[^=]*=", "", hit[[1L]]), ",", fixed = TRUE)[[1L]]
}
run_times <- cli_value("times", c("48h", "72h", "96h"))
cores <- as.integer(cli_value("cores", "20"))
seed <- as.integer(cli_value("seed", "1"))
n_design <- as.integer(cli_value("design", "150"))
tolerance <- as.numeric(cli_value("tolerance", "0.05"))
first_draws <- as.integer(cli_value("draws", "1024"))
first_scan <- cli_value("scan", "no") == "yes"
from_store <- cli_value("fit", "new") == "stored"
reference <- cli_value("reference", "suppinger")
with_nulls <- cli_value("nulls", "yes") == "yes"
out_dir <- file.path(root, "output", "early_wnt_inference", "full_composition")
if (reference != "suppinger") {
  out_dir <- file.path(out_dir, reference)
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
say <- function(...) message(format(Sys.time()), " | ", ...)

row_max <- function(x) as.vector(do.call(pmax, asplit(x, 2L)))
softmax_rows <- function(eta) {
  w <- exp(eta - row_max(eta))
  w / rowSums(w)
}

# Exact profile log-likelihoods of every bulk (columns of y) at every
# composition (rows of rho): one Cholesky factor per composition. Like the
# package, without the constant G / 2 log(2 pi).
exact_loglik <- function(rho, y, mu, sigma, V) {
  G <- nrow(mu)
  J <- ncol(mu)
  p <- softmax_rows(rho %*% t(V))
  one <- function(k) {
    s <- sigma %*% p[k, ]
    dim(s) <- c(G, G)
    ch <- chol(s)
    a <- backsolve(ch, cbind(mu %*% p[k, ], y), transpose = TRUE)
    m <- a[, 1L]
    r <- a[, -1L, drop = FALSE]
    r <- r - tcrossprod(m, crossprod(r, m) / sum(m^2))
    -G / 2 * (1 + log(colSums(r^2) / G)) - sum(log(diag(ch)))
  }
  got <- parallel::mclapply(
    seq_len(nrow(rho)),
    one,
    mc.cores = cores,
    mc.preschedule = nrow(rho) > 20L * cores
  )
  bad <- vapply(got, inherits, logical(1), "try-error")
  if (any(bad)) {
    stop(sum(bad), " evaluations failed: ", got[[which(bad)[[1L]]]])
  }
  do.call(rbind, got)
}

# Interpolator of one bulk --------------------------------------------------

trend <- function(x) {
  d <- ncol(x)
  pairs <- which(upper.tri(diag(d), diag = TRUE), arr.ind = TRUE)
  cbind(1, x, x[, pairs[, 1L], drop = FALSE] * x[, pairs[, 2L], drop = FALSE])
}
# Cubed distances between the rows of a and those of b, in one matrix product.
cubed_distance <- function(a, b) {
  s <- tcrossprod(cbind(rowSums(a^2), 1, -2 * a), cbind(1, rowSums(b^2), b))
  s[s < 0] <- 0
  s * sqrt(s)
}
# A proportion below 1e-7 of the largest one leaves the likelihood flat: the
# compositions are floored there, which makes l_i known however far rho goes.
floor_rho <- function(rho, V) {
  eta <- tcrossprod(rho, V)
  eta <- eta - row_max(eta)
  pmax(eta, log(1e-7)) %*% V
}
# The interpolator works on the proportions, not on the ILR coordinates: l_i is
# smooth up to the faces of the simplex there, and nearly quadratic. The matrix
# `scaling` turns the proportions into d coordinates in which the region of high
# likelihood is about a ball.
coordinates <- function(rho, V, scaling) {
  softmax_rows(tcrossprod(rho, V)) %*% scaling
}
ball_scaling <- function(rho, y, V) {
  near <- order(y, decreasing = TRUE)[seq_len(max(60L, sum(y > -8)))]
  x <- softmax_rows(tcrossprod(rho[near, , drop = FALSE], V)) %*% V
  d <- ncol(x)
  # The smallest ellipsoid around these compositions (algorithm of Khachiyan):
  # its shape does not depend on where the design is dense.
  q <- cbind(x, 1)
  u <- rep(1 / nrow(x), nrow(x))
  for (k in seq_len(300L)) {
    m <- rowSums((q %*% solve(crossprod(q, q * u), tol = 1e-25)) * q)
    j <- which.max(m)
    step <- (m[[j]] - d - 1) / ((d + 1) * (m[[j]] - 1))
    u <- (1 - step) * u
    u[[j]] <- u[[j]] + step
  }
  x <- sweep(x, 2L, drop(u %*% x))
  e <- eigen(crossprod(x, x * u), symmetric = TRUE)
  spread <- sqrt(pmax(e$values, e$values[[1L]] * 1e-6))
  V %*% e$vectors %*% diag(1 / spread, d)
}
solve_interpolator <- function(x, y, V, scaling) {
  centre <- colMeans(x)
  x <- sweep(x, 2L, centre)
  f <- trend(x)
  n <- nrow(x)
  k <- ncol(f)
  # The ridge of 1e-9 keeps the system regular when two centres nearly coincide.
  a <- rbind(
    cbind(cubed_distance(x, x) + diag(1e-9, n), f),
    cbind(t(f), matrix(0, k, k))
  )
  w <- solve(a, c(y, rep(0, k)), tol = 1e-22)
  list(
    x = x,
    centre = centre,
    w = w[seq_len(n)],
    b = w[n + seq_len(k)],
    V = V,
    scaling = scaling
  )
}
# Few centres make a fast interpolator: it starts from `first` and takes the
# compositions that it misses, until none is off by more than 0.005 nat (more
# below -8 nats, where the integrand has little mass). Values are cut at
# -`depth`.
interpolator <- function(rho, loglik, V, first, depth = 60, most = 2500L) {
  top <- max(loglik)
  y <- pmax(loglik - top, -depth)
  scaling <- ball_scaling(rho, y, V)
  x <- coordinates(rho, V, scaling)
  # Compositions that differ by a proportion of nearly zero are one centre.
  open <- which(
    !duplicated(rbind(
      round(200 * x[which.max(y), ]),
      round(200 * x)
    ))[-1L]
  )
  use <- c(which.max(y), intersect(first[y[first] > -depth], open))
  for (pass in seq_len(15L)) {
    it <- solve_interpolator(x[use, , drop = FALSE], y[use], V, scaling)
    fitted <- interpolate_at(it, x)
    gap <- abs(pmax(fitted, -depth) - y)
    gap[y < -30 & fitted < -30] <- 0
    bad <- setdiff(open[gap[open] > 0.005 + 0.02 * pmax(0, -8 - y[open])], use)
    if (!length(bad) || length(use) >= most) {
      break
    }
    # The worst ones, and a sample of the others: errors come in clusters.
    bad <- bad[order(gap[bad], decreasing = TRUE)]
    head_n <- min(length(bad), 60L)
    rest <- bad[-seq_len(head_n)]
    use <- c(
      use,
      bad[seq_len(head_n)],
      rest[unique(round(seq(
        1,
        length(rest),
        length.out = min(length(rest), 190L)
      )))]
    )
  }
  it$left <- max(gap[y > -8])
  it
}
# The maximum of l_i is known, hence the cap where the trend extrapolates.
# Blocks of 8,192 rows bound the size of the matrix of distances.
interpolate_at <- function(it, x) {
  z <- sweep(x, 2L, it$centre)
  block <- (seq_len(nrow(z)) - 1L) %/% 8192L
  v <- lapply(split(seq_along(block), block), function(k) {
    z_k <- z[k, , drop = FALSE]
    drop(cubed_distance(z_k, it$x) %*% it$w + trend(z_k) %*% it$b)
  })
  pmin(unlist(v, use.names = FALSE), 0.01)
}
interpolate <- function(it, rho) {
  interpolate_at(it, coordinates(rho, it$V, it$scaling))
}

# Integral of one bulk at one group law --------------------------------------

# Value, gradient and Hessian of the interpolated log-likelihood at one point.
expand <- function(it, r) {
  d <- length(r)
  eta <- drop(it$V %*% r)
  p <- exp(eta - max(eta))
  p <- p / sum(p)
  z <- drop(p %*% it$scaling) - it$centre
  delta <- rep(z, each = nrow(it$x)) - it$x
  dist <- sqrt(rowSums(delta^2))
  q <- matrix(0, d, d)
  q[upper.tri(q, diag = TRUE)] <- it$b[-seq_len(d + 1L)]
  q <- q + t(q)
  linear <- it$b[1L + seq_len(d)]
  gradient <- drop(crossprod(delta, 3 * it$w * dist)) + linear + drop(q %*% z)
  hessian <- diag(3 * sum(it$w * dist), d) +
    3 * crossprod(delta, delta * (it$w / pmax(dist, 1e-10))) +
    q
  # Chain rule through the softmax: with A = diag(p) - p p', the gradient in the
  # log-proportions is g = A dl/dp, and the Hessian A H A + diag(g) - g p' - p g'.
  to_eta <- (diag(p) - tcrossprod(p)) %*% it$scaling
  g <- drop(to_eta %*% gradient)
  curvature <- to_eta %*%
    hessian %*%
    t(to_eta) +
    diag(g) -
    tcrossprod(g, p) -
    tcrossprod(p, g)
  list(
    value = sum(it$w * dist^3) +
      it$b[[1L]] +
      sum(linear * z) +
      0.5 * sum(z * (q %*% z)),
    gradient = drop(crossprod(it$V, g)),
    hessian = crossprod(it$V, curvature %*% it$V)
  )
}
mode_of <- function(it, m, tau, start) {
  d <- length(m)
  target <- function(e, r) e$value - 0.5 * sum((r - m)^2) / tau^2
  climb <- function(r) {
    e <- expand(it, r)
    f <- target(e, r)
    for (k in seq_len(60L)) {
      g <- e$gradient - (r - m) / tau^2
      ev <- eigen(diag(1 / tau^2, d) - e$hessian, symmetric = TRUE)
      lam <- pmax(ev$values, 0.25 / tau^2)
      step <- drop(ev$vectors %*% (crossprod(ev$vectors, g) / lam))
      size <- 1
      repeat {
        r_new <- r + size * step
        e_new <- expand(it, r_new)
        f_new <- target(e_new, r_new)
        if (is.finite(f_new) && f_new >= f - 1e-9) {
          break
        }
        size <- size / 2
        if (size < 1e-6) return(list(r = r, f = f, e = e))
      }
      gain <- f_new - f
      r <- r_new
      e <- e_new
      f <- f_new
      if (gain < 1e-9) break
    }
    list(r = r, f = f, e = e)
  }
  best <- climb(start)
  other <- climb(m)
  if (other$f > best$f + 1e-6) {
    best <- other
  }
  # The law of the group bounds the variance of the integrand where l_i is flat.
  ev <- eigen(diag(1 / tau^2, d) - best$e$hessian, symmetric = TRUE)
  sd <- 1 / sqrt(pmax(ev$values, 0.25 / tau^2))
  # The symmetric root, unlike the eigenvectors, is continuous in (m, tau).
  list(mode = best$r, lower = ev$vectors %*% (sd * t(ev$vectors)))
}
# Draws of the importance law of an integrand: three quarters from a Student law
# with 5 degrees of freedom at the mode, one quarter from the group law itself.
# The second part reaches every place where the integrand can have mass.
mixture_draws <- function(n, d, seed) {
  n_group <- n %/% 4L
  u <- DeCovarT::standard_normal_nodes(
    d + 1L,
    "qmc",
    n_draws = n - n_group,
    seed = seed
  )$nodes
  chi <- stats::qchisq(stats::pnorm(u[, d + 1L]), 5)
  list(
    t = u[, seq_len(d), drop = FALSE] / sqrt(chi / 5),
    z = DeCovarT::standard_normal_nodes(
      d,
      "qmc",
      n_draws = n_group,
      seed = seed + 500L
    )$nodes
  )
}
integrand <- function(it, m, tau, at, draws) {
  d <- length(m)
  rho <- rbind(
    tcrossprod(draws$t, at$lower) + rep(at$mode, each = nrow(draws$t)),
    draws$z * tau + rep(m, each = nrow(draws$z))
  )
  fitted <- interpolate(it, rho)
  dev <- rowSums(sweep(rho, 2L, m)^2)
  # Log densities of the group law and of the Student law.
  log_group <- -d / 2 * log(2 * pi) - d * log(tau) - 0.5 * dev / tau^2
  t2 <- rowSums(tcrossprod(sweep(rho, 2L, at$mode), solve(at$lower))^2)
  log_student <- lgamma((5 + d) / 2) -
    lgamma(5 / 2) -
    d / 2 * log(5 * pi) -
    (5 + d) / 2 * log1p(t2 / 5) -
    sum(log(svd(at$lower)$d))
  high <- pmax(log_group, log_student)
  log_q <- high +
    log(0.25 * exp(log_group - high) + 0.75 * exp(log_student - high))
  log_w <- fitted + log_group - log_q
  top <- max(log_w)
  w <- exp(log_w - top)
  list(
    value = top + log(mean(w)),
    w = w / sum(w),
    rho = rho,
    fitted = fitted,
    dev = dev
  )
}

# Group model: theta = (m0, m1, log tau0, log tau1) ---------------------------

make_model <- function(its, group, V, draws, starts) {
  d <- ncol(V)
  modes <- starts
  # Mean composition of a law: antithetic quasi-random nodes, scaled to unit
  # covariance, because a wide law makes the softmax a step function that few
  # Gauss-Hermite nodes miss.
  z <- DeCovarT::standard_normal_nodes(d, "qmc", n_draws = 2048L, seed = 1L)
  z <- rbind(z$nodes, -z$nodes)
  z <- z %*% solve(chol(crossprod(z) / nrow(z)))
  comp <- list(nodes = z, weights = rep(1 / nrow(z), nrow(z)))
  loglik <- function(theta) {
    value <- 0
    gradient <- numeric(length(theta))
    for (i in seq_along(its)) {
      g <- group[[i]]
      m <- theta[g * d + seq_len(d)]
      tau <- exp(theta[2L * d + 1L + g])
      at <- mode_of(its[[i]], m, tau, modes[i, ])
      modes[i, ] <<- at$mode
      x <- integrand(its[[i]], m, tau, at, draws)
      value <- value + x$value
      # Fisher's identity: the score is the mean of the complete-data score.
      at_m <- g * d + seq_len(d)
      gradient[at_m] <- gradient[at_m] + (colSums(x$rho * x$w) - m) / tau^2
      at_t <- 2L * d + 1L + g
      gradient[at_t] <- gradient[at_t] + sum(x$dev * x$w) / tau^2 - d
    }
    list(value = value, gradient = gradient)
  }
  # Mean composition of an arm and its derivatives in (m, log tau).
  composition <- function(m, tau) {
    z <- comp$nodes * tau
    p <- softmax_rows((z + rep(m, each = nrow(z))) %*% t(V))
    pi <- colSums(p * comp$weights)
    pv <- p %*% V
    dm <- vapply(
      seq_len(d),
      function(k) {
        colSums(p * (rep(V[, k], each = nrow(p)) - pv[, k]) * comp$weights)
      },
      numeric(nrow(V))
    )
    zv <- z %*% t(V)
    dt <- colSums(p * (zv - rowSums(p * zv)) * comp$weights)
    list(pi = pi, jacobian = cbind(dm, dt))
  }
  # Location of the law of SD tau whose mean composition is `target`: Newton on
  # E log sum exp(V(b + tau z)) - target' V b, strictly convex in b.
  invert_mean <- function(target, tau, start) {
    z <- comp$nodes * tau
    at <- function(b) {
      eta <- (z + rep(b, each = nrow(z))) %*% t(V)
      top <- row_max(eta)
      w <- exp(eta - top)
      s <- rowSums(w)
      p <- w / s
      pi <- colMeans(p)
      list(
        potential = mean(top + log(s)) - sum(target * drop(V %*% b)),
        gradient = drop(crossprod(V, pi - target)),
        hessian = crossprod(V, (diag(pi) - crossprod(p) / nrow(p)) %*% V),
        gap = max(abs(pi - target))
      )
    }
    b <- start
    now <- at(b)
    for (iter in seq_len(100L)) {
      if (now$gap < 1e-12) {
        break
      }
      step <- -solve(now$hessian, now$gradient, tol = 1e-30)
      size <- 1
      repeat {
        new <- at(b + size * step)
        if (new$potential <= now$potential + 1e-12 || size < 1e-8) {
          break
        }
        size <- size / 2
      }
      b <- b + size * step
      now <- new
    }
    b
  }
  arm_at <- function(g) c(g * d + seq_len(d), 2L * d + 1L + g)
  arm <- function(theta, g) {
    composition(theta[g * d + seq_len(d)], exp(theta[2L * d + 1L + g]))
  }
  # Each fit is unconstrained: `expand_free` maps its free parameters to theta,
  # and gives the derivatives of theta (rows) with respect to them (columns).
  maximise <- function(
    start,
    lower,
    upper,
    expand_free,
    maxeval = 150L,
    ftol = 1e-4
  ) {
    memo <- list(x = NULL)
    at <- function(x) {
      if (!identical(x, memo$x)) {
        th <- expand_free(x)
        memo <<- if (is.null(th)) {
          list(x = x, value = -1e6, gradient = numeric(length(x)))
        } else {
          l <- loglik(th$theta)
          list(
            x = x,
            value = l$value,
            gradient = drop(crossprod(th$jacobian, l$gradient)),
            theta = th$theta
          )
        }
      }
      memo
    }
    got <- nloptr::slsqp(
      pmin(pmax(start, lower), upper),
      fn = function(x) -at(x)$value,
      gr = function(x) -at(x)$gradient,
      lower = lower,
      upper = upper,
      control = list(maxeval = maxeval, ftol_abs = ftol, xtol_rel = 1e-6)
    )
    end <- at(got$par)
    if (is.null(end$theta)) {
      return(NULL)
    }
    list(
      theta = end$theta,
      loglik = end$value,
      convergence = got$convergence
    )
  }
  # ILR coordinates of 18 are proportions below 1e-7, where the likelihood is
  # flat. A between-batch SD of 55 (exp 4) is a law that puts each batch at a
  # vertex: the likelihood of a null hypothesis no longer changes beyond.
  LOW <- c(rep(-60, d), log(1e-3), log(1e-3))
  HIGH <- c(rep(60, d), 4, 4)
  fit_full <- function(theta) {
    order <- c(seq_len(d), 2L * d + 1:2, d + seq_len(d))
    maximise(
      theta[order],
      c(LOW, LOW[seq_len(d)]),
      c(HIGH, HIGH[seq_len(d)]),
      function(x) {
        list(
          theta = x[order(order)],
          jacobian = diag(length(x))[order(order), ]
        )
      },
      # An absent type leaves a flat valley in the location of its arm.
      maxeval = 500L,
      ftol = 1e-6
    )
  }
  # Same ILR location in both arms.
  fit_ilr <- function(theta) {
    jacobian <- rbind(
      cbind(diag(d), matrix(0, d, 2L)),
      cbind(diag(d), matrix(0, d, 2L)),
      cbind(matrix(0, 2L, d), diag(2L))
    )
    maximise(theta[c(seq_len(d), 2L * d + 1:2)], LOW, HIGH, function(x) {
      list(theta = drop(jacobian %*% x), jacobian = jacobian)
    })
  }
  # Same mean composition: the location of arm s solves pi_s = pi_f.
  fit_proportion <- function(theta, s) {
    f <- 1L - s
    maximise(
      theta[c(f * d + seq_len(d), 2L * d + 1:2)],
      LOW,
      HIGH,
      function(x) {
        th <- numeric(2L * d + 2L)
        th[f * d + seq_len(d)] <- x[seq_len(d)]
        th[2L * d + 1:2] <- x[d + 1:2]
        free <- arm(th, f)
        m <- tryCatch(
          invert_mean(
            free$pi,
            exp(x[[d + 1L + s]]),
            x[seq_len(d)]
          ),
          error = function(e) NULL
        )
        if (is.null(m) || !all(is.finite(m)) || max(abs(m)) > 300) {
          return(NULL)
        }
        th[s * d + seq_len(d)] <- m
        solved <- arm(th, s)
        jac <- matrix(0, 2L * d + 2L, d + 2L)
        jac[f * d + seq_len(d), seq_len(d)] <- diag(d)
        jac[2L * d + 1:2, d + 1:2] <- diag(2L)
        # ILR derivatives of the two means: V' d pi.
        inverse <- tryCatch(
          solve(crossprod(V, solved$jacobian[, seq_len(d)]), tol = 1e-25),
          error = function(e) NULL
        )
        if (is.null(inverse)) {
          return(NULL)
        }
        jac[s * d + seq_len(d), c(seq_len(d), d + 1L + f)] <- inverse %*%
          crossprod(V, free$jacobian)
        jac[s * d + seq_len(d), d + 1L + s] <- -inverse %*%
          crossprod(V, solved$jacobian[, d + 1L])
        list(theta = th, jacobian = jac)
      }
    )
  }
  # pi_1j - pi_0j = v: the location of arm s is Q a + t u, with u the direction
  # that raises type j alone, and t solves the constraint.
  fit_contrast <- function(theta, j, v, s) {
    f <- 1L - s
    u <- crossprod(V, diag(nrow(V))[, j] - 1 / nrow(V))
    u <- drop(u / sqrt(sum(u^2)))
    Q <- qr.Q(qr(cbind(u, diag(d))))[, 1L + seq_len(d - 1L), drop = FALSE]
    sign <- if (s == 1L) 1 else -1
    maximise(
      c(
        theta[f * d + seq_len(d)],
        theta[2L * d + 1:2],
        crossprod(Q, theta[s * d + seq_len(d)])
      ),
      c(LOW, rep(-60, d - 1L)),
      c(HIGH, rep(60, d - 1L)),
      function(x) {
        th <- numeric(2L * d + 2L)
        th[f * d + seq_len(d)] <- x[seq_len(d)]
        th[2L * d + 1:2] <- x[d + 1:2]
        free <- arm(th, f)
        target <- free$pi[[j]] + sign * v
        if (target <= 0 || target >= 1) {
          return(NULL)
        }
        base <- drop(Q %*% x[-seq_len(d + 2L)])
        tau <- exp(x[[d + 1L + s]])
        gap <- function(t) {
          stats::qlogis(composition(base + t * u, tau)$pi[[j]]) -
            stats::qlogis(target)
        }
        t <- tryCatch(
          stats::uniroot(gap, c(-300, 300), tol = 1e-9)$root,
          error = function(e) NULL
        )
        if (is.null(t)) {
          return(NULL)
        }
        th[s * d + seq_len(d)] <- base + t * u
        solved <- arm(th, s)$jacobian[j, ]
        slope <- sum(solved[seq_len(d)] * u)
        # dt from: d pi_s = d pi_f along every free parameter.
        dt <- numeric(length(x))
        dt[seq_len(d)] <- free$jacobian[j, seq_len(d)] / slope
        dt[[d + 1L + f]] <- free$jacobian[j, d + 1L] / slope
        dt[[d + 1L + s]] <- -solved[[d + 1L]] / slope
        dt[-seq_len(d + 2L)] <- -crossprod(Q, solved[seq_len(d)]) / slope
        jac <- matrix(0, 2L * d + 2L, length(x))
        jac[f * d + seq_len(d), seq_len(d)] <- diag(d)
        jac[2L * d + 1:2, d + 1:2] <- diag(2L)
        jac[s * d + seq_len(d), -seq_len(d + 2L)] <- Q
        jac[s * d + seq_len(d), ] <- jac[s * d + seq_len(d), ] +
          tcrossprod(u, dt)
        list(theta = th, jacobian = jac)
      }
    )
  }
  list(
    d = d,
    V = V,
    loglik = loglik,
    arm = arm,
    fit_full = fit_full,
    fit_ilr = fit_ilr,
    fit_proportion = fit_proportion,
    fit_contrast = fit_contrast
  )
}

best_of <- function(jobs) {
  fits <- parallel::mclapply(
    jobs,
    function(f) tryCatch(f(), error = function(e) NULL),
    mc.cores = min(cores, length(jobs)),
    mc.preschedule = FALSE
  )
  fits <- Filter(is.list, fits)
  if (!length(fits)) {
    stop("No start reached a fit.")
  }
  fits[[which.max(vapply(fits, `[[`, numeric(1), "loglik"))]]
}

# Full model, two nulls, and the two ends of the interval of each cell type.
fit_all <- function(
  model,
  rho_start,
  group,
  types,
  former = NULL,
  quick = NULL
) {
  d <- model$d
  m0 <- colMeans(rho_start[group == 0L, , drop = FALSE])
  m1 <- colMeans(rho_start[group == 1L, , drop = FALSE])
  wide <- max(1, sqrt(mean((m1 - m0)^2)))
  # The likelihood climbs slowly as an absent type tends to zero, so the search
  # also starts from that limit.
  without_rare <- function(g, below) {
    p <- colMeans(softmax_rows(tcrossprod(
      rho_start[group == g, , drop = FALSE],
      model$V
    )))
    p[p < below] <- 1e-7
    drop(log(p) %*% model$V)
  }
  full_starts <- c(
    lapply(c(0.03, 0.15, 0.6), function(s) c(m0, m1, log(s), log(s))),
    lapply(c(0.001, 0.01, 0.03), function(below) {
      c(without_rare(0L, below), without_rare(1L, below), log(c(0.03, 0.03)))
    }),
    lapply(former$restart, `[[`, "theta"),
    if (!is.null(former)) list(former$main$full$theta)
  )
  full <- best_of(lapply(full_starts, function(s) {
    function() model$fit_full(s)
  }))
  # The location of arm g of the full model for both arms, the other one with a
  # wide law.
  other_wide <- function(g, s) {
    spread <- full$theta[2L * d + 1:2]
    spread[[2L - g]] <- log(s)
    c(rep(full$theta[g * d + seq_len(d)], 2L), spread)
  }
  # Under a null, one arm sits far from the common location.
  null_starts <- c(
    lapply(c(10, 50), function(s) other_wide(1L, s)),
    lapply(c(10, 50), function(s) other_wide(0L, s)),
    list(
      c(m0, m0, log(0.1), log(wide)),
      c(m1, m1, log(wide), log(0.1)),
      c(m0 + m1, m0 + m1, 2 * log(wide), 2 * log(wide)) / 2
    ),
    lapply(c(3, 10, 40), function(s) c(m1, m1, log(s), log(0.05))),
    lapply(c(3, 10, 40), function(s) c(m0, m0, log(0.05), log(s))),
    if (!is.null(former)) {
      list(former$main$ilr$theta, former$main$proportion$theta)
    }
  )
  main <- list(full = full)
  if (with_nulls) {
    main$ilr <- best_of(lapply(null_starts, function(s) {
      function() model$fit_ilr(s)
    }))
    main$proportion <- best_of(unlist(
      lapply(null_starts, function(s) {
        lapply(0:1, function(k) function() model$fit_proportion(s, k))
      }),
      recursive = FALSE
    ))
  }
  cut <- stats::qchisq(0.95, 1)
  pi0 <- model$arm(full$theta, 0L)$pi
  pi1 <- model$arm(full$theta, 1L)$pi
  estimate <- pi1 - pi0
  # The arm solved for is the one whose proportion is away from 0 and 1.
  arm_solved <- function(j) {
    if (abs(pi1[[j]] - 0.5) < abs(pi0[[j]] - 0.5)) 1L else 0L
  }
  # Crossing of the cut-off outwards, from the maximum or from the fit `from` at
  # a value that is not rejected. The signed root of the likelihood ratio is
  # close to linear in the contrast near the maximum only.
  find_end <- function(j, direction, from = NULL) {
    s <- arm_solved(j)
    inside <- if (is.null(from)) {
      list(value = estimate[[j]], root = 0, fit = full)
    } else {
      from
    }
    step <- if (is.null(from)) max(abs(estimate[[j]]) / 10, 0.002) else 0.01
    outside <- NULL
    v <- inside$value + direction * step
    for (k in seq_len(30L)) {
      v <- if (direction > 0) min(v, 0.9999) else max(v, -0.9999)
      f <- tryCatch(
        model$fit_contrast(inside$fit$theta, j, v, s),
        error = function(e) NULL
      )
      root <- if (is.null(f)) {
        Inf
      } else {
        sqrt(max(0, 2 * (full$loglik - f$loglik)))
      }
      if (is.finite(root) && f$loglik > full$loglik + 0.02) {
        return(list(value = NA_real_, type = "restart", fit = f))
      }
      if (abs(root - sqrt(cut)) < 0.01) {
        return(list(value = v, type = "profile", fit = f))
      }
      if (root > sqrt(cut)) {
        outside <- list(value = v, root = root)
      } else {
        inside <- list(value = v, root = root, fit = f)
      }
      reach <- abs(v - estimate[[j]])
      v <- if (is.null(outside) && is.null(from)) {
        inside$value +
          direction * reach * min(2, sqrt(cut) / max(root, 0.2) - 1)
      } else if (is.null(outside)) {
        step <- 2 * step
        inside$value + direction * step
      } else if (is.finite(outside$root)) {
        inside$value +
          (outside$value - inside$value) *
            min(
              0.95,
              max(
                0.05,
                (sqrt(cut) - inside$root) / (outside$root - inside$root)
              )
            )
      } else {
        (inside$value + outside$value) / 2
      }
      if (
        !is.null(outside) &&
          abs(outside$value - inside$value) < 1e-5 ||
          abs(v) >= 0.9999 && abs(inside$value) >= 0.9999
      ) {
        return(list(value = inside$value, type = "boundary", fit = inside$fit))
      }
    }
    list(value = inside$value, type = "unfinished", fit = inside$fit)
  }
  ends <- expand.grid(j = seq_along(types), direction = c(-1, 1))
  got <- parallel::mclapply(
    seq_len(nrow(ends)),
    function(k) find_end(ends$j[[k]], ends$direction[[k]]),
    mc.cores = min(cores, nrow(ends)),
    mc.preschedule = FALSE
  )
  bad <- vapply(got, inherits, logical(1), "try-error")
  if (any(bad)) {
    stop("interval search: ", got[[which(bad)[[1L]]]])
  }
  value <- vapply(got, function(x) as.numeric(x$value), numeric(1))
  kind <- vapply(got, `[[`, "", "type")
  low <- ends$direction < 0
  # `find_end` follows the maximum outwards and stops at the first crossing. The
  # scan looks for other maxima beyond it: values on a grid, 0 included, and
  # close to the ends, from the nulls and from laws with one wide arm.
  far <- NULL
  if (!is.null(quick)) {
    grid <- c(0.02, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.7, 0.9)
    near <- c(0.01, 0.02, 0.03, 0.05)
    lower <- ifelse(is.finite(value[low]), value[low], estimate)
    upper <- ifelse(is.finite(value[!low]), value[!low], estimate)
    jobs <- do.call(
      rbind,
      lapply(seq_along(types), function(j) {
        v <- c(0, grid, -grid, lower[[j]] - near, upper[[j]] + near)
        v <- v[v == 0 | v < lower[[j]] | v > upper[[j]]]
        data.frame(v = v[abs(v) <= 0.9], j = j)
      })
    )
    wide_arm <- function(g, s) {
      theta <- full$theta
      theta[2L * d + 1L + g] <- log(s)
      theta
    }
    scan_starts <- list(
      full$theta,
      main$ilr$theta,
      main$proportion$theta,
      wide_arm(0L, 3),
      wide_arm(1L, 3),
      wide_arm(0L, 15),
      wide_arm(1L, 15)
    )
    scan_starts <- Filter(Negate(is.null), scan_starts)
    # Every start with 256 draws, then the best one of each value with them all.
    one_fit <- function(with, theta, job) {
      tryCatch(
        with$fit_contrast(theta, job$j, job$v, arm_solved(job$j)),
        error = function(e) NULL
      )
    }
    runs <- expand.grid(
      job = seq_len(nrow(jobs)),
      start = seq_along(scan_starts)
    )
    rough <- parallel::mclapply(
      seq_len(nrow(runs)),
      function(k) {
        one_fit(quick, scan_starts[[runs$start[[k]]]], jobs[runs$job[[k]], ])
      },
      mc.cores = cores,
      mc.preschedule = FALSE
    )
    height <- function(fits) {
      vapply(fits, function(f) if (is.list(f)) f$loglik else -Inf, numeric(1))
    }
    got_l <- height(rough)
    best <- vapply(
      split(seq_along(got_l), runs$job),
      function(k) k[which.max(got_l[k])],
      integer(1)
    )
    fits <- parallel::mclapply(
      seq_len(nrow(jobs)),
      function(k) {
        f <- rough[[best[[k]]]]
        if (is.list(f)) one_fit(model, f$theta, jobs[k, ]) else NULL
      },
      mc.cores = cores,
      mc.preschedule = FALSE
    )
    far <- list(
      table = data.frame(
        cell_type = types[jobs$j],
        value = jobs$v,
        deviance = 2 * (full$loglik - height(fits))
      ),
      fits = fits
    )
    # Outermost value of each side that is not rejected: the interval goes on to
    # the next crossing.
    further <- parallel::mclapply(
      seq_len(nrow(ends)),
      function(k) {
        side <- ends$direction[[k]]
        open <- which(
          jobs$j == ends$j[[k]] &
            side *
              (jobs$v -
                c(lower, upper)[[
                  ends$j[[k]] + if (side > 0) length(types) else 0L
                ]]) >
              0 &
            far$table$deviance < cut
        )
        if (!length(open)) {
          return(NULL)
        }
        k_out <- open[which.max(side * jobs$v[open])]
        find_end(
          ends$j[[k]],
          side,
          list(
            value = jobs$v[[k_out]],
            root = sqrt(max(0, far$table$deviance[[k_out]])),
            fit = fits[[k_out]]
          )
        )
      },
      mc.cores = min(cores, nrow(ends)),
      mc.preschedule = FALSE
    )
    moved <- which(vapply(further, is.list, NA))
    got[moved] <- further[moved]
    value[moved] <- vapply(further[moved], `[[`, numeric(1), "value")
    kind[moved] <- vapply(further[moved], `[[`, "", "type")
    kind[moved][kind[moved] == "profile"] <- "extended"
    far$table$outside <- jobs$v < value[low][jobs$j] |
      jobs$v > value[!low][jobs$j]
  }
  list(
    main = main,
    ends = got,
    far = far,
    restart = lapply(got[kind == "restart"], `[[`, "fit"),
    omnibus = if (with_nulls) {
      data.frame(
        null = c("ilr", "proportion"),
        statistic = 2 *
          (full$loglik - c(main$ilr$loglik, main$proportion$loglik)),
        df = d
      )
    },
    contrasts = data.frame(
      cell_type = types,
      control = pi0,
      early = pi1,
      estimate = estimate,
      lower = value[low],
      upper = value[!low],
      lower_type = kind[low],
      upper_type = kind[!low]
    ),
    tau = exp(full$theta[2L * d + 1:2])
  )
}

statistics <- function(res) {
  if (with_nulls) {
    paste(
      "; chi-square",
      paste(signif(res$omnibus$statistic, 4), collapse = " / ")
    )
  }
}

for (tm in run_times) {
  # Inputs: the panel, the covariances at the selected intensity, the bulks and
  # the stored estimates of the main benchmark.
  dirs <- reference_dirs(reference, root)
  moments <- readRDS(file.path(
    dirs$plugin,
    paste0("moments_", tm, "_welch.rds")
  ))
  lsel <- utils::read.csv(file.path(dirs$deconvolution, "lambda_selection.csv"))
  lsel <- lsel[
    lsel$time == tm &
      lsel$gene_set == "welch" &
      lsel$family == "shrinkage" &
      lsel$selected_profile %in% c(TRUE, "TRUE"),
  ]
  lambda <- unique(lsel$tuning)
  # One intensity per time: when the arms disagree, that of the control arm, as in
  # 04_07_stats_reference_ilr.R.
  if (length(lambda) > 1L) {
    lambda <- lsel$tuning[lsel$arm == "standard"]
  }
  stopifnot(length(lambda) == 1L)
  mu <- moments$mu
  types <- colnames(mu)
  J <- length(types)
  sigma_array <- build_sigma(moments, "shrinkage", lambda = lambda)
  htseq <- read_bulk_htseq(file.path(
    root,
    "data",
    "raw",
    "GSE229386_AllHTSeqCountsWithGeneNames.txt.gz"
  ))
  design <- bulk_sample_design(colnames(htseq$counts))
  slots <- readRDS(file.path(dirs$tier_01, "scored_slots.rds"))
  samples <- design$sample_id[design$time == tm]
  y <- as.matrix(bulk_symbol_counts(htseq, slots$shared, moments$genes)[
    moments$genes,
    samples
  ])
  rm(slots, htseq)
  group <- as.integer(design$arm[match(samples, design$sample_id)] == "early")
  est <- read_fit_store(
    file.path(dirs$deconvolution, "fits", tm),
    "shrinkage",
    "estimates"
  )
  est <- est[
    est$family %in%
      "shrinkage" &
      est$gene_set == "welch" &
      abs(est$tuning - lambda) < 1e-9,
  ]
  p_hat <- t(vapply(
    samples,
    function(s) {
      e <- est[est$sample_id == s, ]
      stats::setNames(e$proportion, e$cell_type)[types]
    },
    numeric(J)
  ))
  V <- DeCovarT::helmert_basis(J)
  d <- J - 1L
  # The one-Cholesky evaluation equals the function of the package.
  test_rho <- drop(DeCovarT::isometric_log_ratio(rep(1 / J, J)))
  package <- DeCovarT::profile_loglik_single_cell_ilr(
    test_rho,
    y[, 1L],
    mu,
    sigma_array,
    V
  )
  sigma <- matrix(sigma_array, ncol = J)
  rm(sigma_array, moments)
  invisible(gc())
  mine <- exact_loglik(matrix(test_rho, 1L), y, mu, sigma, V)[1L, 1L]
  stopifnot(abs(mine - package) < 1e-5 * abs(package))
  say(tm, ": ", nrow(mu), " genes, ", J, " types, lambda ", lambda)

  # Initial design: around each estimate, absent types at 1e-7 to 1e-2 or below.
  floored <- pmax(p_hat, 1e-5)
  rho_start <- log(floored) %*% V
  start_design <- function(n, floor_share) {
    do.call(
      rbind,
      lapply(seq_along(samples), function(i) {
        p <- matrix(p_hat[i, ], n, J, byrow = TRUE)
        small <- p < 1e-3
        k <- sum(small)
        p[small] <- ifelse(
          stats::runif(k) < floor_share,
          1e-9,
          10^stats::runif(k, -7, -2)
        )
        spread <- sample(c(0.1, 0.3, 1), n, replace = TRUE)
        jitter <- matrix(stats::rnorm(n * d), n) * spread
        log(p) %*% V + jitter
      })
    )
  }
  # The exact evaluations are the long part: kept, so that a run can resume.
  store <- file.path(out_dir, sprintf("evaluations_%s_%d.rds", tm, seed))
  if (file.exists(store)) {
    kept <- readRDS(store)
    stopifnot(identical(kept$genes, rownames(y)), kept$lambda == lambda)
    rho <- kept$rho
    loglik <- kept$loglik
    has_faces <- isTRUE(kept$faces)
  } else {
    kept <- NULL
    has_faces <- FALSE
    rho <- withr::with_seed(seed, start_design(n_design, 0))
    loglik <- exact_loglik(rho, y, mu, sigma, V)
  }
  # A wide law gives mass to the faces of the simplex, far from the estimates:
  # every subset of the types, three times per bulk, and a grid of the whole
  # simplex when there are three types. With more than eight types, 256 random
  # subsets, whose sizes are uniform.
  face_design <- function(copies) {
    support <- if (J <= 8L) {
      as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), J)))
    } else {
      t(vapply(
        sample.int(J, 256L, replace = TRUE),
        function(k) seq_len(J) %in% sample.int(J, k),
        logical(J)
      ))
    }
    support <- support[rowSums(support) > 0L, , drop = FALSE]
    support <- support[rep(seq_len(nrow(support)), copies), , drop = FALSE]
    do.call(
      rbind,
      lapply(seq_along(samples), function(i) {
        centre <- log(pmax(p_hat[i, ], 0.01))
        log_p <- matrix(centre, nrow(support), J, byrow = TRUE) +
          stats::rnorm(length(support), sd = 0.7)
        log_p[!support] <- log(1e-9)
        log_p %*% V
      })
    )
  }
  if (!has_faces) {
    extra <- withr::with_seed(
      seed + 100L,
      rbind(start_design(40L, 0.5), face_design(3L))
    )
    if (J == 3L) {
      # Log-ratios to the most abundant type.
      steps <- seq(-16, 4, by = 0.5)
      grid <- matrix(0, length(steps)^2, J)
      grid[, -which.max(colMeans(p_hat))] <- as.matrix(
        expand.grid(steps, steps)
      )
      extra <- rbind(extra, grid %*% V)
    }
    rho <- rbind(rho, extra)
    loglik <- rbind(loglik, exact_loglik(extra, y, mu, sigma, V))
  }
  # A design that fills the region of high likelihood of every bulk sample, a
  # ball in the coordinates of the interpolator. Its part outside the simplex is
  # moved to the closest face.
  fill_design <- function(copies) {
    do.call(
      rbind,
      lapply(seq_along(samples), function(i) {
        y_i <- pmax(loglik[, i] - max(loglik[, i]), -60)
        scaling <- ball_scaling(rho, y_i, V)
        best <- coordinates(rho[which.max(y_i), , drop = FALSE], V, scaling)
        u <- matrix(stats::rnorm(copies * d), copies)
        u <- u /
          sqrt(rowSums(u^2)) *
          1.6 *
          sqrt(d) *
          stats::runif(copies)^(1 / d)
        inverse <- solve(crossprod(V, scaling))
        p <- 1 / J + sweep(u, 2L, best, `+`) %*% inverse %*% t(V)
        log(pmax(p, 1e-9)) %*% V
      })
    )
  }
  if (!isTRUE(kept$filled)) {
    extra <- withr::with_seed(
      seed + 200L,
      fill_design(if (J > 3L) 400L else 100L)
    )
    rho <- rbind(rho, extra)
    loglik <- rbind(loglik, exact_loglik(extra, y, mu, sigma, V))
  }
  # Compositions that differ below the floor only are the same one.
  tidy <- function() {
    rho <<- floor_rho(rho, V)
    keep <- !duplicated(round(rho, 5L))
    rho <<- rho[keep, , drop = FALSE]
    loglik <<- loglik[keep, , drop = FALSE]
  }
  tidy()
  n_first <- min(nrow(rho), n_design * length(samples))
  keep_evaluations <- function() {
    saveRDS(
      list(
        rho = rho,
        loglik = loglik,
        genes = rownames(y),
        lambda = lambda,
        rho_start = rho_start,
        faces = TRUE,
        filled = TRUE,
        group = group,
        samples = samples,
        types = types
      ),
      store
    )
  }
  if (!from_store) {
    keep_evaluations()
  }
  say(tm, ": ", nrow(rho), " compositions evaluated")

  # The size of the store changes the draws of the checks: a run that resumes
  # does not test its integrals on compositions that are already in the design.
  new_seed <- seed + 10L * nrow(rho)
  history <- list()
  res <- NULL
  scan <- first_scan
  n_draws <- first_draws
  build <- function() {
    its <- parallel::mclapply(
      seq_along(samples),
      function(i) interpolator(rho, loglik[, i], V, seq_len(n_first)),
      mc.cores = min(cores, length(samples))
    )
    e <- expand(its[[1L]], rho[1L, ])
    stopifnot(
      abs(
        min(e$value, 0.01) - interpolate(its[[1L]], rho[1L, , drop = FALSE])
      ) <
        1e-6 * (1 + abs(e$value))
    )
    its
  }
  # Error of the integral of every bulk under every law of `thetas`. Fresh draws
  # of the integrand, and of the law itself, which reach the mass that the
  # interpolation may miss, receive the exact likelihood and join the design.
  assess <- function(its, thetas, draws, stream) {
    # Built before the forks, not in each of them.
    force(its)
    force(draws)
    n_check <- if (J > 3L) 32L else 24L
    fresh <- mixture_draws(4L * nrow(draws$t), d, new_seed + 100000L * stream)
    check <- expand.grid(
      i = seq_along(samples),
      fit = names(thetas),
      stringsAsFactors = FALSE
    )
    picked <- parallel::mclapply(
      seq_len(nrow(check)),
      function(k) {
        i <- check$i[[k]]
        theta <- thetas[[check$fit[[k]]]]
        m <- theta[group[[i]] * d + seq_len(d)]
        tau <- exp(theta[[2L * d + 1L + group[[i]]]])
        at <- mode_of(its[[i]], m, tau, rho_start[i, ])
        x <- integrand(its[[i]], m, tau, at, fresh)
        used <- integrand(its[[i]], m, tau, at, draws)$value
        # Systematic resampling: equal weights under the interpolated integrand.
        id <- findInterval((seq_len(n_check) - 0.5) / n_check, cumsum(x$w)) + 1L
        # A wide law spreads the integrand of a bulk over the whole simplex.
        n_prior <- if (tau <= 1) {
          10L
        } else if (J > 3L) {
          60L
        } else {
          150L
        }
        at_rho <- rbind(
          x$rho[id, , drop = FALSE],
          fresh$z[seq_len(n_prior), , drop = FALSE] *
            tau +
            rep(m, each = n_prior)
        )
        list(
          rho = floor_rho(at_rho, V),
          fitted = interpolate(its[[i]], at_rho),
          value = x$value,
          rule = x$value - used,
          share = n_check / (n_check + n_prior)
        )
      },
      mc.cores = cores
    )
    new_rho <- do.call(rbind, lapply(picked, `[[`, "rho"))
    # Fits share their integrands (the ends of one arm leave the other arm at
    # its maximum): each distinct composition is evaluated once.
    key <- apply(round(new_rho, 6L), 1L, paste, collapse = " ")
    first <- which(!duplicated(key))
    new_loglik <- exact_loglik(new_rho[first, , drop = FALSE], y, mu, sigma, V)
    exact <- new_loglik[match(key, key[first]), , drop = FALSE]
    size <- vapply(picked, function(x) nrow(x$rho), 1L)
    row <- split(seq_along(key), rep(seq_len(nrow(check)), size))
    top <- apply(loglik, 2L, max)
    check$interpolation <- vapply(
      seq_len(nrow(check)),
      function(k) {
        x <- picked[[k]]
        true <- exact[row[[k]], check$i[[k]]] - top[[check$i[[k]]]] - x$value
        fitted <- x$fitted - x$value
        # Both integrals over the mixture of the two sets of draws.
        density <- x$share * exp(fitted) + 1 - x$share
        log(sum(exp(true) / density) / sum(exp(fitted) / density))
      },
      numeric(1)
    )
    check$rule <- vapply(picked, `[[`, numeric(1), "rule")
    check$error <- check$interpolation + check$rule
    check$draws <- nrow(draws$t) + nrow(draws$z)
    check$sample_id <- samples[check$i]
    rho <<- rbind(rho, new_rho[first, , drop = FALSE])
    loglik <<- rbind(loglik, new_loglik)
    tidy()
    keep_evaluations()
    check
  }

  # Under a null hypothesis one arm has a wide law, and its integrals reach the
  # whole simplex. The design is completed there first, without any fit.
  centres <- list(
    colMeans(rho_start[group == 0L, , drop = FALSE]),
    colMeans(rho_start),
    colMeans(rho_start[group == 1L, , drop = FALSE])
  )
  wide_laws <- unlist(
    lapply(c(1, 4, 15), function(s) {
      lapply(centres, function(m) c(m, m, log(s), log(s)))
    }),
    recursive = FALSE
  )
  names(wide_laws) <- paste("wide law", seq_along(wide_laws))
  for (pass in seq_len(if (from_store || !with_nulls) 0L else 25L)) {
    check <- assess(
      build(),
      wide_laws,
      mixture_draws(1024L, d, seed),
      50L + pass
    )
    worst <- max(abs(check$interpolation))
    say(
      tm,
      " pass ",
      pass,
      " on wide laws: ",
      nrow(rho),
      " compositions, largest error ",
      signif(worst, 3)
    )
    if (worst < tolerance / 2) {
      break
    }
  }

  # Step 4. Both nulls, and the full model they are compared with, from their
  # solutions with four times as many draws.
  refine_nulls <- function(its, res, check) {
    main <- names(res$main)
    at_main <- function() check$fit %in% main
    n <- max(check$draws)
    while (
      max(abs(check$error[at_main()])) >= tolerance &&
        max(abs(check$interpolation[at_main()])) < tolerance / 2 &&
        n < 65536L
    ) {
      n <- 4L * n
      draws <- mixture_draws(n, d, seed)
      fine <- make_model(its, group, V, draws, rho_start)
      former <- lapply(res$main, `[[`, "theta")
      fits <- parallel::mclapply(
        c(
          function() fine$fit_full(former$full),
          if (with_nulls) {
            list(
              function() fine$fit_ilr(former$ilr),
              function() fine$fit_proportion(former$proportion, 0L),
              function() fine$fit_proportion(former$proportion, 1L)
            )
          }
        ),
        function(f) tryCatch(f(), error = function(e) NULL),
        mc.cores = min(cores, 4L),
        mc.preschedule = FALSE
      )
      height <- vapply(
        fits,
        function(f) if (is.list(f)) f$loglik else -Inf,
        numeric(1)
      )
      if (with_nulls) {
        stopifnot(is.finite(height[1:2]), any(is.finite(height[3:4])))
        best <- 2L + which.max(height[3:4])
        res$main <- stats::setNames(fits[c(1L, 2L, best)], main)
        res$omnibus$statistic <- 2 * (height[[1L]] - height[c(2L, best)])
      } else {
        stopifnot(is.finite(height))
        res$main <- stats::setNames(fits, main)
      }
      new <- assess(
        its,
        lapply(res$main, `[[`, "theta"),
        draws,
        70L + n %/% 4096L
      )
      new$round <- max(check$round)
      check <- rbind(new, check[!at_main(), names(new)])
      say(
        tm,
        " nulls with ",
        n,
        " draws: largest error ",
        signif(max(abs(new$error)), 3),
        " per bulk",
        statistics(res)
      )
    }
    list(res = res, check = check)
  }
  # Errors of the reported fits below the tolerance, and errors of the scan that
  # do not change its reading against the cut-off.
  verdict <- function(res, check) {
    reported <- !startsWith(check$fit, "scan ")
    total <- tapply(check$error, check$fit, sum)
    of_scan <- startsWith(names(total), "scan ")
    far <- res$far$table
    deviance <- far$deviance[match(
      names(total)[of_scan],
      paste("scan", far$cell_type, far$value)
    )]
    max(abs(check$error[reported])) < tolerance &&
      !any(
        c(res$contrasts$lower_type, res$contrasts$upper_type) == "restart"
      ) &&
      all(2 * abs(total[of_scan]) < abs(deviance - 3.84) / 2 + 0.1)
  }
  fit_file <- file.path(out_dir, sprintf("fit_%s_%d.rds", tm, seed))
  keep_fit <- function() {
    saveRDS(
      list(
        result = res,
        group = group,
        samples = samples,
        types = types,
        lambda = lambda,
        checks = history,
        converged = done && scan
      ),
      fit_file
    )
  }
  if (from_store) {
    stored <- readRDS(fit_file)
    history <- stored$checks
    its <- build()
    better <- refine_nulls(its, stored$result, history[[length(history)]])
    res <- better$res
    history[[length(history)]] <- better$check
    scan <- !is.null(res$far)
    done <- verdict(res, better$check)
    keep_fit()
  }
  for (round in seq_len(if (from_store) 0L else 15L)) {
    its <- build()
    draws <- mixture_draws(n_draws, d, seed)
    model <- make_model(its, group, V, draws, rho_start)
    quick <- if (scan) {
      make_model(its, group, V, mixture_draws(256L, d, seed), rho_start)
    }
    res <- fit_all(model, rho_start, group, types, res, quick)
    # Exact check of every reported fit.
    thetas <- c(
      lapply(res$main, `[[`, "theta"),
      lapply(res$ends, function(e) e$fit$theta)
    )
    names(thetas) <- c(
      names(res$main),
      paste0(rep(c("lower ", "upper "), each = J), types)
    )
    # Of the scan: zero change, and the lowest deviance outside the interval.
    if (scan) {
      far <- res$far$table
      far$id <- seq_len(nrow(far))
      far <- far[is.finite(far$deviance), ]
      pick <- unlist(lapply(split(far, far$cell_type), function(x) {
        beyond <- x[x$outside %in% TRUE, ]
        unique(c(x$id[x$value == 0], beyond$id[which.min(beyond$deviance)]))
      }))
      extra <- lapply(res$far$fits[pick], `[[`, "theta")
      names(extra) <- paste(
        "scan",
        res$far$table$cell_type[pick],
        res$far$table$value[pick]
      )
      thetas <- c(thetas, extra)
    }
    check <- assess(its, thetas, draws, round)
    check$round <- round
    better <- refine_nulls(its, res, check)
    res <- better$res
    check <- better$check
    total <- tapply(check$error, check$fit, sum)
    history[[round]] <- check
    reported <- !startsWith(check$fit, "scan ")
    say(
      tm,
      " round ",
      round,
      ": ",
      nrow(rho),
      " compositions, ",
      paste(vapply(its, function(it) nrow(it$x), 1L), collapse = "/"),
      " centres, ",
      n_draws,
      " draws, largest error ",
      signif(max(abs(check$error[reported])), 3),
      " per bulk, ",
      signif(max(abs(total[!startsWith(names(total), "scan ")])), 3),
      " per fit",
      statistics(res)
    )
    print(res$contrasts, digits = 3, row.names = FALSE)
    if (scan) {
      print(
        cbind(res$far$table[pick, ], error = 2 * total[names(extra)]),
        digits = 3,
        row.names = FALSE
      )
    }
    done <- verdict(res, check)
    keep_fit()
    if (done && scan) {
      break
    }
    scan <- done || scan
    if (max(abs(check$rule[reported])) > tolerance / 2) {
      n_draws <- min(2L * n_draws, 16384L)
    }
  }

  # Step 6. Log-likelihood of every bulk at every pure cell type, and integral
  # of every bulk under the full model, both below the maximum of the bulk.
  pure <- exact_loglik(floor_rho(log(diag(J) + 1e-9) %*% V, V), y, mu, sigma, V)
  pure <- sweep(pure, 2L, apply(loglik, 2L, max))
  many <- mixture_draws(16384L, d, new_seed)
  full_theta <- res$main$full$theta
  full_model <- vapply(
    seq_along(samples),
    function(i) {
      m <- full_theta[group[[i]] * d + seq_len(d)]
      tau <- exp(full_theta[[2L * d + 1L + group[[i]]]])
      at <- mode_of(its[[i]], m, tau, rho_start[i, ])
      integrand(its[[i]], m, tau, at, many)$value
    },
    numeric(1)
  )
  write <- function(x, name) {
    utils::write.csv(
      x,
      file.path(out_dir, sprintf("%s_%s_%d.csv", name, tm, seed)),
      row.names = FALSE,
      fileEncoding = "UTF-8"
    )
  }
  if (with_nulls) {
    # log{(1 / J) sum_j L_i(pure type j)}
    wide_law <- apply(pure, 2L, function(x) max(x) + log(mean(exp(x - max(x)))))
    limit <- min(2 * tapply(full_model - wide_law, group, sum))
    omnibus <- cbind(time = tm, res$omnibus, seed = seed)
    omnibus$fitted <- omnibus$statistic
    omnibus$limit <- ifelse(omnibus$null == "ilr", limit, NA)
    omnibus$statistic <- pmin(omnibus$fitted, omnibus$limit, na.rm = TRUE)
    omnibus$p_value <- stats::pchisq(
      omnibus$statistic,
      omnibus$df,
      lower.tail = FALSE
    )
    write(omnibus, "omnibus")
  }
  write(
    data.frame(
      time = tm,
      sample_id = rep(samples, each = J),
      arm = rep(ifelse(group == 1L, "early", "control"), each = J),
      cell_type = types,
      log_likelihood = as.vector(pure),
      full_model = rep(full_model, each = J),
      seed = seed
    ),
    "vertices"
  )
  far <- res$far$table
  outside <- far[is.finite(far$deviance) & far$outside %in% TRUE, ]
  res$contrasts$deviance_zero <- far$deviance[far$value == 0][
    match(types, far$cell_type[far$value == 0])
  ]
  res$contrasts$deviance_outside <- vapply(
    types,
    function(j) min(outside$deviance[outside$cell_type == j]),
    numeric(1)
  )
  write(cbind(time = tm, far, seed = seed), "scan")
  write(
    cbind(
      time = tm,
      res$contrasts,
      tau_control = res$tau[[1L]],
      tau_early = res$tau[[2L]],
      lambda = lambda,
      seed = seed
    ),
    "contrasts"
  )
  write(
    cbind(time = tm, do.call(rbind, history), seed = seed),
    "integration_error"
  )
  say(tm, ": ", if (done) "done" else "stopped above the tolerance")
}
