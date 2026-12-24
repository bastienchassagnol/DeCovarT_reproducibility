#' Deconvolution of the Suppinger bulk samples: DeCovarT and
#' comparators, on one gene panel and one single-cell reference.
#'
#' Every function takes the bulk on raw counts (genes by samples) and a
#' reference of one time point: either the per-type moments `mu` (genes by
#' types, mean raw counts per cell) and `Sigma` (genes by genes by types),
#' or the raw counts of the reference cells. Every wrapper returns one row
#' per sample and cell type: `sample_id`, `cell_type`, `proportion`,
#' `lower`, `upper` (`NA` when the method gives no interval).
#'
#' The comparators are thin adapters of the `DeCovarT::deconvolute_*()`
#' functions: they set the analysis settings and return the long table.
#'
#' Requires `R/02_00_utils.R`; for the DeMixSC benchmark pairs,
#' `R/03_01_stats_covariance_estimation.R` (`read_panel_slot()`).

# ==========================================================================
# Inputs: design, observed proportions, platform ratio ----
# ==========================================================================

#' Design of the Suppinger bulk samples, from their column names.
#'
#' Names follow `<time>_<CTL|Early>_rep<k>`: `CTL` is the standard Wnt
#' pulse, `Early` the early pulse.
#'
#' @param sample_names Column names of the HTSeq count matrix.
#' @return A data frame with `sample_id`, `time`, `arm` (`"standard"` or
#'   `"early"`) and `replicate`.
bulk_sample_design <- function(sample_names) {
  sample_names <- as.character(sample_names)
  pattern <- "^(\\d+h)_(CTL|Early)_rep(\\d+)$"
  if (!all(grepl(pattern, sample_names))) {
    stop(
      "Unexpected bulk column names: ",
      paste(sample_names[!grepl(pattern, sample_names)], collapse = ", "),
      "."
    )
  }
  data.frame(
    sample_id = sample_names,
    time = sub(pattern, "\\1", sample_names),
    arm = ifelse(
      sub(pattern, "\\2", sample_names) == "CTL",
      "standard",
      "early"
    ),
    replicate = as.integer(sub(pattern, "\\3", sample_names)),
    stringsAsFactors = FALSE
  )
}

#' Observed proportions: fractions of the scored cells at each time.
#'
#' The proportions are those of the single-cell annotation, among the
#' scored types only (`scored == TRUE` in `cell_counts.csv`), with the
#' cells of the cell lines pooled. They are not flow-cytometry
#' measurements, and they come from the specimen that also gives the
#' reference.
#'
#' @param path Path to `output/feature_selection/tier_01/cell_counts.csv`.
#' @return A data frame with `time`, `cell_type`, `cells`, `observed`.
observed_scored_fractions <- function(path) {
  counts <- utils::read.csv(
    path,
    stringsAsFactors = FALSE,
    fileEncoding = "UTF-8"
  )
  counts <- counts[counts$scored, , drop = FALSE]
  total <- tapply(counts$cells, counts$time_point, sum)
  data.frame(
    time = counts$time_point,
    cell_type = counts$cell_type,
    cells = counts$cells,
    observed = counts$cells / as.numeric(total[counts$time_point]),
    stringsAsFactors = FALSE
  )
}

#' Cross-fitted gene-wise platform ratio `b_g` of one time.
#'
#' Reads `platform_ratio.csv` of tier (iii). The ratio used at one time
#' was estimated on the bulk replicates of the two other times only, and
#' its median log is zero.
#'
#' @param path Path to `output/feature_selection/tier_03/platform_ratio.csv`.
#' @param time_level Time whose bulk samples the ratio is applied to.
#' @param genes Genes to return, in this order.
#' @param method `"gene"` (default, a free ratio per gene) or `"length"`.
#' @return Named numeric vector `b_g` (linear scale).
read_platform_ratio <- function(
  path,
  time_level,
  genes,
  method = c("gene", "length")
) {
  method <- match.arg(method)
  tab <- utils::read.csv(path, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
  tab <- tab[tab$method == method & tab$held_out_time == time_level, ]
  missing <- setdiff(genes, tab$gene)
  if (length(missing) > 0L) {
    stop(
      length(missing),
      " genes have no platform ratio at ",
      time_level,
      " (first: ",
      missing[[1L]],
      ")."
    )
  }
  b <- 2^tab$log2_b[match(genes, tab$gene)]
  if (any(!is.finite(b)) || any(b <= 0)) {
    stop("The platform ratio must be positive and finite.")
  }
  stats::setNames(b, genes)
}

# ==========================================================================
# DeCovarT: single-cell model ----
# ==========================================================================

#' One DeCovarT single-cell fit, with its Wald interval and diagnostics.
#'
#' Profile fit of [DeCovarT::deconvolute_single_cell()] (both technical
#' scales profiled out, cellular estimand). The interval is
#' `p +/- z * se` from the delta-method covariance of the fit, clipped
#' to `[0, 1]`; it treats the reference moments as known. A fit that
#' stops with an error returns `NA` proportions and the message.
#'
#' @param y Bulk vector, genes named as the rows of `mu`.
#' @param mu Mean signature, genes by types.
#' @param sigma Covariances, genes by genes by types.
#' @param optimiser `"newton"` or `"lbfgsb"`.
#' @param initial_p Optional start on the simplex.
#' @param starts Optional list of starts on the simplex. When given, the
#'   model is fitted from each and the fit of highest log-likelihood is
#'   kept, as in [DeCovarT::multistart_population()] (which fixes the first
#'   start at the barycentre, hence this local loop); the spread of the
#'   log-likelihoods goes to the message. `initial_p` is then ignored.
#' @param level Confidence level. Default `0.95`.
#' @return A list with `estimates` (one row per type), `diagnostics` (one
#'   row) and `p` (named vector, or `NULL` after an error).
fit_decovart_once <- function(
  y,
  mu,
  sigma,
  optimiser,
  initial_p = NULL,
  starts = NULL,
  level = 0.95
) {
  types <- colnames(mu)
  started <- proc.time()[["elapsed"]]
  fit_from <- function(p0) {
    tryCatch(
      DeCovarT::deconvolute_single_cell(
        y,
        mu,
        sigma,
        optimiser = optimiser,
        initial_p = p0
      ),
      error = function(e) e
    )
  }
  if (is.null(starts)) {
    fit <- fit_from(initial_p)
  } else {
    fits <- lapply(starts, fit_from)
    ll <- vapply(
      fits,
      function(f) if (inherits(f, "error")) NA_real_ else f$loglik,
      numeric(1)
    )
    fit <- if (any(is.finite(ll))) {
      best <- fits[[which.max(ll)]]
      best$message <- sprintf(
        "multistart: %d starts (%d converged, best start %d), loglik range %.3g",
        length(starts),
        sum(is.finite(ll)),
        which.max(ll),
        diff(range(ll, na.rm = TRUE))
      )
      best
    } else {
      fits[[1L]]
    }
  }
  elapsed <- proc.time()[["elapsed"]] - started
  if (inherits(fit, "error")) {
    return(list(
      estimates = data.frame(
        cell_type = types,
        proportion = NA_real_,
        lower = NA_real_,
        upper = NA_real_,
        stringsAsFactors = FALSE
      ),
      diagnostics = data.frame(
        mean_scale = NA_real_,
        variance_scale = NA_real_,
        platform_scale = NA_real_,
        n_cells_hat = NA_real_,
        loglik = NA_real_,
        convergence = NA_integer_,
        iterations = NA_integer_,
        elapsed_sec = elapsed,
        message = conditionMessage(fit),
        stringsAsFactors = FALSE
      ),
      p = NULL
    ))
  }
  p <- fit$p[types]
  se <- rep(NA_real_, length(types))
  if (is.matrix(fit$vcov) && all(is.finite(diag(fit$vcov)))) {
    se <- sqrt(pmax(diag(fit$vcov)[types], 0))
  }
  z <- stats::qnorm(1 - (1 - level) / 2)
  list(
    estimates = data.frame(
      cell_type = types,
      proportion = as.numeric(p),
      lower = pmax(as.numeric(p) - z * se, 0),
      upper = pmin(as.numeric(p) + z * se, 1),
      stringsAsFactors = FALSE
    ),
    diagnostics = data.frame(
      mean_scale = fit$mean_scale,
      variance_scale = fit$variance_scale,
      platform_scale = fit$platform_scale,
      n_cells_hat = fit$n_cells,
      loglik = fit$loglik,
      convergence = as.integer(fit$convergence),
      iterations = as.integer(sum(fit$iterations)),
      elapsed_sec = elapsed,
      message = as.character(fit$message %||% ""),
      stringsAsFactors = FALSE
    ),
    p = p
  )
}

# ==========================================================================
# Comparators ----
# ==========================================================================

#' Call a function; return its value or its error, and its warnings.
#'
#' Notices raised when a package is loaded (replaced imports) and the
#' command-line parsing of `snowfall` are not kept.
#'
#' @param fun A function of no argument.
#' @return A list with `value` (the result, or the error condition) and
#'   `warnings` (distinct warning messages, in order of appearance).
run_with_conditions <- function(fun) {
  seen <- new.env(parent = emptyenv())
  seen$warnings <- character()
  value <- withCallingHandlers(
    tryCatch(fun(), error = function(e) e),
    warning = function(w) {
      seen$warnings <- c(seen$warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  noise <- paste(
    "^replacing previous import",
    "^remplacement de l'importation",
    "^Unknown option on commandline",
    sep = "|"
  )
  kept <- unique(seen$warnings)
  list(value = value, warnings = kept[!grepl(noise, kept)])
}

#' Long table of proportions from a samples by types matrix.
#'
#' @param proportions Matrix, samples in rows, cell types in columns.
#' @param lower,upper Optional matrices of the same shape.
#' @return A data frame with `sample_id`, `cell_type`, `proportion`,
#'   `lower`, `upper`.
proportions_long <- function(proportions, lower = NULL, upper = NULL) {
  proportions <- as.matrix(proportions)
  grid <- expand.grid(
    sample_id = rownames(proportions),
    cell_type = colnames(proportions),
    stringsAsFactors = FALSE
  )
  pick <- function(m) {
    if (is.null(m)) {
      return(rep(NA_real_, nrow(grid)))
    }
    as.matrix(m)[cbind(grid$sample_id, grid$cell_type)]
  }
  grid$proportion <- pick(proportions)
  grid$lower <- pick(lower)
  grid$upper <- pick(upper)
  grid
}

#' Adapter: package matrix result to the long table of this repository.
#'
#' @param est Types by samples matrix from a `DeCovarT::deconvolute_*()`
#'   function, with the optional attributes `lower`, `upper` and `note`.
#' @return Long table, see [proportions_long()], with the attribute `note`
#'   when `est` has one.
package_result_long <- function(est) {
  out <- proportions_long(
    t(est),
    lower = if (!is.null(attr(est, "lower"))) t(attr(est, "lower")),
    upper = if (!is.null(attr(est, "upper"))) t(attr(est, "upper"))
  )
  if (!is.null(attr(est, "note"))) {
    attr(out, "note") <- attr(est, "note")
  }
  out
}

# The comparators below call `DeCovarT::deconvolute_*()` with the settings of
# the Suppinger analysis; see the package documentation for the models.

#' DWLS: dampened weighted least squares on a supplied signature.
#'
#' [DeCovarT::deconvolute_dwls()] on the mean signature (no MAST signature
#' step).
#'
#' @param bulk Bulk raw counts, genes by samples.
#' @param mu Mean signature, genes by types.
#' @return Long table, see [proportions_long()].
deconvolute_dwls <- function(bulk, mu) {
  package_result_long(DeCovarT::deconvolute_dwls(bulk, mu))
}

#' SCDC with one single-cell reference.
#'
#' [DeCovarT::deconvolute_scdc()]: every reference cell is treated as coming
#' from one subject, so the cell line is ignored; upstream defaults.
#'
#' @param bulk Bulk raw counts, genes by samples (at least two samples).
#' @param counts Reference raw counts, cells by genes.
#' @param cell_type Cell-type label of each reference cell.
#' @return Long table, see [proportions_long()].
deconvolute_scdc <- function(bulk, counts, cell_type) {
  package_result_long(DeCovarT::deconvolute_scdc(bulk, counts, cell_type))
}

#' BayesPrism on raw counts.
#'
#' [DeCovarT::deconvolute_bayesprism()]: outlier filter off (a rule written
#' for a whole transcriptome removed 13 of the 17 panel genes), cell states
#' equal to cell types, second Gibbs pass on the updated reference. The
#' method estimates transcript shares: every posterior draw is converted to
#' cell proportions with the panel totals of `mu`, and the interval is the
#' credible interval of these draws.
#'
#' @param bulk Bulk raw counts, genes by samples.
#' @param counts Reference raw counts, cells by genes.
#' @param cell_type Cell-type label of each reference cell.
#' @param mu Mean signature, genes by types (gives the size of a cell).
#' @param n_cores Cores passed to `run.prism()`. Default `2`.
#' @param seed Seed of the Gibbs sampler.
#' @return Long table, see [proportions_long()].
deconvolute_bayesprism <- function(
  bulk,
  counts,
  cell_type,
  mu,
  n_cores = 2L,
  seed = 20261110L
) {
  package_result_long(DeCovarT::deconvolute_bayesprism(
    bulk,
    counts,
    cell_type,
    n_cores = n_cores,
    seed = seed,
    intervals = TRUE,
    mean_signature_matrix = mu
  ))
}

#' RNA-Sieve through its Python implementation.
#'
#' [DeCovarT::deconvolute_rnasieve()] without the preprocessing of `rnasieve`:
#' no cell trimming, no gene filter (the package defaults, also used in the
#' advanced simulation), so every method reads the same cells and genes. The
#' library-size normalisation is off, because the column sum of a gene panel
#' is not the library of the cell. The intervals are the released marginal
#' Godambe intervals of `rnasieve`.
#'
#' @param bulk Bulk raw counts, genes by samples.
#' @param counts Reference raw counts, cells by genes.
#' @param cell_type Cell-type label of each reference cell.
#' @return Long table, see [proportions_long()].
deconvolute_rnasieve <- function(bulk, counts, cell_type) {
  package_result_long(DeCovarT::deconvolute_rnasieve(
    bulk,
    counts,
    cell_type,
    intervals = TRUE,
    level = 0.95
  ))
}

#' DeMixSC weights without the benchmark adjustment.
#'
#' [DeCovarT::deconvolute_demixsc()]: the iterated weighted non-negative
#' least squares of DeMixSC on the mean signature. No benchmark pair exists
#' for Suppinger, so the platform adjustment is absent.
#'
#' @param bulk Bulk raw counts, genes by samples.
#' @param mu Mean signature, genes by types.
#' @param c_reg Constant of the DeMixSC weights. Default `2`.
#' @return Long table, see [proportions_long()].
deconvolute_demixsc_wnnls <- function(bulk, mu, c_reg = 2) {
  est <- DeCovarT::deconvolute_demixsc(bulk, mu, c_reg = c_reg)
  out <- package_result_long(est)
  # Sample-major rows, as the plug-in of R/02_03_stats_tail_bounds.R returns
  # them; the note stays only when samples did not converge.
  out <- out[
    order(
      match(out$sample_id, colnames(est)),
      match(out$cell_type, rownames(est))
    ),
  ]
  rownames(out) <- NULL
  if (!nzchar(attr(est, "note"))) {
    attr(out, "note") <- NULL
  }
  out
}

#' MEAD with pseudo-individuals.
#'
#' [DeCovarT::deconvolute_mead()] on the cell-level raw counts of the panel.
#' MEAD weights genes by their variance between reference individuals. The
#' Suppinger reference has one cell line at 72 h and 96 h, so the cells of
#' each type are split at random into `n_pseudo` groups
#' ([DeCovarT::pseudo_individuals()]); the groups differ by sampling noise
#' only. That is not the condition MEAD states (several reference donors), so
#' the stored fits are kept for the record and MEAD is not run by default.
#' MEAD returns the share of panel transcripts, converted to cell
#' proportions with the mean panel total per cell of `mu`.
#'
#' @param bulk Bulk raw counts, genes by samples.
#' @param counts Reference raw counts, cells by genes.
#' @param cell_type Cell-type label of each reference cell.
#' @param mu Mean signature, genes by types (gives `s_j`).
#' @param n_pseudo Number of pseudo-individuals. Default `4`.
#' @param seed Seed of the random split.
#' @return Long table, see [proportions_long()], with the attribute
#'   `note` (route taken for `R01`, cells without counts).
deconvolute_mead <- function(
  bulk,
  counts,
  cell_type,
  mu,
  n_pseudo = 4L,
  seed = 20261110L
) {
  keep <- !is.na(cell_type)
  counts <- counts[keep, , drop = FALSE]
  cell_type <- cell_type[keep]
  individual <- paste0(
    "pseudo_",
    DeCovarT::pseudo_individuals(
      cell_type,
      n_pseudo = n_pseudo,
      seed = seed,
      types = colnames(mu)
    )
  )
  package_result_long(DeCovarT::deconvolute_mead(
    bulk,
    counts,
    cell_type,
    individual,
    mu
  ))
}

#' ReDeconv through its Python implementation.
#'
#' [DeCovarT::deconvolute_redeconv()] on the reference moments (mean and
#' standard deviation of the raw counts per cell, per type), which bypasses
#' the signature-gene selection and the transcriptome-size normalisation of
#' ReDeconv: every panel gene is used.
#'
#' @param bulk Bulk raw counts, genes by samples.
#' @param mu Mean signature, genes by types.
#' @param sd Standard deviations, genes by types.
#' @return Long table, see [proportions_long()].
deconvolute_redeconv <- function(bulk, mu, sd) {
  package_result_long(DeCovarT::deconvolute_redeconv(bulk, mu, sd))
}

#' Robust linear regression of the bulk on the signature.
#'
#' `DeCovarT::deconvolute_ratios_rlm()`: Huber M-estimation
#' (`MASS::rlm()`), no intercept, no covariance, no sign constraint;
#' the coefficients are then divided by their sum. That function stops
#' when a coefficient is negative. In that case the same `MASS::rlm()`
#' fit is repeated here, negative coefficients are set to zero and the
#' rest rescaled; the attribute `note` counts those samples.
#'
#' @param bulk Bulk raw counts, genes by samples.
#' @param mu Mean signature, genes by types.
#' @return Long table, see [proportions_long()], with the attribute
#'   `note`.
deconvolute_rlm <- function(bulk, mu) {
  genes <- rownames(mu)
  bulk <- as.matrix(bulk)[genes, , drop = FALSE]
  fits <- lapply(colnames(bulk), function(s) {
    y <- bulk[, s]
    p <- tryCatch(
      DeCovarT::deconvolute_ratios_rlm(y, mu),
      error = function(e) NULL
    )
    was_clipped <- is.null(p)
    if (was_clipped) {
      p <- pmax(MASS::rlm(y ~ mu + 0, method = "M")$coefficients, 0)
      if (sum(p) <= 0) {
        stop("Robust regression gave no positive coefficient for ", s, ".")
      }
      p <- p / sum(p)
    }
    list(p = as.numeric(p), clipped = was_clipped)
  })
  est <- vapply(fits, `[[`, numeric(ncol(mu)), "p")
  dimnames(est) <- list(colnames(mu), colnames(bulk))
  clipped <- sum(vapply(fits, `[[`, logical(1), "clipped"))
  out <- proportions_long(t(est))
  attr(out, "note") <- if (clipped > 0L) {
    paste0(
      clipped,
      " of ",
      ncol(bulk),
      " samples had a negative coefficient, set to zero"
    )
  } else {
    ""
  }
  out
}

#' Non-negative least squares of the bulk on the signature.
#'
#' `DeCovarT::deconvolute_ratios_nnls()`: Lawson-Hanson non-negative
#' least squares (`nnls::nnls()`), every gene with the same weight, no
#' covariance; the coefficients are then divided by their sum. The
#' attribute `note` counts the samples with a single non-zero type.
#'
#' @param bulk Bulk raw counts, genes by samples.
#' @param mu Mean signature, genes by types.
#' @return Long table, see [proportions_long()], with the attribute
#'   `note`.
deconvolute_nnls <- function(bulk, mu) {
  genes <- rownames(mu)
  bulk <- as.matrix(bulk)[genes, , drop = FALSE]
  est <- vapply(
    colnames(bulk),
    function(s) as.numeric(DeCovarT::deconvolute_ratios_nnls(bulk[, s], mu)),
    numeric(ncol(mu))
  )
  dimnames(est) <- list(colnames(mu), colnames(bulk))
  vertex <- sum(colSums(est > 0) == 1L)
  out <- proportions_long(t(est))
  attr(out, "note") <- if (vertex > 0L) {
    paste0(vertex, " of ", ncol(bulk), " samples have one non-zero type")
  } else {
    ""
  }
  out
}

#' LSEI on the simplex, one bulk at a time.
#'
#' `DeCovarT::deconvolute_ratios_deconrnaseq()`: least squares under
#' sum-to-one and non-negativity (`limSolve::lsei()`), every gene with the
#' same weight. The constraint fixes the scale of the bulk, which is unknown,
#' so the fit is on transcript shares ([share_scale()]), where the shares of
#' the types sum to one exactly; they are then converted to cell proportions.
#' It is the estimator of DECALS.
#'
#' @inheritParams deconvolute_nnls
#' @return Long table (`proportions_long()`).
deconvolute_lsei <- function(bulk, mu) {
  on <- share_scale(bulk, mu)
  proportions_long(t(shares_to_cells(
    vapply(
      colnames(on$bulk),
      function(s) {
        as.numeric(DeCovarT::deconvolute_ratios_deconrnaseq(on$bulk[, s], on$mu))
      },
      numeric(ncol(mu))
    ),
    on$size
  )))
}

#' Bulk and signature divided by their panel totals.
#'
#' With `s_j` the panel total of a cell of type `j` and `q_j` proportional to
#' `p_j s_j`, a bulk divided by its total is `sum_j q_j mu_j / s_j` in mean,
#' and its covariance is proportional to `sum_j q_j Sigma_j / s_j`. Dividing
#' the bulk by the mean of the `s_j` instead would assume that every type has
#' the same size. Both sides are multiplied by the number of genes, so that the
#' solvers work near one.
#' @noRd
share_scale <- function(bulk, mu) {
  bulk <- as.matrix(bulk)[rownames(mu), , drop = FALSE]
  size <- colSums(mu)
  list(
    bulk = nrow(mu) * sweep(bulk, 2L, colSums(bulk), "/"),
    mu = nrow(mu) * sweep(mu, 2L, size, "/"),
    size = size
  )
}

#' Transcript shares (types x samples) to cell proportions.
#' @noRd
shares_to_cells <- function(shares, size) {
  cells <- as.matrix(shares) / size
  cells <- sweep(cells, 2L, colSums(cells), "/")
  dimnames(cells) <- list(names(size), colnames(shares))
  cells
}

#' Weighted and generalised least squares with a frozen covariance.
#'
#' `DeCovarT::deconvolute_ratios_wls()` (variances of the genes) and
#' `DeCovarT::deconvolute_ratios_gls()` (gene-gene covariances too), on the
#' simplex. The bulk covariance is frozen at the LSEI estimate of the same
#' bulk: the feasible version of the advanced simulation (`frozen_plug_in()`,
#' `scripts/C_advanced_simulation.R` of DeCovarT). The fit is on transcript
#' shares, as in [deconvolute_lsei()].
#'
#' @inheritParams deconvolute_nnls
#' @param sigma Within-type covariances, genes by genes by types
#'   ([build_sigma()]), dimnames as `mu`.
#' @param diagonal `TRUE` for WLS, `FALSE` for GLS.
#' @return Long table (`proportions_long()`).
deconvolute_frozen <- function(bulk, mu, sigma, diagonal = FALSE) {
  stopifnot(
    identical(dimnames(sigma)[[1L]], rownames(mu)),
    identical(dimnames(sigma)[[3L]], colnames(mu))
  )
  on <- share_scale(bulk, mu)
  for (j in seq_along(on$size)) {
    sigma[,, j] <- sigma[,, j] / on$size[[j]]
  }
  fit <- if (diagonal) {
    DeCovarT::deconvolute_ratios_wls
  } else {
    DeCovarT::deconvolute_ratios_gls
  }
  shares <- vapply(
    colnames(on$bulk),
    function(s) {
      start <- DeCovarT::deconvolute_ratios_deconrnaseq(on$bulk[, s], on$mu)
      as.numeric(fit(
        on$bulk[, s],
        on$mu,
        sigma,
        p_frozen = as.numeric(start),
        law = "single_cell"
      ))
    },
    numeric(ncol(mu))
  )
  proportions_long(t(shares_to_cells(shares, on$size)))
}

#' CIBERSORT (nu-SVR) on the mean signature, one bulk at a time.
#'
#' `DeCovarT::deconvolute_ratios_cibersort()` standardises the signature by
#' its global mean and standard deviation and the bulk by its own, as
#' CIBERSORT does, then keeps the positive SVR weights renormalised.
#'
#' @inheritParams deconvolute_nnls
#' @return Long table (`proportions_long()`).
deconvolute_cibersort <- function(bulk, mu) {
  proportions_long(t(cibersort_matrix(bulk, mu)))
}

#' Types x samples matrix of the CIBERSORT estimates.
#' @noRd
cibersort_matrix <- function(bulk, mu) {
  genes <- rownames(mu)
  bulk <- as.matrix(bulk)[genes, , drop = FALSE]
  est <- vapply(
    colnames(bulk),
    function(s) {
      as.numeric(DeCovarT::deconvolute_ratios_cibersort(bulk[, s], mu))
    },
    numeric(ncol(mu))
  )
  dimnames(est) <- list(colnames(mu), colnames(bulk))
  est
}

#' DICEPro: K + 1 deconvolution with one unknown profile.
#'
#' `dicepro::dicepro()` z-scores every gene of the signature and of the bulk
#' (`normalize = TRUE`), starts from the CIBERSORT estimates and learns one
#' extra profile, the class the reference lacks. Its sum-to-one constraint
#' is a penalty, so the estimates are floored at zero and renormalised; the
#' largest deviation is kept in the note.
#'
#' @inheritParams deconvolute_nnls
#' @param hp_max_evals Hyper-parameter evaluations of the Pareto search.
#' @param seed Seed of the search.
#' @return Long table with one more type, `Unknown`.
deconvolute_dicepro <- function(bulk, mu, hp_max_evals = 100L, seed = 1L) {
  genes <- rownames(mu)
  bulk <- as.matrix(bulk)[genes, , drop = FALSE]
  init <- t(cibersort_matrix(bulk, mu))
  out_dir <- withr::local_tempdir()
  fit <- suppressMessages(dicepro::dicepro(
    reference = mu,
    bulk = bulk,
    out_Decon = init,
    N_unknownCT = 1L,
    hp_max_evals = hp_max_evals,
    normalize = TRUE,
    seed = seed,
    output_path = out_dir
  ))
  if (is.null(fit)) {
    stop("DICEPro found no hyper-parameter setting within its constraint.")
  }
  h <- as.matrix(fit$H)
  if (nrow(h) != ncol(bulk)) {
    h <- t(h)
  }
  stopifnot(nrow(h) == ncol(bulk), ncol(h) == ncol(mu) + 1L)
  dimnames(h) <- list(colnames(bulk), c(colnames(mu), "Unknown"))
  deviation <- max(abs(rowSums(h) - 1))
  h[h < 0] <- 0
  h <- h / rowSums(h)
  out <- proportions_long(h)
  attr(out, "note") <- sprintf("largest |sum - 1| before closure %.3g", deviation)
  out
}

# ==========================================================================
# Benchmark metrics ----
# ==========================================================================

#' Aitchison distance between two compositions.
#'
#' Euclidean distance between the centred log-ratio vectors, which is
#' also the distance between ILR coordinates (ledger M1). Zeros are
#' handled by multiplicative replacement: every part below `floor` is
#' set to `floor` and the other parts are scaled so the total stays one.
#' The distance depends on the number of parts, so it compares
#' compositions of one time point only.
#'
#' @param p,q Compositions of the same parts, in the same order.
#' @param floor Smallest part after replacement.
#' @return One number, or `NA` when a part is not finite.
aitchison_distance <- function(p, q, floor = 0.001) {
  if (any(!is.finite(p)) || any(!is.finite(q))) {
    return(NA_real_)
  }
  replace_zeros <- function(x) {
    x <- x / sum(x)
    low <- x < floor
    if (any(low)) {
      x[!low] <- x[!low] * (1 - floor * sum(low)) / sum(x[!low])
      x[low] <- floor
    }
    x
  }
  clr <- function(x) log(x) - mean(log(x))
  sqrt(sum((clr(replace_zeros(p)) - clr(replace_zeros(q)))^2))
}

#' Agreement of estimated and observed proportions, per sample.
#'
#' For each method and bulk sample: Pearson correlation, root mean
#' squared error, mean absolute error and Aitchison distance
#' ([aitchison_distance()], zeros replaced at 0.001, and at 0.01 as a
#' sensitivity check) over the cell types of that
#' time. With three cell types the correlation rests on three points.
#' The correlation is `NA` when the estimates do not vary.
#'
#' @param estimates Long table with `method`, `sample_id`, `time`,
#'   `cell_type`, `proportion`.
#' @param observed Output of [observed_scored_fractions()].
#' @return One row per method and sample: `method`, `sample_id`, `time`,
#'   `n_types`, `pearson`, `rmse`, `mae`, `aitchison`, `aitchison_01`.
benchmark_metrics <- function(estimates, observed) {
  key <- paste(estimates$time, estimates$cell_type)
  estimates$observed <- observed$observed[
    match(key, paste(observed$time, observed$cell_type))
  ]
  if (anyNA(estimates$observed)) {
    stop("An estimated cell type has no observed proportion.")
  }
  groups <- split(
    estimates,
    list(estimates$method, estimates$sample_id),
    drop = TRUE
  )
  out <- lapply(groups, function(d) {
    ok <- is.finite(d$proportion)
    err <- d$proportion[ok] - d$observed[ok]
    varies <- sum(ok) >= 3L && stats::sd(d$proportion[ok]) > 0
    data.frame(
      method = d$method[[1L]],
      sample_id = d$sample_id[[1L]],
      time = d$time[[1L]],
      n_types = sum(ok),
      pearson = if (varies) {
        stats::cor(d$proportion[ok], d$observed[ok])
      } else {
        NA_real_
      },
      rmse = if (any(ok)) sqrt(mean(err^2)) else NA_real_,
      mae = if (any(ok)) mean(abs(err)) else NA_real_,
      aitchison = aitchison_distance(d$proportion, d$observed, 0.001),
      aitchison_01 = aitchison_distance(d$proportion, d$observed, 0.01),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out
}

# ==========================================================================
# Comparators with a published interval or alignment: DECALS, DeMixSC ----
# ==========================================================================

#' DECALS: constrained least squares and its sandwich interval.
#'
#' [DeCovarT::deconvolute_decals()] (Cai et al. 2024, JASA; no public code,
#' so a re-implementation from the paper) with the reference covariance of
#' each type. Wald interval clipped to `[0, 1]`, carried to cell fractions
#' by the delta method; `p_j = (q_j / s_j) / sum_k (q_k / s_k)` as for MEAD.
#' Without `sigma` the covariance of a sample is `sigma_i^2 I`.
#'
#' @param bulk Bulk raw counts, genes by samples.
#' @param mu Mean signature, genes by types.
#' @param sigma Optional covariances, genes by genes by types (as from
#'   [build_sigma()]), dimnames as `mu`.
#' @param level Confidence level. Default `0.95`.
#' @return Long table, see [proportions_long()], with the attribute
#'   `note`.
deconvolute_decals <- function(bulk, mu, sigma = NULL, level = 0.95) {
  if (!is.null(sigma)) {
    sigma <- sigma[rownames(mu), rownames(mu), colnames(mu), drop = FALSE]
  }
  package_result_long(DeCovarT::deconvolute_decals(
    bulk,
    mu,
    Sigma = sigma,
    level = level
  ))
}

#' Benchmark pairs for DeMixSC, leaving one time out.
#'
#' DeMixSC calibrates on bulk and single-nucleus libraries of the same
#' aliquot (Guo et al. 2025, Genome Res., pp. 149, 156). Suppinger has no
#' such pair. Here each standard-Wnt bulk replicate of a time other than
#' `held_out_time` is paired with a pseudo-bulk of reference cells of its
#' own time: the scored cells of each type are split at random into as
#' many groups as there are replicates, and each group is summed
#' (DeMixSC's pseudo-bulk is the sum of the UMI counts of the annotated
#' cells, p. 156). Each pseudo-bulk has the observed scored composition
#' of its time, up to one cell per type. Bulk and pseudo-bulk come from
#' different gastruloids of the same time, not from one aliquot.
#'
#' Requires `R/03_01_stats_covariance_estimation.R` ([read_panel_slot()]).
#'
#' @param bulk Bulk raw counts, genes by samples (every bulk sample).
#' @param slots,selected_dir As for [read_panel_slot()].
#' @param observed Output of [observed_scored_fractions()].
#' @param held_out_time Time whose bulks are deconvolved; its replicates
#'   are not used.
#' @param seed Seed of the random split.
#' @return A list with `bulk` and `pseudo`, genes by pairs, columns in
#'   the same order.
demixsc_benchmark_pairs <- function(
  bulk,
  slots,
  selected_dir,
  observed,
  held_out_time,
  seed = 20261110L
) {
  design <- bulk_sample_design(colnames(bulk))
  times <- setdiff(intersect(slots$time_levels, design$time), held_out_time)
  pairs <- lapply(times, function(tm) {
    reps <- design[design$time == tm & design$arm == "standard", ]
    reps <- reps[order(reps$replicate), ]
    panel <- read_panel_slot(slots, selected_dir, tm, genes = rownames(bulk))
    scored <- which(
      panel$cell_type %in% observed$cell_type[observed$time == tm]
    )
    group <- withr::with_seed(seed, {
      out <- integer(length(scored))
      for (ty in unique(panel$cell_type[scored])) {
        idx <- which(panel$cell_type[scored] == ty)
        out[idx] <- sample(rep_len(seq_len(nrow(reps)), length(idx)))
      }
      out
    })
    pseudo <- t(rowsum(panel$y[scored, , drop = FALSE], group))
    colnames(pseudo) <- paste0(reps$sample_id, "_pseudo")
    list(bulk = bulk[, reps$sample_id, drop = FALSE], pseudo = pseudo)
  })
  list(
    bulk = do.call(cbind, lapply(pairs, `[[`, "bulk")),
    pseudo = do.call(cbind, lapply(pairs, `[[`, "pseudo"))
  )
}

#' DeMixSC with its benchmark alignment, through the DeMixSC package.
#'
#' `DeMixSC::DeMixSC.preprocessing()` then
#' `DeMixSC::DeMixSC.wnnls.parallel()` (GitHub wwylab/DeMixSC@697cc95,
#' version 0.9.0, defaults), which is what `DeMixSC(option =
#' "user.defined", mat.target = ...)` runs. The package
#' quantile-normalises the target bulks with the benchmark bulks, removes
#' the difference between the two with ComBat, quantile-normalises again
#' with the benchmark pseudo-bulks, takes as discrepancy genes `G2` those
#' of a paired t-test of benchmark bulk against pseudo-bulk (BH 0.05,
#' |log2 fold change| >= 0.75, the 5000 most expressed), scales each
#' target column to 1e5 and divides the `G2` rows of bulk and reference by
#' `a = 1000`; the weighted NNLS uses `c = 2` (Guo et al. 2025, eqs. 3-4,
#' p. 157; Fig. 2B, p. 150; p. 151).
#'
#' The benchmark is [demixsc_benchmark_pairs()]: the standard-Wnt bulks
#' of the other two times and their pseudo-bulks, so nothing of the
#' deconvolved time enters the alignment. ComBat then aligns the bulks of
#' one time to those of the other times: the paper assumes the benchmark
#' and the target share a tissue microenvironment (p. 151), which
#' gastruloids at different times do not. Every function works on the
#' common panel, not on the whole transcriptome. The package calls its
#' dependencies unqualified, so it is attached for the call and detached
#' afterwards.
#'
#' @param bulk Bulk raw counts, genes by samples.
#' @param mu Mean signature, genes by types (raw counts per cell, the
#'   `DeMixSC.ref()` reference).
#' @param pair_bulk,pair_pseudo Benchmark bulks and pseudo-bulks, genes
#'   by pairs, columns paired ([demixsc_benchmark_pairs()]).
#' @param c_reg Constant of the DeMixSC weights. Default `2`.
#' @param n_threads Workers of the package. Default `1`.
#' @return Long table, see [proportions_long()], with the attribute
#'   `note` (size of `G2`, convergence).
deconvolute_demixsc_aligned <- function(
  bulk,
  mu,
  pair_bulk,
  pair_pseudo,
  c_reg = 2,
  n_threads = 1L
) {
  genes <- rownames(mu)
  types <- colnames(mu)
  attached <- search()
  suppressPackageStartupMessages(library("DeMixSC", character.only = TRUE))
  on.exit(
    for (pkg in setdiff(search(), attached)) {
      detach(pkg, character.only = TRUE)
    },
    add = TRUE
  )
  suppressMessages(utils::capture.output(
    input <- DeMixSC::DeMixSC.preprocessing(
      mat.target = as.matrix(bulk)[genes, , drop = FALSE],
      mat.a = as.matrix(pair_bulk)[genes, , drop = FALSE],
      mat.b = as.matrix(pair_pseudo)[genes, , drop = FALSE],
      reference = mu
    ),
    fit <- DeMixSC::DeMixSC.wnnls.parallel(
      input$mat.target.adj,
      input$reference.adj,
      c = c_reg,
      nthread = n_threads,
      print.sample = NULL,
      output.file = NULL
    )
  ))
  est <- t(fit$cell.type.proportions[types, colnames(bulk), drop = FALSE])
  out <- proportions_long(est)
  attr(out, "note") <- paste0(
    length(input$discrepancy.genes),
    " of ",
    nrow(input$mat.target.adj),
    " genes in G2 from ",
    ncol(pair_bulk),
    " pairs; ",
    sum(startsWith(fit$converge, "converge")),
    " of ",
    ncol(bulk),
    " samples converged"
  )
  out
}

# Fit store ---------------------------------------------------------------------
# output/deconvolution/fits/<time>/<strategy>.rds holds every fit of one
# time and one strategy as a named list of tidy data frames, one per
# observational unit (estimates, diagnostics, status, ...).

#' Row-bind data frames, filling absent columns with `NA`.
#'
#' @param parts List of data frames; `NULL` entries are dropped.
#' @return One data frame, or `NULL` when `parts` is empty.
bind_fill <- function(parts) {
  parts <- Filter(Negate(is.null), parts)
  if (length(parts) == 0L) {
    return(NULL)
  }
  columns <- unique(unlist(lapply(parts, names)))
  out <- do.call(
    rbind,
    lapply(parts, function(d) {
      d[setdiff(columns, names(d))] <- NA
      d[columns]
    })
  )
  rownames(out) <- NULL
  out
}

#' Strategy of a DeCovarT level id: `shrinkage`, `factor` or `two_parameter`.
#'
#' @param id Level ids, e.g. `shrinkage_0.500`, `cv_factor_per_type`,
#'   `raw_shrinkage_linked_scales_0.1`.
#' @return Character vector of the same length.
fit_strategy <- function(id) {
  ifelse(
    grepl("two_param", id),
    "two_parameter",
    ifelse(grepl("factor", id), "factor", "shrinkage")
  )
}

#' Path of one fit store file.
#'
#' @param fits_dir Root of the store.
#' @param time_level Time point, e.g. `"48h"`.
#' @param strategy Strategy, see [fit_strategy()], or `"comparators"`,
#'   `"scale_screen"`.
#' @return File path.
fit_store_path <- function(fits_dir, time_level, strategy) {
  file.path(fits_dir, time_level, paste0(strategy, ".rds"))
}

#' Merge new rows into a fit store file.
#'
#' Stored rows whose `key` matches a new row are replaced in every table
#' that `new` carries. The file is written under a temporary name, then
#' renamed, so an interrupted write leaves the previous file intact.
#'
#' @param path Store file, see [fit_store_path()].
#' @param new Named list of data frames, each with the `key` columns.
#' @param key Columns identifying one fit.
#' @return `path`, invisibly.
update_fit_store <- function(path, new, key) {
  store <- if (file.exists(path)) readRDS(path) else list()
  id <- function(d) do.call(paste, c(d[key], sep = "\r"))
  for (tab in names(new)) {
    add <- new[[tab]]
    if (is.null(add) || nrow(add) == 0L) {
      next
    }
    kept <- store[[tab]]
    if (!is.null(kept)) {
      kept <- kept[!id(kept) %in% id(add), , drop = FALSE]
    }
    store[[tab]] <- bind_fill(list(kept, add))
  }
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(path, ".tmp")
  saveRDS(store, tmp)
  if (!file.rename(tmp, path)) {
    stop("Could not write ", path, ".")
  }
  invisible(path)
}

#' Read one table of a strategy across the time folders of the store.
#'
#' @param fits_dir Root of the store.
#' @param strategy One or more strategies.
#' @param table Table name, e.g. `"estimates"`.
#' @return Data frame, or `NULL` when nothing is stored.
read_fit_store <- function(fits_dir, strategy, table) {
  files <- list.files(
    fits_dir,
    paste0("^(", paste(strategy, collapse = "|"), ")\\.rds$"),
    recursive = TRUE,
    full.names = TRUE
  )
  bind_fill(lapply(files, function(f) readRDS(f)[[table]]))
}
