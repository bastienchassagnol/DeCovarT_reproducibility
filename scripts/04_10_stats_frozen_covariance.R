# What the gene-gene covariance brings on the control gastruloids at 96 h (SI of
# the article, section "Atlas reference and complementary panels").
#
#   errors.csv        RMSE of weighted (WLS) and generalised (GLS) least squares
#                     whose covariance is frozen at three compositions: the lsei
#                     estimate, as in the comparison of the methods, the
#                     estimate of DeCovarT, and the observed composition. If a
#                     poor starting composition explained the error of GLS, the
#                     last two would lower it.
#   fisher_split.csv  Fisher information at the estimate of DeCovarT, along
#                     three contrasts: the Mahalanobis term, which least squares
#                     with a frozen covariance uses, and the term carried by the
#                     change of the covariance with the composition.
#
# From the repository root, after the main fits of
# scripts/04_01_stats_deconvolution.R (about 10 min, one core, 6 GB):
#   Rscript scripts/04_10_stats_frozen_covariance.R
# Outputs in output/deconvolution/frozen_covariance/.

root <- here::here()
suppressPackageStartupMessages({
  library(Matrix)
  library(DeCovarT)
})
for (f in c(
  "02_00_utils.R",
  "02_01_stats_quality_control.R",
  "03_01_stats_covariance_estimation.R",
  "04_01_stats_deconvolution.R"
)) {
  source(file.path(root, "R", f))
}
time <- "96h"
main <- reference_dirs("suppinger", root)
out_dir <- file.path(main$deconvolution, "frozen_covariance")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
read_table <- function(...) {
  utils::read.csv(file.path(main$deconvolution, ...), fileEncoding = "UTF-8")
}

# The estimates of DeCovarT, at the shrinkage intensity of the bulk likelihood.
decovart <- read_table("proportions_long.csv")
decovart <- decovart[
  decovart$method == "DeCovarT shrinkage, bulk likelihood | welch" &
    decovart$time == time &
    grepl("_CTL_", decovart$sample_id),
]
chosen <- read_table("lambda_selection.csv")
chosen <- chosen[
  chosen$gene_set == "welch" &
    chosen$time == time &
    chosen$family == "shrinkage",
]
lambda <- chosen$tuning[chosen$arm == "standard" & chosen$selected_profile]
stopifnot(length(lambda) == 1L)

moments <- readRDS(file.path(
  main$plugin,
  paste0("moments_", time, "_welch.rds")
))
mu <- moments$mu
sigma <- build_sigma(moments, "shrinkage", lambda = lambda)
rm(moments)
invisible(gc())
htseq <- read_bulk_htseq(
  file.path(root, "data", "raw", "GSE229386_AllHTSeqCountsWithGeneNames.txt.gz")
)
scored <- readRDS(file.path(main$tier_01, "scored_slots.rds"))
samples <- unique(decovart$sample_id)
bulk <- bulk_symbol_counts(htseq, scored$shared)[rownames(mu), samples]
observed <- read_table("observed_proportions.csv")
observed <- observed[observed$time == time, ]
observed <- stats::setNames(observed$observed, observed$cell_type)[colnames(mu)]
stopifnot(!anyNA(observed))
estimate_of <- function(sample) {
  x <- decovart[decovart$sample_id == sample, ]
  stats::setNames(x$proportion, x$cell_type)[colnames(mu)]
}

# --- Frozen covariances -----------------------------------------------------------

# Least squares works on the shares of the panel transcripts, as in the
# comparison of the methods; the shares are converted to proportions of cells.
size <- colSums(mu)
to_shares <- function(p) p * size / sum(p * size)
to_cells <- function(q) (q / size) / sum(q / size)
mu_shares <- sweep(mu, 2L, size, "/")
sigma_shares <- sigma
for (j in seq_along(size)) {
  sigma_shares[,, j] <- sigma[,, j] / size[[j]]
}
rmse <- function(p) sqrt(mean((p - observed)^2))
errors <- lapply(samples, function(s) {
  y <- bulk[, s] / sum(bulk[, s])
  own <- estimate_of(s)
  frozen_at <- list(
    lsei = deconvolute_ratios_deconrnaseq(y, mu_shares),
    DeCovarT = to_shares(own),
    observed = to_shares(observed)
  )
  fits <- list(WLS = deconvolute_ratios_wls, GLS = deconvolute_ratios_gls)
  rows <- expand.grid(
    method = names(fits),
    covariance_at = names(frozen_at),
    stringsAsFactors = FALSE
  )
  rows$rmse <- mapply(
    function(method, at) {
      q <- fits[[method]](
        y,
        mu_shares,
        sigma_shares,
        frozen_at[[at]],
        "single_cell"
      )
      rmse(to_cells(q))
    },
    rows$method,
    rows$covariance_at
  )
  rbind(
    data.frame(sample_id = s, rows),
    data.frame(
      sample_id = s,
      method = "DeCovarT",
      covariance_at = "its own estimate",
      rmse = rmse(own)
    )
  )
})
errors <- do.call(rbind, errors)
utils::write.csv(errors, file.path(out_dir, "errors.csv"), row.names = FALSE)
print(stats::aggregate(rmse ~ method + covariance_at, errors, mean), digits = 3)
rm(sigma_shares)
invisible(gc())

# --- Fisher information ------------------------------------------------------------

contrasts <- list(
  c("Pre-somitic mesoderm", "Caudal mesoderm"),
  c("Pre-somitic mesoderm", "Somite differentiation front"),
  c("Pre-somitic mesoderm", "Gut")
)
split_rows <- lapply(samples, function(s) {
  p <- estimate_of(s)
  factor <- chol(Reduce(
    `+`,
    lapply(seq_along(p), function(j) p[[j]] * sigma[,, j])
  ))
  whiten <- function(v) backsolve(factor, v, transpose = TRUE)
  y <- whiten(bulk[, s])
  fitted <- whiten(drop(mu %*% p))
  mean_scale <- sum(fitted * y) / sum(fitted^2)
  variance_scale <- sum((y - mean_scale * fitted)^2) / nrow(mu)
  # c^2 / phi plays the part of the number of cells: n when every cell is
  # captured as in the reference.
  cells <- mean_scale^2 / variance_scale
  do.call(
    rbind,
    lapply(contrasts, function(pair) {
      d <- stats::setNames(numeric(ncol(mu)), colnames(mu))
      d[pair] <- c(1, -1)
      i <- fisher_split(p, mu, sigma, "single_cell", cells, d)
      data.frame(
        sample_id = s,
        contrast = paste(pair, collapse = " - "),
        mean_scale = mean_scale,
        variance_scale = variance_scale,
        effective_cells = cells,
        mahalanobis = i$direction_information[["mean"]],
        covariance_derivative = i$direction_information[["cov"]],
        f_cov_contrast = i$f_cov_direction,
        f_cov = i$f_cov
      )
    })
  )
})
split_rows <- do.call(rbind, split_rows)
utils::write.csv(
  split_rows,
  file.path(out_dir, "fisher_split.csv"),
  row.names = FALSE
)
print(split_rows[-2L], digits = 3)
