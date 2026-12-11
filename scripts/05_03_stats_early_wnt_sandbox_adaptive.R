# OPENBLAS_NUM_THREADS=1 setsid nohup Rscript --no-save --no-restore \
#   scripts/05_03_stats_early_wnt_sandbox_adaptive.R \
#   > "logs/05_03_early_wnt_sandbox_adaptive_$(date +%F).log" 2>&1 < /dev/null &
#
# Arguments: cores=6  n_sub=200  tol=0.05
#
# Follow-up of the sandbox of scripts/05_03_stats_early_wnt_sandbox.R
# (chapter 5, #sec-ewnt-sandbox). That sandbox took QMC with 2^14 points
# on N(rho_hat, U) as the reference of the integrated profile likelihood
#   log int exp(l*(rho) - l*(rho_hat)) phi(rho; m, tau^2 I) d rho,
# but its nodes sit where l* peaks, not where the integrand peaks once m
# moves away from rho_hat. Here the reference is adaptive Gauss-Hermite
# (DeCovarT::log_marginal_single_cell()), centred at the mode of the
# integrand, at the highest order computed; it is compared with
#   - the Gaussian closed form (quadratic l* at rho_hat),
#   - Laplace (adaptive order 1),
#   - adaptive Gauss-Hermite of lower orders,
#   - Gauss-Hermite of order 5 and QMC (1,024 points) on N(rho_hat, U)
#     (DeCovarT::integration_nodes_single_cell()),
# as a function of the displacement delta of the integrand mode from
# rho_hat, in standard errors. Bulks are refitted by Newton on the parts
# present in every bulk (reduced_newton_inputs()), so every bulk has U.
#   subset: n_sub genes drawn at 72 h and 96 h, refitted; shifts 0, 0.25,
#     0.5, 1, 2 marginal sd, tau 0.1 and 0.5;
#   full: the Welch panel at 72 h (same grid) and 96 h (shifts 0, 1, 2,
#     tau 0.5, adaptive orders 3 and 5 only: one profile evaluation takes
#     about 14 s at 96 h).
# delta_close is the largest displacement of the grid at which the
# Gaussian closed form stays within tol of the reference in every row;
# read by scripts/04_07_stats_reference_ilr.R.
#
# Outputs (output/early_wnt_inference/): sandbox_adaptive.csv,
#   sandbox_adaptive_choice.csv

root <- here::here()
suppressPackageStartupMessages(library(Matrix))
source(file.path(root, "R", "02_00_utils.R"))
source(file.path(root, "R", "02_01_stats_quality_control.R"))
source(file.path(root, "R", "03_01_stats_covariance_estimation.R"))
source(file.path(root, "R", "04_01_stats_deconvolution.R"))
source(file.path(root, "R", "04_07_stats_reference_ilr.R"))
stopifnot("log_marginal_single_cell" %in% getNamespaceExports("DeCovarT"))

cli <- commandArgs(trailingOnly = TRUE)
cli_value <- function(key, default) {
  hit <- grep(paste0("^", key, "="), cli, value = TRUE)
  if (length(hit) == 0L) default else sub(paste0("^", key, "="), "", hit[[1L]])
}
cores <- as.integer(cli_value("cores", "6"))
n_sub <- as.integer(cli_value("n_sub", "200"))
tol <- as.numeric(cli_value("tol", "0.05"))
seed <- 20261128L
out_dir <- file.path(root, "output", "early_wnt_inference")
progress <- file.path(out_dir, "progress.tsv")
dirs <- reference_dirs("suppinger", root)
htseq <- read_bulk_htseq(file.path(root, "data", "raw",
  "GSE229386_AllHTSeqCountsWithGeneNames.txt.gz"))
slots <- readRDS(file.path(dirs$tier_01, "scored_slots.rds"))

log_marginal_nodes <- function(nd, m, tau) {
  z <- sweep(nd$nodes, 2L, m) / tau
  a <- nd$log_weight - 0.5 * ncol(z) * log(2 * pi) - ncol(z) * log(tau) - 0.5 * rowSums(z * z)
  mx <- max(a)
  mx + log(sum(exp(a - mx)))
}

settings <- list(
  list(tm = "72h", panel = "subset", shifts = c(0, 0.25, 0.5, 1, 2), taus = c(0.1, 0.5), orders = c(3L, 5L, 7L, 11L)),
  list(tm = "96h", panel = "subset", shifts = c(0, 0.25, 0.5, 1, 2), taus = c(0.1, 0.5), orders = c(3L, 5L, 7L)),
  list(tm = "72h", panel = "full", shifts = c(0, 0.25, 0.5, 1, 2), taus = c(0.1, 0.5), orders = c(3L, 5L, 7L, 11L)),
  list(tm = "96h", panel = "full", shifts = c(0, 1, 2), taus = 0.5, orders = c(3L, 5L))
)
rows <- list()
for (st in settings) {
  tm <- st$tm
  fits <- readRDS(file.path(out_dir, paste0("fits_newton_", tm, ".rds")))
  moments <- readRDS(file.path(dirs$plugin, paste0("moments_", tm, "_welch.rds")))
  sigma <- build_sigma(moments, "shrinkage", lambda = fits[[1L]]$lambda)
  genes <- moments$genes
  if (st$panel == "subset") {
    genes <- withr::with_seed(seed, sort(sample(genes, n_sub)))
  }
  mu <- moments$mu[genes, , drop = FALSE]
  sg <- sigma[genes, genes, , drop = FALSE]
  bulk <- bulk_symbol_counts(htseq, slots$shared, moments$genes)[genes, names(fits), drop = FALSE]
  p_start <- do.call(rbind, lapply(fits, function(f) f$p[colnames(mu)]))
  rownames(p_start) <- names(fits)
  log_progress(progress, "plan", paste("sandbox adaptive", tm, st$panel), length(genes))
  red <- reduced_newton_inputs(p_start, bulk, mu, sg, cores = cores)
  if (is.null(red)) {
    log_progress(progress, "done", paste("sandbox adaptive", tm, st$panel), "fewer than two parts")
    next
  }
  d <- ncol(red$rho)
  res <- parallel::mclapply(rownames(red$p), function(sid) {
    i <- match(sid, rownames(red$p))
    y <- as.numeric(bulk[, sid])
    rho <- red$rho[i, ]
    U <- red$vcov_rho[[i]]
    fixed <- lapply(list(list(method = "gauss_hermite", order = 5L, n = 1L),
      list(method = "qmc", order = 1L, n = 1024L)), function(r) {
      t0 <- proc.time()[["elapsed"]]
      nd <- DeCovarT::integration_nodes_single_cell(y, red$mu, red$sigma, rho, U,
        method = r$method, order = r$order, n_draws = r$n, seed = seed)
      list(rule = r, nodes = nd, sec = proc.time()[["elapsed"]] - t0)
    })
    out <- list()
    for (sh in st$shifts) for (tau in st$taus) {
      m <- rho + sh * sqrt(diag(U))
      Xi <- diag(tau^2, d)
      delta <- mode_displacement(rho, U, m, Xi)
      one <- function(method, order = 1L) {
        t0 <- proc.time()[["elapsed"]]
        v <- tryCatch(DeCovarT::log_marginal_single_cell(y, red$mu, red$sigma, rho, U, m, Xi,
          method = method, order = order), error = function(e) NULL)
        data.frame(method = if (method == "adaptive") "adaptive" else method,
          order = if (method == "adaptive") order else 0L,
          n_nodes = if (method == "adaptive") order^d else if (method == "laplace") 1L else 0L,
          value = if (is.null(v)) NA_real_ else v$value,
          sec = proc.time()[["elapsed"]] - t0)
      }
      r <- rbind(
        one("gaussian"),
        one("laplace"),
        do.call(rbind, lapply(st$orders, function(o) one("adaptive", o))),
        do.call(rbind, lapply(fixed, function(x) data.frame(
          method = paste0("fixed_", x$rule$method), order = x$rule$order,
          n_nodes = nrow(x$nodes$nodes), value = log_marginal_nodes(x$nodes, m, tau),
          sec = x$sec)))
      )
      out[[length(out) + 1L]] <- cbind(sample_id = sid, shift = sh, tau = tau, delta = delta, r)
    }
    log_progress(progress, "done", paste("sandbox adaptive", tm, st$panel, sid))
    do.call(rbind, out)
  }, mc.cores = min(cores, nrow(red$p)), mc.preschedule = FALSE)
  res <- do.call(rbind, res)
  ref <- stats::ave(ifelse(res$method == "adaptive" & res$order == max(st$orders), res$value, NA),
    res$sample_id, res$shift, res$tau, FUN = function(v) max(v, na.rm = TRUE))
  res$reference <- ref
  res$error <- abs(res$value - ref)
  res$time <- tm
  res$panel <- st$panel
  res$genes <- length(genes)
  res$d <- d
  res$parts <- paste(red$types, collapse = "; ")
  rows[[length(rows) + 1L]] <- res
  utils::write.csv(do.call(rbind, rows), file.path(out_dir, "sandbox_adaptive.csv"),
    row.names = FALSE, fileEncoding = "UTF-8")
  log_progress(progress, "done", paste("sandbox adaptive", tm, st$panel))
}
all_rows <- do.call(rbind, rows)

# Largest displacement of the grid at which the Gaussian closed form is
# within tol of the reference in every row at or below it.
gau <- all_rows[all_rows$method == "gaussian", ]
grid <- sort(unique(round(gau$delta, 2)))
ok <- vapply(grid, function(dl) all(gau$error[gau$delta <= dl + 1e-9] <= tol, na.rm = TRUE), logical(1))
delta_close <- if (length(ok) && ok[[1L]]) max(grid[cumprod(ok) == 1]) else 0
lower_orders <- stats::aggregate(error ~ method + order + panel + time, all_rows, max)
utils::write.csv(data.frame(delta_close = delta_close, tol = tol,
  rows = nrow(gau), max_gaussian_error = max(gau$error, na.rm = TRUE)),
  file.path(out_dir, "sandbox_adaptive_choice.csv"), row.names = FALSE)
print(lower_orders)
log_progress(progress, "done", "sandbox adaptive all", delta_close)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "session_info_sandbox_adaptive.txt"))
