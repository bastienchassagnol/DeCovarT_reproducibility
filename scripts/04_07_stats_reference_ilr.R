# OPENBLAS_NUM_THREADS=1 setsid nohup Rscript --no-save --no-restore \
#   scripts/04_07_stats_reference_ilr.R reference=suppinger \
#   > "logs/04_07_reference_ilr_suppinger_$(date +%F).log" 2>&1 < /dev/null &
#
# Arguments: reference=<name>  times=48h,72h,96h  cores=6  delta_close=<sd>
#            covariance=spherical_group
#
# Early-Wnt against standard-Wnt ILR effects with one single-cell
# reference (Figure 4 k), Welch panel of that reference, DeCovarT
# shrinkage at the level selected by the summed bulk likelihood:
#   1. Newton refits of the six bulks of a time on the parts present in
#      every bulk (R/04_07_stats_reference_ilr.R, reduced_newton_inputs());
#   2. group model, one between-bulk variance per arm (spherical_group;
#      covariance=spherical for a common one), Gaussian route
#      (DeCovarT::fit_composition_groups());
#   3. hybrid route: the quadratic expansion of the profile likelihood is
#      kept for the bulks whose integrand mode lies within delta_close
#      standard errors of their estimate, and redone at the Laplace point
#      for the others (fit_groups_hybrid());
#   4. per-type ILR pivot contrasts, Wald and profile
#      (DeCovarT::contrast_composition_groups(estimand = "ilr_pivot")), for
#      both routes;
#   5. log marginal of every bulk at both fits by the Gaussian closed form,
#      Laplace and adaptive Gauss-Hermite of order 3
#      (DeCovarT::log_marginal_single_cell()).
# delta_close defaults to the value chosen by the adaptive sandbox
# (05_03 part=adaptive, sandbox_adaptive_choice.csv), else 1.
#
# Outputs, output/early_wnt_inference/references/<reference>/:
#   inputs_<time>.rds, groups_<time>.rds, contrasts_ilr.csv,
#   marginal_check.csv, hybrid_trace.csv, status.csv

root <- here::here()
suppressPackageStartupMessages(library(Matrix))
source(file.path(root, "R", "02_00_utils.R"))
source(file.path(root, "R", "02_01_stats_quality_control.R"))
source(file.path(root, "R", "03_01_stats_covariance_estimation.R"))
source(file.path(root, "R", "04_01_stats_deconvolution.R"))
source(file.path(root, "R", "04_07_stats_reference_ilr.R"))
stopifnot(utils::packageVersion("DeCovarT") >= "3.0.0",
  "log_marginal_single_cell" %in% getNamespaceExports("DeCovarT"))

cli <- commandArgs(trailingOnly = TRUE)
cli_value <- function(key, default) {
  hit <- grep(paste0("^", key, "="), cli, value = TRUE)
  if (length(hit) == 0L) {
    return(default)
  }
  strsplit(sub(paste0("^", key, "="), "", hit[[1L]]), ",", fixed = TRUE)[[1L]]
}
reference <- cli_value("reference", "suppinger")
run_times <- cli_value("times", c("48h", "72h", "96h"))
cores <- as.integer(cli_value("cores", "6"))
covariance <- cli_value("covariance", "spherical_group")
seed <- 20261128L
gene_set <- "welch"
base_dir <- file.path(root, "output", "early_wnt_inference")
choice_path <- file.path(base_dir, "sandbox_adaptive_choice.csv")
delta_close <- as.numeric(cli_value("delta_close",
  if (file.exists(choice_path)) utils::read.csv(choice_path)$delta_close[[1L]] else 1))
out_dir <- file.path(base_dir, "references", reference)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
progress <- file.path(out_dir, "progress.tsv")
dirs <- reference_dirs(reference, root)
log_progress(progress, "plan", reference, paste(run_times, collapse = ","), delta_close)

lsel <- utils::read.csv(file.path(dirs$deconvolution, "lambda_selection.csv"))
lsel <- lsel[lsel$gene_set == gene_set & lsel$family == "shrinkage" &
  lsel$selected_profile %in% c(TRUE, "TRUE"), ]
htseq <- read_bulk_htseq(file.path(root, "data", "raw",
  "GSE229386_AllHTSeqCountsWithGeneNames.txt.gz"))
design <- bulk_sample_design(colnames(htseq$counts))
slots <- readRDS(file.path(dirs$tier_01, "scored_slots.rds"))

contrasts <- list()
checks <- list()
traces <- list()
status <- list()
parts <- list()
# Writes the outputs of the times finished so far. Rows of other times
# already on disk are kept, so a run on some times (or one that stops at a
# later time) does not erase the others.
write_outputs <- function() {
  done <- names(status)
  outputs <- list(contrasts_ilr.csv = contrasts, marginal_check.csv = checks,
    hybrid_trace.csv = traces, status.csv = status, parts.csv = parts)
  for (name in names(outputs)) {
    path <- file.path(out_dir, name)
    old <- if (file.exists(path)) utils::read.csv(path, fileEncoding = "UTF-8", check.names = FALSE)
    if (!is.null(old)) old <- old[!old$time %in% done, , drop = FALSE]
    out <- bind_fill(c(list(old), unname(outputs[[name]])))
    if (!is.null(out) && nrow(out)) {
      utils::write.csv(out, path, row.names = FALSE, fileEncoding = "UTF-8")
    }
  }
}
for (tm in run_times) {
  write_outputs()
  t0 <- proc.time()[["elapsed"]]
  # One level per time; when the arms disagree, the standard arm's level.
  lv <- lsel[lsel$time == tm, ]
  lambda <- unique(lv$tuning)
  if (length(lambda) > 1L) lambda <- lv$tuning[lv$arm == "standard"][[1L]]
  moments <- readRDS(file.path(dirs$plugin, paste0("moments_", tm, "_", gene_set, ".rds")))
  genes <- moments$genes
  sigma <- build_sigma(moments, "shrinkage", lambda = lambda)
  bulk <- bulk_symbol_counts(htseq, slots$shared, genes)[genes, , drop = FALSE]
  samples <- design$sample_id[design$time == tm]
  est <- read_fit_store(file.path(dirs$deconvolution, "fits", tm), "shrinkage", "estimates")
  # The store also holds other covariance families at the same tuning value.
  est <- est[est$family %in% "shrinkage" & est$gene_set == gene_set &
    abs(est$tuning - lambda) < 1e-9, ]
  p_start <- t(vapply(samples, function(sid) {
    e <- est[est$sample_id == sid, ]
    stats::setNames(e$proportion, e$cell_type)[colnames(moments$mu)]
  }, numeric(ncol(moments$mu))))
  if (anyNA(p_start)) {
    stop("No stored shrinkage fit at lambda = ", lambda, " for ",
      paste(samples[rowSums(is.na(p_start)) > 0], collapse = ", "), " (", tm,
      "); rerun the 04_01 sweep of ", reference, ".")
  }
  group <- as.integer(design$arm[match(samples, design$sample_id)] == "early")
  log_progress(progress, "plan", paste("reduced", tm), lambda, length(genes), ncol(p_start))
  red <- reduced_newton_inputs(p_start, bulk, moments$mu, sigma, cores = cores)
  # Mean starting proportion per arm of every part: a dropped part present
  # in one arm only is drawn as a cross in Figure 4 k.
  parts[[tm]] <- data.frame(reference = reference, time = tm, cell_type = colnames(p_start),
    kept = colnames(p_start) %in% red$types,
    standard = colMeans(p_start[group == 0L, , drop = FALSE]),
    early = colMeans(p_start[group == 1L, , drop = FALSE]), row.names = NULL)
  if (is.null(red)) {
    status[[tm]] <- data.frame(reference = reference, time = tm, lambda = lambda,
      genes = length(genes), parts = 0L, dropped = paste(colnames(p_start), collapse = "; "),
      note = "fewer than two parts present in every bulk", far = NA, iterations = NA,
      minutes = (proc.time()[["elapsed"]] - t0) / 60)
    log_progress(progress, "done", paste("reduced", tm), "fewer than two parts")
    next
  }
  saveRDS(red[c("types", "dropped", "rho", "vcov_rho", "p", "loglik")],
    file.path(out_dir, paste0("inputs_", tm, ".rds")))
  log_progress(progress, "done", paste("reduced", tm), paste(red$types, collapse = "; "))

  hyb <- fit_groups_hybrid(red, bulk, group, delta_close = delta_close,
    covariance = covariance, cores = cores, seed = seed)
  saveRDS(list(gaussian = hyb$gaussian, hybrid = hyb$fit, far = hyb$far),
    file.path(out_dir, paste0("groups_", tm, ".rds")))
  traces[[tm]] <- cbind(reference = reference, time = tm, hyb$trace)
  log_progress(progress, "done", paste("hybrid", tm), sum(hyb$far), hyb$iterations)

  for (route in c("gaussian", "hybrid")) {
    fit <- if (route == "gaussian") hyb$gaussian else hyb$fit
    for (m in c("wald", "profile")) {
      r <- tryCatch(DeCovarT::contrast_composition_groups(fit, m, estimand = "ilr_pivot"),
        error = function(e) {
          log_progress(progress, "done", paste("contrast failed", tm, route, m), conditionMessage(e))
          NULL
        })
      if (is.null(r)) next
      r <- r[r$estimand == "ilr_pivot", , drop = FALSE]
      contrasts[[length(contrasts) + 1L]] <- cbind(reference = reference, time = tm,
        route = route, r, parts = paste(red$types, collapse = "; "),
        dropped = paste(red$dropped, collapse = "; "))
    }
    ck <- marginal_check(red, bulk, fit, group, cores = cores)
    checks[[length(checks) + 1L]] <- cbind(reference = reference, time = tm, route = route,
      far = hyb$far, ck)
    log_progress(progress, "done", paste("check", tm, route),
      round(sum(ck$gaussian), 3), round(sum(ck$laplace), 3), round(sum(ck$adaptive), 3))
  }
  status[[tm]] <- data.frame(reference = reference, time = tm, lambda = lambda,
    genes = length(genes), parts = length(red$types),
    dropped = paste(red$dropped, collapse = "; "), note = "", far = sum(hyb$far),
    iterations = hyb$iterations, minutes = (proc.time()[["elapsed"]] - t0) / 60)
}
write_outputs()
log_progress(progress, "done", reference)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "session_info.txt"))
