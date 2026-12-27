# OPENBLAS_NUM_THREADS=1 Rscript --no-save --no-restore \
#   scripts/04_12_stats_interval_comparison.R cores=40
#
# Arguments: n_sim=1000  cores=<half the cores>
#
# Early pulse against control: the 95% interval of Figure 4 j compared with
# other intervals, for each single-cell reference and time (Appendix E4).
#
# Deconvolution error kept, from the fits stored by
# scripts/04_07_stats_reference_ilr.R (Gaussian approximation of each bulk
# likelihood):
#   profile            Figure 4 j, one between-batch variance per arm
#   profile_shared     one variance for both arms, on the same Gaussian
#                      approximations (their expansion points are not moved)
#   profile_calibrated profile, with the threshold 3.84 replaced by the 95%
#                      quantile of the likelihood ratio in n_sim simulated sets
#                      of three batches per arm
#   wald               delta method on the same fit
# Estimate of each bulk sample taken as exact, on the proportions of the same
# cell types:
#   welch, moderated (limma, after propeller), dirichlet (DirichletReg), sccomp
# At 48 h the gastruloid reference and the matching atlas classes keep fewer
# than two cell types in every bulk sample: these four methods run there on all
# the cell types. The atlas with every class is left out at 48 h (artefact of
# extra-embryonic endoderm, Appendix E1).
#
# Two scales: change of the log odds, and change of the proportion at the centre
# of each arm (the mean of each arm for the methods without a model).
#
# Outputs, output/early_wnt_inference/references/:
#   interval_comparison.csv   reference, time, method, cell_type, scale,
#                             estimate, lower, upper, note
#   interval_calibration.csv  threshold and coverage of the profile interval,
#                             simulated from the fit with one variance per arm
#                             and from the fit with a shared variance

root <- here::here()
source(file.path(root, "R", "02_00_utils.R"))
source(file.path(root, "R", "04_01_stats_deconvolution.R"))
source(file.path(root, "R", "04_12_stats_interval_comparison.R"))
cli <- commandArgs(trailingOnly = TRUE)
cli_value <- function(key, default) {
  hit <- grep(paste0("^", key, "="), cli, value = TRUE)
  if (length(hit) == 0L) default else as.integer(sub(paste0("^", key, "="), "", hit[[1L]]))
}
n_sim <- cli_value("n_sim", 1000L)
cores <- cli_value("cores", floor(parallel::detectCores() / 2))
seed <- 20261227L
dir <- file.path(root, "output", "early_wnt_inference", "references")
# A model compiled by another version of cmdstanr does not load.
stan_cache <- Sys.getenv("DECOVART_STAN_CACHE", file.path(tempdir(), "stan"))
dir.create(stan_cache, recursive = TRUE, showWarnings = FALSE)
stan_out <- file.path(tempdir(), "sccomp")
dir.create(stan_out, showWarnings = FALSE)

# Proportions of the six bulk samples at 48 h, all the cell types.
proportions_48h <- function(reference) {
  dirs <- reference_dirs(reference, root)
  selected <- utils::read.csv(file.path(dirs$deconvolution, "lambda_selection.csv"))
  selected <- selected[selected$gene_set == "welch" & selected$family == "shrinkage" &
    selected$selected_profile %in% c(TRUE, "TRUE") & selected$time == "48h", ]
  lambda <- unique(selected$tuning)
  if (length(lambda) > 1L) lambda <- selected$tuning[selected$arm == "standard"][[1L]]
  est <- read_fit_store(file.path(dirs$deconvolution, "fits", "48h"), "shrinkage", "estimates")
  est <- est[est$family %in% "shrinkage" & est$gene_set == "welch" &
    abs(est$tuning - lambda) < 1e-9 & grepl("^48h", est$sample_id), ]
  p <- tapply(est$proportion, list(est$sample_id, est$cell_type), mean)
  stopifnot(nrow(p) == 6L, abs(rowSums(p) - 1) < 1e-6,
    !anyDuplicated(est[c("sample_id", "cell_type")]))
  p
}

simple_methods <- function(p, group, tag) {
  run <- function(method, f) {
    r <- tryCatch(f(), error = function(e) {
      message(tag, " ", method, ": ", conditionMessage(e))
      data.frame(cell_type = colnames(p), scale = "proportion", estimate = NA_real_,
        lower = NA_real_, upper = NA_real_, note = "no convergence")
    })
    if (is.null(r$note)) {
      d <- attr(r, "diagnostics")
      r$note <- if (is.null(d)) "" else {
        sprintf("R-hat %.3f, %d divergent transitions of 4,000", d$rhat, d$divergent)
      }
    }
    cbind(method = method, r)
  }
  rbind(
    run("welch", function() t_intervals(p, group, "welch")),
    run("moderated", function() t_intervals(p, group, "moderated")),
    run("dirichlet", function() dirichlet_intervals(p, group)),
    run("sccomp", function() sccomp_intervals(p, group, stan_out, stan_cache, seed = 1L))
  )
}

references <- c("suppinger", "ps2024_knowledge_wg", "ps2024_spillover_wg")
slots <- expand.grid(time = c("48h", "72h", "96h"), reference = references,
  stringsAsFactors = FALSE)
slots <- slots[!(slots$reference == "ps2024_spillover_wg" & slots$time == "48h"), ]
# The slots run together. Their share of the cores follows the square of the
# number of cell types in the model, as their computing time does.
parts <- mapply(function(reference, time) {
  path <- file.path(dir, reference, paste0("inputs_", time, ".rds"))
  if (time == "48h") 1L else length(readRDS(path)$types)
}, slots$reference, slots$time)
share <- pmax(1L, floor(cores * parts^2 / sum(parts^2)))
one_slot <- function(k) {
  cores <- share[[k]]
  intervals <- list()
  calibration <- list()
  reference <- slots$reference[[k]]
  time <- slots$time[[k]]
  tag <- paste(reference, time)
  t0 <- proc.time()[["elapsed"]]
  add <- function(method, r) {
    intervals[[length(intervals) + 1L]] <<- cbind(reference = reference, time = time,
      method = method, r, note = "")
  }
  if (time == "48h") {
    p <- proportions_48h(reference)
    group <- as.integer(grepl("Early", rownames(p)))
  } else {
    inputs <- readRDS(file.path(dir, reference, paste0("inputs_", time, ".rds")))
    fit <- readRDS(file.path(dir, reference, paste0("groups_", time, ".rds")))$hybrid
    s <- fit$setup
    group <- s$group
    p <- inputs$p
    colnames(p) <- inputs$types
    stopifnot(identical(fit$cell_types, inputs$types),
      identical(group, as.integer(grepl("Early", rownames(p)))))
    shared <- DeCovarT::fit_composition_groups(s$rho, s$vcov_rho, group,
      covariance = "spherical", nodes = s$nodes, cell_types = fit$cell_types, V = s$V)
    profile <- model_intervals(fit, "profile", cores = cores)
    add("profile", profile)
    add("wald", model_intervals(fit, "wald"))
    add("profile_shared", model_intervals(shared, "profile", cores = cores))
    lr <- list(
      one_per_arm = simulate_likelihood_ratios(fit, fit, n_sim, cores, seed),
      shared = simulate_likelihood_ratios(shared, fit, n_sim, cores, seed)
    )
    for (law in names(lr)) {
      x <- lr[[law]]
      stopifnot(x > -1e-2)
      threshold <- apply(x, 1:2, stats::quantile, probs = 0.95)
      coverage <- apply(x <= stats::qchisq(0.95, 1), 1:2, mean)
      calibration[[length(calibration) + 1L]] <- data.frame(reference = reference,
        time = time, simulated_from = law, cell_type = rep(rownames(threshold), 2L),
        scale = rep(colnames(threshold), each = nrow(threshold)),
        threshold = as.numeric(threshold), coverage = as.numeric(coverage), n_sim = n_sim,
        sd_control = if (law == "shared") shared$sd[1L, 1L] else fit$sd[1L, 1L],
        sd_early = if (law == "shared") shared$sd[2L, 1L] else fit$sd[2L, 1L])
      if (law == "one_per_arm") {
        add("profile_calibrated", calibrated_intervals(fit, profile, threshold, cores))
      }
    }
  }
  intervals[[length(intervals) + 1L]] <- cbind(reference = reference, time = time,
    simple_methods(p, group, tag))
  message(tag, ": ", round(proc.time()[["elapsed"]] - t0), " s")
  list(intervals = do.call(rbind, intervals), calibration = do.call(rbind, calibration))
}
results <- parallel::mclapply(seq_len(nrow(slots)), one_slot, mc.cores = nrow(slots),
  mc.preschedule = FALSE)
failed <- vapply(results, inherits, logical(1), "try-error")
if (any(failed)) stop("Slots failed: ", paste(unlist(results[failed]), collapse = " "))
write_table <- function(x, name) {
  utils::write.csv(do.call(rbind, lapply(results, `[[`, x)), file.path(dir, name), row.names = FALSE,
    fileEncoding = "UTF-8")
}
write_table("calibration", "interval_calibration.csv")
write_table("intervals", "interval_comparison.csv")
