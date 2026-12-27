# OPENBLAS_NUM_THREADS=1 setsid nohup Rscript --no-save --no-restore \
#   scripts/05_04_stats_early_wnt_inference.R stage=light \
#   > "logs/05_04_early_wnt_inference_$(date +%F).log" 2>&1 &
#
# Arguments: stage=light|contrasts|boundary|bootstrap  times=48h,72h,96h  n_boot=1000
#   cores=<half the cores>
#
# Early-Wnt versus standard-Wnt composition tests, one time point at a
# time (DeCovarT vignette 2.2, #sec-sc-groups), on the Newton refits of
# scripts/05_02_stats_early_wnt_newton_fits.R. D_i = 1 for early Wnt.
#
# Parts at zero in any bulk are dropped for the Gaussian, plug-in, MANOVA
# and bootstrap variants, which use the sub-composition of the parts present
# in every bulk (subcomposition_inputs(), R/05_01_*); the node model keeps
# the full composition. At 48 h one part remains (the standard arm is a
# vertex) and those variants are undefined.
#
# stage=light (minutes):
#   - omnibus likelihood-ratio tests of DeCovarT::test_composition_groups()
#     for strategy {plug-in (U_i = 0), Gaussian measurement error, exact
#     integrated profile likelihood on fixed nodes} x covariance {none,
#     spherical, spherical_group, diagonal} x estimand {ilr, proportion},
#     chi-square calibration;
#   - plug-in MANOVA on the ILR estimates: Pillai, Wilks, Hotelling-Lawley,
#     Roy (stats::summary.manova);
#   - baseline regularised Wald on the proportions (gamma = 1 and 0.5),
#     chi-square reference only;
#   - per-type contrasts: delta-Wald and profile for the Gaussian and node
#     models, Welch t-tests on the proportions.
# stage=contrasts: the profile intervals of contrasts_light.csv only, computed
#   again from the stored models_<time>.rds.
# stage=bootstrap (heavy, forked on half the cores): B = n_boot null
#   bootstrap of the two most promising omnibus variants (Gaussian
#   measurement error, spherical and spherical_group covariance, mean-
#   proportion null) and of the regularised Wald baseline; percentile
#   bootstrap of the per-type contrasts of the Gaussian spherical model.
#
# Outputs (output/early_wnt_inference/): omnibus_light.csv, manova.csv,
#   contrasts_light.csv, nodes_<time>.rds, models_<time>.rds,
#   omnibus_bootstrap.csv, contrasts_bootstrap.csv, boot_draws_<time>.rds

root <- here::here()
source(file.path(root, "R", "02_00_utils.R"))
source(file.path(root, "R", "05_01_stats_early_wnt_baselines.R"))
suppressPackageStartupMessages(library(Matrix))
source(file.path(root, "R", "02_01_stats_quality_control.R"))
source(file.path(root, "R", "03_01_stats_covariance_estimation.R"))
source(file.path(root, "R", "04_01_stats_deconvolution.R"))

cli <- commandArgs(trailingOnly = TRUE)
cli_value <- function(key, default) {
  hit <- grep(paste0("^", key, "="), cli, value = TRUE)
  if (length(hit) == 0L) {
    return(default)
  }
  strsplit(sub(paste0("^", key, "="), "", hit[[1L]]), ",", fixed = TRUE)[[1L]]
}
stage <- match.arg(cli_value("stage", "light"), c("light", "contrasts", "bootstrap", "boundary"))
run_times <- cli_value("times", c("48h", "72h", "96h"))
n_boot <- as.integer(cli_value("n_boot", "1000"))
cores <- as.integer(cli_value("cores", floor(parallel::detectCores() / 2)))
seed <- 20261128L
out_dir <- file.path(root, "output", "early_wnt_inference")
progress <- file.path(out_dir, "progress.tsv")
dirs <- reference_dirs("suppinger", root)

# A bulk whose Newton fit runs to a face of the simplex has a singular
# profile Hessian: no ILR estimate or U_i (the Firth fit of
# 05_02_stats_early_wnt_firth_faces.R reached the same face on these
# bulks). Gaussian and plug-in variants are then undefined at that time;
# the integrated profile likelihood (nodes) is not.
is_face <- function(f) {
  !(is.matrix(f$vcov_rho) && all(is.finite(f$vcov_rho)) &&
    all(eigen(f$vcov_rho, symmetric = TRUE, only.values = TRUE)$values > 0))
}
load_time <- function(tm) {
  fits <- readRDS(file.path(out_dir, paste0("fits_newton_", tm, ".rds")))
  face <- vapply(fits, is_face, logical(1))
  types <- names(fits[[1L]]$p)
  list(
    fits = fits,
    types = types,
    rho = do.call(rbind, lapply(fits, `[[`, "rho")),
    vcov_rho = lapply(fits, `[[`, "vcov_rho"),
    p = do.call(rbind, lapply(fits, function(f) f$p[types])),
    group = as.integer(vapply(fits, `[[`, "", "arm") == "early"),
    face = face
  )
}

# Node settings chosen by the sandbox (scripts/05_03); Gauss-Hermite of
# order 3 when the sandbox has not run.
node_choice <- function(d) {
  path <- file.path(out_dir, "sandbox_choice.csv")
  if (file.exists(path)) {
    ch <- utils::read.csv(path)
    ch <- ch[ch$d == d, ]
    if (nrow(ch) == 1L) {
      return(list(method = ch$method, order = ch$order, n_draws = ch$n_draws))
    }
  }
  list(method = "gauss_hermite", order = 3L, n_draws = 0L)
}

nodes_for_time <- function(tm, dat) {
  path <- file.path(out_dir, paste0("nodes_", tm, ".rds"))
  if (file.exists(path)) {
    return(readRDS(path))
  }
  d <- ncol(dat$rho)
  ch <- node_choice(d)
  moments <- readRDS(file.path(dirs$plugin, paste0("moments_", tm, "_welch.rds")))
  sigma <- build_sigma(moments, "shrinkage", lambda = dat$fits[[1L]]$lambda)
  htseq <- read_bulk_htseq(file.path(root, "data", "raw",
    "GSE229386_AllHTSeqCountsWithGeneNames.txt.gz"))
  slots <- readRDS(file.path(dirs$tier_01, "scored_slots.rds"))
  bulk <- bulk_symbol_counts(htseq, slots$shared, moments$genes)[moments$genes, , drop = FALSE]
  log_progress(progress, "plan", paste("nodes", tm), ch$method, ch$order, ch$n_draws,
    sum(dat$face))
  nodes <- lapply(names(dat$fits), function(sid) {
    f <- dat$fits[[sid]]
    y <- as.numeric(bulk[, sid])
    if (dat$face[[sid]]) {
      # shortcut: broad proposal N(ilr(floored p), 4^2 I) with 1024 QMC points; enlarge if the fitted group mean leaves the cloud.
      pf <- pmax(f$p, 1e-4)
      std <- DeCovarT::standard_normal_nodes(d, "qmc", n_draws = 1024L, seed = seed)
      out <- nodes_from_proposal(std, DeCovarT::isometric_log_ratio(pf / sum(pf)),
        diag(4, d), y, moments$mu, sigma, cores)
    } else {
      std <- DeCovarT::standard_normal_nodes(d, ch$method, order = ch$order,
        n_draws = max(ch$n_draws, 1L), seed = seed)
      out <- nodes_from_proposal(std, f$rho, t(chol(f$vcov_rho)), y, moments$mu, sigma, cores)
    }
    log_progress(progress, "done", paste("nodes", tm, sid), if (dat$face[[sid]]) "face" else "interior")
    out
  })
  attr(nodes, "choice") <- ch
  saveRDS(nodes, path)
  log_progress(progress, "done", paste("nodes", tm))
  nodes
}

# Moments, covariance and bulk of one time.
time_inputs <- function(tm, dat) {
  moments <- readRDS(file.path(dirs$plugin, paste0("moments_", tm, "_welch.rds")))
  sigma <- build_sigma(moments, "shrinkage", lambda = dat$fits[[1L]]$lambda)
  htseq <- read_bulk_htseq(file.path(root, "data", "raw",
    "GSE229386_AllHTSeqCountsWithGeneNames.txt.gz"))
  slots <- readRDS(file.path(dirs$tier_01, "scored_slots.rds"))
  bulk <- bulk_symbol_counts(htseq, slots$shared, moments$genes)[moments$genes, names(dat$fits), drop = FALSE]
  list(mu = moments$mu, sigma = sigma, bulk = bulk)
}

# Sub-composition of the parts present in every bulk (cached; NULL when
# fewer than two parts remain, as at 48 h where the standard arm is a vertex).
sub_for_time <- function(tm, dat) {
  path <- file.path(out_dir, paste0("subcomposition_", tm, ".rds"))
  if (file.exists(path)) {
    return(readRDS(path))
  }
  log_progress(progress, "plan", paste("subcomposition", tm))
  inp <- time_inputs(tm, dat)
  sub <- subcomposition_inputs(dat, inp$mu, inp$sigma, inp$bulk, cores = cores)
  saveRDS(list(sub = sub), path)
  log_progress(progress, "done", paste("subcomposition", tm),
    if (is.null(sub)) "fewer than two parts" else paste(sub$types, collapse = "; "))
  list(sub = sub)
}

# A run restricted to some times keeps the rows of the other times; columns
# missing on one side are filled with NA.
write_merged <- function(new, path) {
  if (is.null(new) || !nrow(new)) return(invisible(NULL))
  old <- if (file.exists(path) && file.info(path)$size > 5) {
    tryCatch(utils::read.csv(path, stringsAsFactors = FALSE, fileEncoding = "UTF-8"),
      error = function(e) NULL)
  } else {
    NULL
  }
  if (!is.null(old) && "time" %in% names(old) && nrow(old) > 0L) {
    old <- old[!old$time %in% unique(new$time), , drop = FALSE]
    cols <- union(names(old), names(new))
    for (cl in setdiff(cols, names(old))) old[[cl]] <- if (nrow(old)) NA else logical(0)
    for (cl in setdiff(cols, names(new))) new[[cl]] <- NA
    new <- rbind(old[, cols, drop = FALSE], new[, cols, drop = FALSE])
  }
  utils::write.csv(new, path, row.names = FALSE, fileEncoding = "UTF-8")
}

# Models whose per-type contrasts are written to contrasts_light.csv.
contrast_models <- c("nodes|spherical|ilr", "nodes|spherical_group|ilr",
  "gaussian_sub|spherical|ilr", "gaussian_sub|spherical_group|ilr")

if (stage == "contrasts") {
  path <- file.path(out_dir, "contrasts_light.csv")
  table <- utils::read.csv(path, fileEncoding = "UTF-8", check.names = FALSE)
  jobs <- expand.grid(model = contrast_models, time = run_times, stringsAsFactors = FALSE)
  models <- lapply(stats::setNames(run_times, run_times), function(tm) {
    readRDS(file.path(out_dir, paste0("models_", tm, ".rds")))
  })
  rows <- parallel::mclapply(seq_len(nrow(jobs)), function(k) {
    fit <- models[[jobs$time[[k]]]][[jobs$model[[k]]]]
    if (is.null(fit)) return(NULL)
    cbind(jobs[k, ], DeCovarT::contrast_composition_groups(fit, "profile", cores = 5L),
      row.names = NULL)
  }, mc.cores = max(1L, cores %/% 5L), mc.preschedule = FALSE)
  stopifnot(!vapply(rows, inherits, logical(1), "try-error"))
  rows <- do.call(rbind, rows)
  key <- function(d) paste(d$time, d$model, d$cell_type)
  to <- which(table$method == "profile" & table$time %in% run_times)
  from <- match(key(table)[to], key(rows))
  stopifnot(!anyNA(from), nrow(rows) == length(to),
    all.equal(table$estimate[to], rows$estimate[from], tolerance = 1e-6))
  cols <- c("lower", "upper", "p_value", "lower_type", "upper_type")
  table[to, cols] <- rows[from, cols]
  utils::write.csv(table, path, row.names = FALSE, fileEncoding = "UTF-8")
}

if (stage == "light") {
  omnibus <- list()
  manova_rows <- list()
  contrasts <- list()
  for (tm in run_times) {
    dat <- load_time(tm)
    d <- ncol(dat$rho)
    nodes <- nodes_for_time(tm, dat)
    sub <- sub_for_time(tm, dat)$sub
    dropped <- if (is.null(sub)) dat$types[colSums(dat$p < 1e-6) > 0] else sub$dropped
    sub_ok <- !is.null(sub) && all(vapply(sub$vcov_rho, function(u) is.matrix(u) && all(is.finite(u)), logical(1)))
    sub_exp_ok <- sub_ok && all(vapply(sub$vcov_rho_expected, function(u) is.matrix(u) && all(is.finite(u)), logical(1)))
    models <- list()
    grid <- expand.grid(
      strategy = c("nodes", "plugin_sub", "gaussian_sub", "gaussian_sub_expected"),
      covariance = c("none", "spherical", "spherical_group", "diagonal"),
      estimand = c("ilr", "proportion"),
      stringsAsFactors = FALSE
    )
    grid <- grid[!(grid$strategy %in% c("plugin_sub", "nodes") & grid$covariance == "none"), ]
    for (k in seq_len(nrow(grid))) {
      g <- grid[k, ]
      if (g$strategy == "nodes") {
        # The node marginal reads only the nodes; a face bulk enters the
        # starting values through its floored composition.
        rho_in <- dat$rho
        u_in <- dat$vcov_rho
        for (i in which(dat$face)) {
          pf <- pmax(dat$p[i, ], 1e-4)
          rho_in[i, ] <- DeCovarT::isometric_log_ratio(pf / sum(pf))
          u_in[[i]] <- diag(d)
        }
        types_in <- dat$types
        df_note <- ""
      } else {
        ok <- if (g$strategy == "gaussian_sub_expected") sub_exp_ok else sub_ok
        if (!ok) {
          omnibus[[length(omnibus) + 1L]] <- cbind(time = tm, g, statistic = NA, df = NA,
            p_chisq = NA, note = if (is.null(sub)) "undefined: fewer than two parts present in every bulk" else "undefined: a sub-composition covariance is missing")
          next
        }
        rho_in <- sub$rho
        u_in <- switch(g$strategy, plugin_sub = NULL, gaussian_sub = sub$vcov_rho,
          gaussian_sub_expected = sub$vcov_rho_expected)
        types_in <- sub$types
        df_note <- if (length(dropped)) paste("dropped:", paste(dropped, collapse = "; ")) else ""
      }
      res <- tryCatch(
        DeCovarT::test_composition_groups(
          rho_in, u_in, dat$group,
          covariance = g$covariance,
          estimand = g$estimand,
          marginal = if (g$strategy == "nodes") "nodes" else "gaussian",
          integration_nodes = if (g$strategy == "nodes") nodes,
          cell_types = types_in,
          seed = seed
        ),
        error = function(e) e
      )
      key <- paste(g$strategy, g$covariance, g$estimand, sep = "|")
      if (inherits(res, "error")) {
        omnibus[[length(omnibus) + 1L]] <- cbind(time = tm, g, statistic = NA, df = NA,
          p_chisq = NA, note = conditionMessage(res))
        next
      }
      models[[key]] <- res$full
      omnibus[[length(omnibus) + 1L]] <- cbind(time = tm, g,
        statistic = res$table$statistic, df = res$table$df,
        p_chisq = res$table$p_chisq, note = df_note)
    }
    log_progress(progress, "done", paste("omnibus light", tm))

    if (sub_ok && nrow(sub$rho) - 2L >= ncol(sub$rho)) {
      manova_rows[[tm]] <- cbind(time = tm, manova_tests(sub$rho, dat$group),
        parts = paste(sub$types, collapse = "; "))
    }
    for (gm in c(1, 0.5)) {
      rw <- regularised_wald(dat$p, dat$group, gamma = gm)
      omnibus[[length(omnibus) + 1L]] <- data.frame(time = tm, strategy = "baseline_wald",
        covariance = paste0("gamma_", gm), estimand = "proportion",
        statistic = rw, df = d, p_chisq = stats::pchisq(rw, d, lower.tail = FALSE),
        note = "chi-square reference only")
    }

    status_of <- function(types) ifelse(types %in% dropped, "dropped", "kept")
    for (key in contrast_models) {
      fit <- models[[key]]
      if (is.null(fit)) next
      for (m in c("wald", "profile")) {
        r <- tryCatch(DeCovarT::contrast_composition_groups(fit, m, cores = cores), error = function(e) {
          log_progress(progress, "done", paste("contrast failed", tm, key, m), conditionMessage(e))
          NULL
        })
        if (!is.null(r)) {
          if (grepl("_sub", key)) r$estimand[r$estimand == "proportion"] <- "proportion_sub"
          contrasts[[length(contrasts) + 1L]] <- cbind(time = tm, model = key, r,
            part_status = status_of(r$cell_type))
        }
      }
    }
    w <- welch_contrasts(dat$p, dat$group)
    contrasts[[length(contrasts) + 1L]] <- cbind(time = tm, model = "baseline_welch", w,
      part_status = status_of(w$cell_type))
    saveRDS(models, file.path(out_dir, paste0("models_", tm, ".rds")))
    log_progress(progress, "done", paste("contrasts light", tm))
  }
  write_merged(do.call(rbind, omnibus), file.path(out_dir, "omnibus_light.csv"))
  write_merged(do.call(rbind, manova_rows), file.path(out_dir, "manova.csv"))
  write_merged(do.call(rbind, contrasts), file.path(out_dir, "contrasts_light.csv"))
  log_progress(progress, "done", "light all")
}

# Chi-bar-square test of a component at 0 or 1 (vignette 01-2, #sec-boundary).
# One row per face bulk and per boundary component. A small p-value rejects
# the boundary null; a large one is compatible with it.
if (stage == "boundary") {
  htseq <- read_bulk_htseq(file.path(root, "data", "raw",
    "GSE229386_AllHTSeqCountsWithGeneNames.txt.gz"))
  slots <- readRDS(file.path(dirs$tier_01, "scored_slots.rds"))
  rows <- list()
  for (tm in run_times) {
    dat <- load_time(tm)
    moments <- readRDS(file.path(dirs$plugin, paste0("moments_", tm, "_welch.rds")))
    sigma <- build_sigma(moments, "shrinkage", lambda = dat$fits[[1L]]$lambda)
    bulk <- bulk_symbol_counts(htseq, slots$shared, moments$genes)[moments$genes, names(dat$fits), drop = FALSE]
    for (sid in names(dat$fits)[dat$face]) {
      p <- dat$p[sid, ]
      boundary <- names(p)[p < 1e-6 | p > 1 - 1e-6]
      y <- as.matrix(bulk[, sid, drop = FALSE])
      for (type in boundary) {
        null_value <- stats::setNames(if (p[[type]] > 0.5) 1 else 0, type)
        log_progress(progress, "plan", paste("boundary", tm, sid, type), null_value)
        fit <- tryCatch(
          DeCovarT::lrt_single_cell(as.numeric(y), moments$mu, sigma, null_value = null_value),
          error = function(e) e
        )
        if (inherits(fit, "error")) {
          log_progress(progress, "done", paste("boundary failed", tm, sid, type), conditionMessage(fit))
          next
        }
        rows[[length(rows) + 1L]] <- data.frame(
          time = tm, sample_id = sid, arm = dat$fits[[sid]]$arm, cell_type = type,
          null_value = unname(null_value), estimate = unname(p[[type]]),
          statistic = fit$statistic, p_value = fit$p_value, calibration = fit$calibration,
          stringsAsFactors = FALSE
        )
        log_progress(progress, "done", paste("boundary", tm, sid, type), fit$p_value)
      }
    }
  }
  out <- do.call(rbind, rows)
  utils::write.csv(out, file.path(out_dir, "boundary_lrt.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  log_progress(progress, "done", "boundary all", nrow(out))
}

if (stage == "bootstrap") {
  omnibus <- list()
  contrasts <- list()
  for (tm in run_times) {
    dat <- load_time(tm)
    sub <- sub_for_time(tm, dat)$sub
    if (is.null(sub) || !all(vapply(sub$vcov_rho, is.matrix, logical(1)))) {
      log_progress(progress, "done", paste("bootstrap skipped", tm), "fewer than two parts present in every bulk")
      next
    }
    d <- ncol(sub$rho)
    draws <- list()
    for (cv in c("spherical", "spherical_group")) {
      log_progress(progress, "plan", paste("bootstrap omnibus", tm, cv), n_boot, cores)
      res <- DeCovarT::test_composition_groups(
        sub$rho, sub$vcov_rho, dat$group, covariance = cv, estimand = "proportion",
        calibration = "bootstrap", n_boot = n_boot, cores = cores, seed = seed,
        cell_types = sub$types
      )
      draws[[paste0("omnibus_", cv)]] <- res$boot
      omnibus[[length(omnibus) + 1L]] <- cbind(time = tm, strategy = "gaussian_sub",
        covariance = cv, res$table[, c("estimand", "statistic", "df", "p_chisq", "p_boot", "n_boot")],
        mc_se = sqrt(res$table$p_boot * (1 - res$table$p_boot) / max(res$table$n_boot, 1)))
      if (cv == "spherical_group") {
        # Regularised Wald baseline on the sub-composition proportions,
        # calibrated by the same null model.
        sims <- DeCovarT:::.simulate_groups(res$null, n_boot, seed + 1L)
        for (gm in c(1, 0.5)) {
          obs <- regularised_wald(sub$p, dat$group, gamma = gm)
          tb <- unlist(parallel::mclapply(sims, function(r) {
            pp <- t(apply(r, 1L, DeCovarT::isometric_logistic))
            regularised_wald(pp, dat$group, gamma = gm)
          }, mc.cores = cores))
          ok <- is.finite(tb)
          pb <- (1 + sum(tb[ok] >= obs)) / (sum(ok) + 1)
          omnibus[[length(omnibus) + 1L]] <- data.frame(time = tm, strategy = "baseline_wald_sub",
            covariance = paste0("gamma_", gm), estimand = "proportion", statistic = obs,
            df = d, p_chisq = stats::pchisq(obs, d, lower.tail = FALSE),
            p_boot = pb, n_boot = sum(ok), mc_se = sqrt(pb * (1 - pb) / max(sum(ok), 1)))
          draws[[paste0("wald_gamma_", gm)]] <- tb
        }
      }
      log_progress(progress, "done", paste("bootstrap omnibus", tm, cv))
    }
    fit <- DeCovarT::fit_composition_groups(sub$rho, sub$vcov_rho, dat$group,
      covariance = "spherical", cell_types = sub$types, seed = seed)
    cb <- DeCovarT::contrast_composition_groups(fit, "bootstrap", n_boot = n_boot,
      cores = cores, seed = seed)
    draws$contrast_spherical <- attr(cb, "draws")
    attr(cb, "draws") <- NULL
    cb$estimand <- "proportion_sub"
    contrasts[[length(contrasts) + 1L]] <- cbind(time = tm, model = "gaussian_sub|spherical|ilr", cb,
      part_status = "kept")
    saveRDS(draws, file.path(out_dir, paste0("boot_draws_", tm, ".rds")))
    log_progress(progress, "done", paste("bootstrap contrasts", tm))
  }
  write_merged(do.call(rbind, omnibus), file.path(out_dir, "omnibus_bootstrap.csv"))
  write_merged(do.call(rbind, contrasts), file.path(out_dir, "contrasts_bootstrap.csv"))
  log_progress(progress, "done", "bootstrap all")
}
writeLines(capture.output(sessionInfo()),
  file.path(out_dir, paste0("session_info_inference_", stage, ".txt")))
