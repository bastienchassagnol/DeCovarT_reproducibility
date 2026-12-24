# Rscript --no-save --no-restore scripts/07_02_stats_omission.R
#
# Reference omission at 96 h (chapter 7, #sec-sens-misspec): the six 96 h
# Suppinger bulks deconvolved with the full Suppinger reference, with four
# reduced references (scripts/07_02_setup_omission_references.R) and with
# the full atlas reference ps2024_spillover_wg. Reads the fit stores of
# scripts/04_01_stats_deconvolution.R. Two panel arms for the reduced
# references (column `panel`): "re-selected" (Welch gate rerun on the
# reduced reference) and "fixed" (supp96_minus_<tag>_fixed, the 5,893-gene
# panel of the full reference); the full reference is panel "full". A
# reference whose fits are missing is skipped with a warning.
#
# Methods: nine comparators, DeCovarT shrinkage (free scales; lambda from
# 0.375 to 1 by the profile likelihood summed over the bulks of an arm, per
# reference) and DeCovarT diagonal (lambda = 1, build_sigma()).
# DICEPro's unknown component: with a reduced reference it stands for the
# removed types (split over them in proportion to their true fractions when
# more than one is removed, an oracle split that favours DICEPro); with a
# full reference it is dropped and the rest renormalised. Its lower bound is
# then 0.
#
# Error (standard-Wnt bulks, truth = scored-cell fractions of the 96 h
# slot, C = 5 types for every scenario): RMSE, its lower bound for the
# removed set and the avoidable RMSE sqrt(RMSE^2 - LB^2); Aitchison
# distance (zeros at 1e-4). Spill-over of each removal step (all six bulks,
# each against itself under the previous reference): A_kj, A0_kj, E_kj
# (R/07_02_stats_omission.R). Uncertainty: percentile bootstrap over the
# bulks of an arm (2,000 draws); with three bulks it takes ten distinct
# values, so the intervals are coarse.
# Distances between types: Mahalanobis (pooled pair covariance) and
# Gaussian W2 from the full 96 h moments, shrinkage lambda = 0.5 (the level
# chosen at 96 h) and diagonal.
# Atlas flows, per method and bulk: mapping only (atlas class -> the
# Suppinger type of the same name, else "Suppinger type of another time" or
# "Absent from gastruloids") and a Kantorovich coupling of the Suppinger
# estimate (5 types) with the atlas estimate (15 classes), cost 0 along the
# mapping and 1 - correlation of the mean log1p profiles on shared genes
# otherwise. The coupling is a model of where mass goes, not a measurement.
#
# Outputs, output/sensitivity/omission/: estimates.csv, lambda_choice.csv,
# metrics.csv, metrics_boot.csv, type_errors.csv, spill.csv, spill_boot.csv,
# type_distances.csv, atlas_flows.csv, atlas_cost.csv.

root <- here::here()
suppressPackageStartupMessages(library(Matrix))
source(file.path(root, "R", "02_00_utils.R"))
source(file.path(root, "R", "03_01_stats_covariance_estimation.R"))
source(file.path(root, "R", "04_01_stats_deconvolution.R"))
source(file.path(root, "R", "07_02_stats_omission.R"))

tm <- "96h"
out_dir <- file.path(root, "output", "sensitivity", "omission")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
seed <- 20261211L
n_boot <- 2000L
lambda_grid <- c(0.375, 0.5, 0.625, 0.75, 0.9, 1)
sdf <- "Somite differentiation front"
ect <- "Ectopic pluripotency"
gut <- "Gut"
caudal <- "Caudal mesoderm"
reduced <- paste0("supp96_minus_", c("sdf", "sdf_ect", "sdf_ect_gut", "caudal"))
labels <- c("- SDF", "- SDF, ect. pluri.", "- SDF, ect. pluri., gut", "- caudal mesoderm")
scenarios <- data.frame(
  reference = c("suppinger", reduced, paste0(reduced, "_fixed")),
  scenario = c("Full", labels, labels),
  panel = rep(c("full", "re-selected", "fixed"), c(1L, 4L, 4L)),
  stringsAsFactors = FALSE
)
removed_sets <- list(sdf, c(sdf, ect), c(sdf, ect, gut), caudal)
removed_of <- c(list(character()), removed_sets, removed_sets)
names(removed_of) <- scenarios$reference
steps <- do.call(rbind, lapply(c("re-selected", "fixed"), function(pn) {
  to <- if (pn == "fixed") paste0(reduced, "_fixed") else reduced
  data.frame(
    step = c("SDF", "Ectopic pluripotency", "Gut", "Caudal mesoderm"),
    panel = pn,
    from = c("suppinger", to[1:2], "suppinger"),
    to = to,
    removed = c(sdf, ect, gut, caudal),
    stringsAsFactors = FALSE
  )
}))
atlas_ref <- "ps2024_spillover_wg"
comparator_label <- c(dwls = "DWLS", bayesprism = "BayesPrism", rnasieve = "RNA-Sieve",
  demixsc_wnnls = "DeMixSC wNNLS", mead = "MEAD", redeconv = "ReDeconv",
  cibersort = "CIBERSORT", dicepro = "DICEPro (K + 1)", lsei = "LSEI")
arm_of <- function(s) ifelse(grepl("_CTL_", s), "standard", "early")

observed <- observed_scored_fractions(file.path(reference_dirs("suppinger", root)$tier_01,
  "cell_counts.csv"))
observed <- observed[observed$time == tm, ]
truth <- stats::setNames(observed$observed, observed$cell_type)
types <- names(truth)

# ---- Estimates of one reference: comparators and the two DeCovarT levels ----
read_reference <- function(ref) {
  fits <- file.path(reference_dirs(ref, root)$deconvolution, "fits")
  comp <- read_fit_store(fits, "comparators", "estimates")
  comp <- comp[comp$time == tm & comp$gene_set == "welch" &
    comp$comparator %in% names(comparator_label), , drop = FALSE]
  comp$method <- unname(comparator_label[comp$comparator])
  shr <- read_fit_store(fits, "shrinkage", "estimates")
  diag_ <- read_fit_store(fits, "shrinkage", "diagnostics")
  cols <- c("method", "sample_id", "cell_type", "proportion")
  if (is.null(diag_)) {
    warning("No DeCovarT fits yet for ", ref, "; comparators only.")
    comp$reference <- ref
    comp$arm <- arm_of(comp$sample_id)
    return(list(estimates = comp[c(cols, "reference", "arm")], lambda = NULL))
  }
  keep <- function(d) d[d$time == tm & d$gene_set == "welch" & d$family == "shrinkage", , drop = FALSE]
  shr <- keep(shr)
  diag_ <- keep(diag_)
  diag_$arm <- arm_of(diag_$sample_id)
  pick <- diag_[diag_$tuning %in% lambda_grid, , drop = FALSE]
  sums <- stats::aggregate(profile ~ arm + tuning, pick, sum)
  sums$n <- stats::aggregate(profile ~ arm + tuning, pick, length)$profile
  sums <- sums[sums$n == 3L, , drop = FALSE]
  chosen <- do.call(rbind, lapply(split(sums, sums$arm), function(d) d[which.max(d$profile), ]))
  chosen$reference <- ref
  shr$arm <- arm_of(shr$sample_id)
  lam <- stats::setNames(chosen$tuning, chosen$arm)
  sel <- shr[abs(shr$tuning - lam[shr$arm]) < 1e-9, , drop = FALSE]
  sel$method <- "DeCovarT shrinkage"
  dia <- shr[abs(shr$tuning - 1) < 1e-9, , drop = FALSE]
  dia$method <- "DeCovarT diagonal"
  est <- rbind(comp[cols], sel[cols], dia[cols])
  est$reference <- ref
  est$arm <- arm_of(est$sample_id)
  list(estimates = est, lambda = chosen)
}
refs <- c(scenarios$reference, atlas_ref)
read <- lapply(refs, function(r) {
  if (!dir.exists(file.path(reference_dirs(r, root)$deconvolution, "fits"))) {
    warning("No fits for ", r, "; skipped.")
    return(NULL)
  }
  read_reference(r)
})
names(read) <- refs
read <- Filter(Negate(is.null), read)
estimates <- do.call(rbind, lapply(read, `[[`, "estimates"))
lambda_choice <- do.call(rbind, lapply(read, `[[`, "lambda"))
write_out <- function(x, name) {
  utils::write.csv(x, file.path(out_dir, name), row.names = FALSE, fileEncoding = "UTF-8")
}
write_out(estimates, "estimates.csv")
write_out(lambda_choice, "lambda_choice.csv")
done <- intersect(scenarios$reference, names(read))
message("References read: ", paste(names(read), collapse = ", "))

# One bulk's estimate under one reference, as a named vector (NA if failed).
estimate_of <- function(ref, method, s, unknown = c("keep", "drop")) {
  d <- estimates[estimates$reference == ref & estimates$method == method &
    estimates$sample_id == s, , drop = FALSE]
  if (!nrow(d) || anyNA(d$proportion)) return(NULL)
  # Solver residues below zero (about -1e-18) are set to zero.
  v <- stats::setNames(pmax(d$proportion, 0), d$cell_type)
  if (match.arg(unknown) == "drop" && "Unknown" %in% names(v)) {
    v <- v[names(v) != "Unknown"]
  }
  v / sum(v)
}

boot_summary <- function(x, B = n_boot) {
  x <- x[is.finite(x)]
  if (length(x) < 2L) return(NULL)
  m <- replicate(B, mean(sample(x, replace = TRUE)))
  w <- c(0.5, 0.9, 0.95)
  data.frame(mean = mean(x), n = length(x), .width = w,
    lower = stats::quantile(m, (1 - w) / 2, names = FALSE),
    upper = stats::quantile(m, (1 + w) / 2, names = FALSE))
}

# ---- Error against the truth (standard-Wnt bulks) ----
set.seed(seed)
ctl <- sort(unique(estimates$sample_id[estimates$arm == "standard"]))
methods <- unique(estimates$method)
grid <- expand.grid(reference = done, method = methods, sample_id = ctl, stringsAsFactors = FALSE)
scored <- lapply(seq_len(nrow(grid)), function(i) {
  g <- grid[i, ]
  removed <- removed_of[[g$reference]]
  v <- estimate_of(g$reference, g$method, g$sample_id)
  if (is.null(v)) return(NULL)
  unknown <- if ("Unknown" %in% names(v)) v[["Unknown"]] else 0
  est <- stats::setNames(numeric(length(types)), types)
  hit <- intersect(names(v), types)
  est[hit] <- v[hit]
  dicepro <- "Unknown" %in% names(v)
  if (dicepro && length(removed)) {
    est[removed] <- unknown * truth[removed] / sum(truth[removed])
  }
  est <- est / sum(est)
  err <- est - truth
  rmse <- sqrt(mean(err^2))
  lb <- if (dicepro) 0 else rmse_bound(truth, removed)
  stopifnot(lb <= rmse + 1e-9)
  list(
    metrics = data.frame(g, removed = paste(removed, collapse = "; "),
      removed_mass = sum(truth[removed]), unknown_mass = unknown, rmse = rmse,
      lower_bound = lb, avoidable = sqrt(max(rmse^2 - lb^2, 0)),
      aitchison = aitchison_distance(est, truth), stringsAsFactors = FALSE),
    types = data.frame(g, cell_type = types, truth = unname(truth), estimate = unname(est),
      error = unname(err), removed = types %in% removed, stringsAsFactors = FALSE)
  )
})
scored <- Filter(Negate(is.null), scored)
metrics <- do.call(rbind, lapply(scored, `[[`, "metrics"))
metrics$scenario <- scenarios$scenario[match(metrics$reference, scenarios$reference)]
metrics$panel <- scenarios$panel[match(metrics$reference, scenarios$reference)]
type_errors <- do.call(rbind, lapply(scored, `[[`, "types"))
type_errors$scenario <- scenarios$scenario[match(type_errors$reference, scenarios$reference)]
type_errors$panel <- scenarios$panel[match(type_errors$reference, scenarios$reference)]
write_out(metrics, "metrics.csv")
write_out(type_errors, "type_errors.csv")
metrics_boot <- do.call(rbind, lapply(split(metrics, list(metrics$reference, metrics$method), drop = TRUE),
  function(d) {
    do.call(rbind, lapply(c("rmse", "avoidable", "aitchison"), function(v) {
      b <- boot_summary(d[[v]])
      if (is.null(b)) return(NULL)
      data.frame(reference = d$reference[1], scenario = d$scenario[1], panel = d$panel[1],
        method = d$method[1], removed_mass = d$removed_mass[1], lower_bound = mean(d$lower_bound), metric = v, b)
    }))
  }))
write_out(metrics_boot, "metrics_boot.csv")

# ---- Spill-over of each removal step (all bulks) ----
all_samples <- sort(unique(estimates$sample_id))
spill <- do.call(rbind, lapply(seq_len(nrow(steps)), function(k) {
  st <- steps[k, ]
  if (!all(c(st$from, st$to) %in% names(read))) return(NULL)
  do.call(rbind, lapply(methods, function(m) {
    do.call(rbind, lapply(all_samples, function(s) {
      old <- estimate_of(st$from, m, s)
      new <- estimate_of(st$to, m, s)
      if (is.null(old) || is.null(new)) return(NULL)
      # A divides by the removed type's old mass: below 1 % it is unstable
      # (up to 26 for a type estimated at 0.9 %), so it is left undefined.
      out <- spill_step(old, new, st$removed, min_mass = 0.01)
      stopifnot(all(is.na(out$A0)) || abs(sum(out$A0) - 1) < 1e-8,
        all(is.na(out$A)) || abs(sum(out$A) - 1) < 1e-6)
      data.frame(step = st$step, panel = st$panel, method = m, sample_id = s, arm = arm_of(s), out,
        stringsAsFactors = FALSE)
    }))
  }))
}))
write_out(spill, "spill.csv")
spill_boot <- if (!is.null(spill)) {
  do.call(rbind, lapply(split(spill, list(spill$step, spill$panel, spill$method, spill$arm,
    spill$cell_type), drop = TRUE), function(d) {
    do.call(rbind, lapply(c("A", "E", "delta"), function(v) {
      b <- boot_summary(d[[v]])
      if (is.null(b)) return(NULL)
      data.frame(step = d$step[1], panel = d$panel[1], method = d$method[1], arm = d$arm[1],
        cell_type = d$cell_type[1], quantity = v, b)
    }))
  }))
}
write_out(spill_boot, "spill_boot.csv")

# ---- Distances between the 96 h types (cached: dense G x G algebra) ----
dist_path <- file.path(out_dir, "type_distances.csv")
if (!file.exists(dist_path)) {
  moments <- readRDS(file.path(reference_dirs("suppinger", root)$plugin, "moments_96h_welch.rds"))
  sig <- build_sigma(moments, "shrinkage", lambda = 0.5)
  pairs <- utils::combn(moments$types, 2L)
  distances <- do.call(rbind, lapply(seq_len(ncol(pairs)), function(p) {
    k <- pairs[1L, p]
    j <- pairs[2L, p]
    full <- type_distances(moments$mu[, k], moments$mu[, j], sig[, , k], sig[, , j])
    diag_ <- type_distances(moments$mu[, k], moments$mu[, j], diag(sig[, , k]), diag(sig[, , j]))
    message("Distances ", k, " / ", j, " done")
    data.frame(type_1 = k, type_2 = j, covariance = c("shrinkage (lambda 0.5)", "diagonal"),
      mahalanobis = c(full[["mahalanobis"]], diag_[["mahalanobis"]]),
      w2 = c(full[["w2"]], diag_[["w2"]]), stringsAsFactors = FALSE)
  }))
  write_out(distances, "type_distances.csv")
}

# ---- Atlas flows: mapping only and Kantorovich coupling ----
if (atlas_ref %in% names(read)) {
  dict <- utils::read.csv(file.path(root, "data", "dictionaries", "suppinger_celltype_colours.csv"),
    stringsAsFactors = FALSE, fileEncoding = "UTF-8")$celltypeannotation
  m_s <- readRDS(file.path(reference_dirs("suppinger", root)$plugin, "moments_96h_welch.rds"))
  m_a <- readRDS(file.path(reference_dirs(atlas_ref, root)$plugin, "moments_96h_welch.rds"))
  shared <- intersect(m_s$genes, m_a$genes)
  cost <- 1 - stats::cor(log1p(m_s$mu[shared, , drop = FALSE]), log1p(m_a$mu[shared, , drop = FALSE]))
  cost[outer(rownames(cost), colnames(cost), `==`)] <- 0
  cost <- pmax(cost, 0)
  write_out(data.frame(cell_type = rep(rownames(cost), ncol(cost)),
    atlas_class = rep(colnames(cost), each = nrow(cost)), cost = as.vector(cost),
    shared_genes = length(shared)), "atlas_cost.csv")
  target <- ifelse(colnames(cost) %in% types, colnames(cost),
    ifelse(colnames(cost) %in% dict, "Suppinger type of another time", "Absent from gastruloids"))
  names(target) <- colnames(cost)
  flows <- do.call(rbind, lapply(methods, function(m) {
    do.call(rbind, lapply(all_samples, function(s) {
      a <- estimate_of("suppinger", m, s, unknown = "drop")
      b <- estimate_of(atlas_ref, m, s, unknown = "drop")
      if (is.null(a) || is.null(b)) return(NULL)
      a <- a[rownames(cost)]
      b <- b[colnames(cost)]
      if (anyNA(a) || anyNA(b)) return(NULL)
      P <- sinkhorn_kantorovich(unname(a), unname(b), cost)
      stopifnot(max(abs(rowSums(P) - a)) < 1e-9, max(abs(colSums(P) - b)) < 1e-9)
      rbind(
        data.frame(route = "mapping", from = names(b), to = unname(target[names(b)]),
          mass = unname(b), stringsAsFactors = FALSE),
        data.frame(route = "transport", from = rep(colnames(P), each = nrow(P)),
          to = rep(rownames(P), ncol(P)), mass = as.vector(P), stringsAsFactors = FALSE)
      ) |> transform(method = m, sample_id = s, arm = arm_of(s),
        transport_cost = attr(P, "cost"))
    }))
  }))
  write_out(flows, "atlas_flows.csv")
}
message("Rows: metrics ", nrow(metrics), ", spill ", NROW(spill), ", flows ",
  if (exists("flows")) nrow(flows) else 0L)
