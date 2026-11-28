# Rscript --no-save --no-restore scripts/02_08_stats_composition_coda.R
#
# Bayesian compositional comparison of the Suppinger gastruloids with the
# extended atlas (ps2024), per matched slot (48 h | E6.5-E6.75,
# 72 h | E7.0-E7.5, 96 h | E8.0-E8.5), on true cluster counts (not
# deconvolution output):
#   scCODA   (pertpy) per slot, two class sets:
#              matched  classes present in both references after the
#                       aggregation and renaming of the map
#              all      every class of either reference (pluripotency
#                       states, blood, extra-embryonic, ...); a class absent
#                       from one reference enters as zeros
# Artefact classes (Cd63+, Zscan4+) are left out, as in the scored slots.
#
# Replicates. Neither resource has biological replicates: every sample pools
# many gastruloids or embryos (see the callout in docs/01-data.qmd). The
# cells of each reference and slot are split at random into n_pseudo = 5
# pseudo-replicates of equal size. This is a technical device only: the
# spread between pseudo-replicates is multinomial sampling noise, so the
# credible intervals understate the biological uncertainty
# (Confidence_intervals_compositonal_data.md, pseudo-replicate warning).
#
# I/O: sample-level AnnData written with anndataR::write_h5ad(), read by
# scripts/python/run_coda.py (uv run --script; no reticulate).
#
# Outputs, output/references/pijuan_sala/coda/:
#   <model>_<set>_<slot>.h5ad and _effects.csv, _intercepts.csv,
#   _diagnostics.csv, _sampling.csv; coda_inputs.csv (pseudo-replicate
#   counts)

root <- here::here()
source(file.path(root, "R", "02_07_stats_pijuan_reference.R"))
source(file.path(root, "R", "02_07_vis_pijuan_reference.R"))
dict_dir <- file.path(root, "data", "dictionaries")
shared_dir <- file.path(root, "output", "references", "pijuan_sala")
out_dir <- file.path(shared_dir, "coda")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
n_pseudo <- 5L
seed <- 20261129L
pal <- pijuan_colours(dict_dir)

comp <- utils::read.csv(
  file.path(shared_dir, "compositions_all_times.csv"),
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8",
  na.strings = c("", "NA")
)
comp <- comp[pal$lineages[comp$class] != "Artefact", ]
comp$slot <- ifelse(
  comp$dataset == "Suppinger",
  ifelse(comp$time %in% c("48 h", "72 h", "96 h"), sub(" h$", "h", comp$time), NA),
  stage_to_time(comp$time)
)
comp <- comp[!is.na(comp$slot) & comp$dataset %in% c("Suppinger", "ps2024"), ]
comp$reference <- ifelse(comp$dataset == "Suppinger", "Suppinger", "ps2024")
counts <- stats::aggregate(cells ~ reference + slot + class, comp, sum)

# Random split of the cells of one reference x slot into n_pseudo groups of
# (almost) equal size: a multivariate hypergeometric draw per group.
pseudo <- function(d, s) {
  cells <- rep(d$class, d$cells)
  grp <- withr::with_seed(s, sample(rep_len(seq_len(n_pseudo), length(cells))))
  tab <- table(factor(grp, seq_len(n_pseudo)), factor(cells, d$class))
  out <- as.data.frame(tab, stringsAsFactors = FALSE)
  names(out) <- c("pseudo", "class", "cells")
  out$reference <- d$reference[1L]
  out$slot <- d$slot[1L]
  out
}
reps <- do.call(
  rbind,
  lapply(
    split(counts, interaction(counts$reference, counts$slot, drop = TRUE)),
    function(d) pseudo(d, seed + match(d$slot[1L], c("48h", "72h", "96h")))
  )
)
reps$sample <- paste(reps$reference, reps$slot, reps$pseudo, sep = "_")
utils::write.csv(
  reps,
  file.path(out_dir, "coda_inputs.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# anndataR (rhdf5) stores strings as ASCII, so "Naïve" would not decode in
# Python: classes travel under an ASCII key and are mapped back in 02_08_vis.
ascii_key <- function(x) gsub("\u00ef", "i", x)
stopifnot(!anyDuplicated(ascii_key(unique(reps$class))), all(grepl("^[ -~]*$", ascii_key(unique(reps$class)))))
write_input <- function(d, path) {
  d$class <- ascii_key(d$class)
  w <- stats::xtabs(cells ~ sample + class, d)
  classes <- colnames(w)
  ref <- d$reference[match(rownames(w), d$sample)]
  ad <- anndataR::AnnData(
    X = matrix(as.numeric(w), nrow(w), dimnames = dimnames(w)),
    obs = data.frame(
      sample = rownames(w),
      reference = ref,
      baseline = "Suppinger",
      row.names = rownames(w)
    ),
    var = data.frame(
      class = classes,
      lineage = as.character(pal$lineages[match(classes, ascii_key(names(pal$lineages)))]),
      row.names = classes
    )
  )
  anndataR::write_h5ad(ad, path, mode = "w")
}
run_py <- function(model, h5ad, prefix) {
  status <- system2(
    "uv",
    c(
      "run",
      "--script",
      file.path(root, "scripts", "python", "run_coda.py"),
      model,
      h5ad,
      prefix,
      seed
    )
  )
  if (!identical(status, 0L)) {
    stop("run_coda.py ", model, " failed on ", h5ad, ".")
  }
}

for (sl in c("48h", "72h", "96h")) {
  d <- reps[reps$slot == sl, ]
  present <- tapply(d$cells, list(d$class, d$reference), sum)
  present[is.na(present)] <- 0
  sets <- list(
    matched = rownames(present)[rowSums(present > 0) == 2L],
    all = rownames(present)[rowSums(present) > 0]
  )
  for (set in names(sets)) {
    if (length(sets[[set]]) < 2L) {
      # A composition of one class has nothing to compare.
      message("scCODA ", set, " ", sl, ": one class only, skipped")
      next
    }
    dd <- d[d$class %in% sets[[set]], ]
    h5 <- file.path(out_dir, paste0("input_", set, "_", sl, ".h5ad"))
    write_input(dd, h5)
    message("scCODA ", set, " ", sl, ": ", length(sets[[set]]), " classes")
    run_py("sccoda", h5, file.path(out_dir, paste0("sccoda_", set, "_", sl)))
  }
}
message("Done.")
