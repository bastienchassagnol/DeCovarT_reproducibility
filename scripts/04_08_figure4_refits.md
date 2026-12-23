# Figure 4: what to refit on the MMG cluster

Panels j and k of Figure 4 and panel b of the SI gastruloid figure must follow
the model and the methods described in the paper. This file lists the runs, in
order. Written on 23 December 2026.

| Change | Script | Panels |
| --- | --- | --- |
| `RNA-Sieve` without cell trimming and without gene filter (was 2% and 0.2) | `04_01_stats_deconvolution.R` | 4j, omission benchmark |
| `lsei` at all times, WLS and GLS added (covariance frozen at the `lsei` estimate; GLS uses the lambda that DeCovarT selected for the arm) | `04_01_stats_deconvolution.R` | 4j |
| "Diagonal likelihood" (DeCovarT at lambda = 1) named as in the simulation | `04_06_stats_pijuan_summary.R` | 4j |
| Arm comparison with one between-bulk variance per arm (`spherical_group`; was one common variance) | `04_07_stats_reference_ilr.R` | 4k, SI panel b |

DeCovarT itself is not refitted: its sweep and its lambda do not change.

Every command starts from the root of `DeCovarT_reproducibility`, with the
`DeCovarT` repository beside it.

## 1. Preparation

Commit and push both repositories from the laptop first (nothing is committed
yet). Then, on the cluster:

```bash
(cd ../DeCovarT && git pull) && git pull
dvc pull data/raw/GSE229386_AllHTSeqCountsWithGeneNames.txt.gz.dvc \
  output/feature_selection/tier_01/scored_slots.rds.dvc
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
day=$(date +%F)
renv_lib=$(Rscript --no-save --no-restore -e 'writeLines(.libPaths()[1])' 2>/dev/null | grep '^/' | tail -n 1)
R CMD INSTALL --no-docs --no-multiarch --library="$renv_lib" ../DeCovarT
```

Keep this shell open: `day` and `renv_lib` are used below.

## 2. Check the stored fits

The tables are rebuilt from the fit stores (`fits/<time>/*.rds`), which are not
in Git. A method missing from a store would disappear from the tables. This
check compares the stores with the tables in Git:

```bash
Rscript --no-save --no-restore - <<'EOF'
root <- here::here()
source(file.path(root, "R", "02_00_utils.R"))
refs <- c("suppinger", "ps2024_knowledge_wg", "ps2024_spillover_wg")
out <- do.call(rbind, lapply(refs, function(ref) {
  d <- reference_dirs(ref, root)
  known <- read.csv(file.path(d$deconvolution, "comparator_status.csv"))
  known <- known[known$gene_set == "welch" & known$status == "ok", ]
  do.call(rbind, lapply(c("48h", "72h", "96h"), function(tm) {
    fits <- file.path(d$deconvolution, "fits", tm)
    store <- file.path(fits, "comparators.rds")
    sweep <- file.path(fits, "shrinkage.rds")
    stored <- if (file.exists(store)) {
      s <- readRDS(store)$status
      s$comparator[s$gene_set == "welch" & s$status == "ok"]
    }
    data.frame(
      reference = ref, time = tm,
      slots = file.exists(file.path(d$tier_01, "scored_slots.rds")),
      moments = file.exists(file.path(d$plugin, paste0("moments_", tm, "_welch.rds"))),
      sweep = file.exists(sweep),
      missing = paste(setdiff(known$comparator[known$time == tm], stored), collapse = ", ")
    )
  }))
}))
print(out, row.names = FALSE)
cat(if (all(out$slots, out$moments, out$sweep) && all(out$missing == "")) "READY\n" else "NOT READY\n")
EOF
```

- `READY`: go to step 3.
- `moments` is `FALSE`:
  `Rscript --no-save --no-restore scripts/03_05_stats_plugin_covariance.R reference=<reference>`.
- `sweep` is `FALSE`, or `missing` is not empty: the store is on another
  machine. Copy its `fits/` folders here. Without them, run
  `scripts/04_07_run_reference_misspecification.sh` (about 20 h on 88 cores and
  250 GB) instead of steps 3 to 6.

## 3. Set the old `RNA-Sieve` fits aside

The script skips a fit that is already stored. This removes `RNA-Sieve` from
each store and keeps a copy of the store beside it:

```bash
Rscript --no-save --no-restore - <<'EOF'
stores <- Sys.glob(c(
  "output/deconvolution/fits/*/comparators.rds",
  "output/references/*/deconvolution/fits/*/comparators.rds"
))
for (path in stores) {
  copy <- sub("comparators.rds$", "before_2026-12-23_comparators.rds", path)
  stopifnot(file.exists(copy) || file.copy(path, copy))
  store <- readRDS(path)
  store <- lapply(store, function(d) d[d$comparator != "rnasieve", , drop = FALSE])
  saveRDS(store, path)
  message(path, ": ", nrow(store$status), " fits kept")
}
EOF
```

## 4. Methods of panel j

One reference at a time. `RNA-Sieve` took 13 s to 7 min per time point in the last
run; WLS and GLS need the memory of two covariance arrays (about 8 GB for
5,575 genes and 15 classes).

```bash
for ref in suppinger ps2024_knowledge_wg ps2024_spillover_wg; do
  Rscript --no-save --no-restore scripts/04_01_stats_deconvolution.R \
    reference=$ref gene_sets=welch \
    stages=comparators,tables comparators=rnasieve,lsei,wls,gls \
    > logs/04_08_methods_${ref}_${day}.log 2>&1
done
grep -h "^Comparator" logs/04_08_methods_*_${day}.log
```

Expected: 36 lines, all with `ok`.

The six other atlas references appear only in the tables of chapter 4 of the
book, not in the paper. To keep `RNA-Sieve` the same there too, run the same
loop on `ps2019_knowledge ps2019_spillover ps2024_knowledge ps2024_spillover
ps2024_knowledge_fixed ps2024_spillover_fixed`.

Then the error tables:

```bash
Rscript --no-save --no-restore scripts/04_06_stats_pijuan_summary.R
Rscript --no-save --no-restore scripts/04_07_stats_reference_misspecification.R
Rscript --no-save --no-restore scripts/04_07_vis_reference_misspecification.R
```

## 5. Omission benchmark (`RNA-Sieve` only)

About 10 min in total for `RNA-Sieve`, plus the tables and figures.

```bash
for t in sdf sdf_ect sdf_ect_gut caudal; do
  for ref in supp96_minus_${t} supp96_minus_${t}_fixed; do
    Rscript --no-save --no-restore scripts/04_01_stats_deconvolution.R \
      reference=$ref times=96h gene_sets=welch stages=comparators,tables comparators=rnasieve \
      > logs/04_08_omission_${ref}_${day}.log 2>&1
  done
done
Rscript --no-save --no-restore scripts/07_02_stats_omission.R
Rscript --no-save --no-restore scripts/07_02_vis_omission.R
```

## 6. Arm comparison (panel k and SI panel b)

Last run: 1 h for `suppinger`, 1 h 15 for `ps2024_knowledge_wg`, 5 h 45 for
`ps2024_spillover_wg`. The three can run together.

```bash
for ref in suppinger ps2024_knowledge_wg ps2024_spillover_wg; do
  setsid nohup Rscript --no-save --no-restore \
    scripts/04_07_stats_reference_ilr.R reference=$ref cores=6 \
    > logs/04_08_arms_${ref}_${day}.log 2>&1 < /dev/null &
done
```

When they have finished, every stored fit must say `spherical_group`:

```bash
Rscript --no-save --no-restore - <<'EOF'
files <- Sys.glob("output/early_wnt_inference/references/*/groups_*.rds")
for (f in files) {
  g <- readRDS(f)
  cat(f, g$gaussian$covariance, g$hybrid$covariance,
    "| SD control, early pulse:", signif(g$hybrid$sd[, 1], 3), "\n")
}
EOF
```

An SD of 6.1e-06 is the lower bound of the optimiser: the variance of that arm
is estimated at zero.

## 7. Figures

```bash
(cd ../DeCovarT && R_LIBS="$renv_lib" Rscript --no-save --no-restore \
  article/scripts/fig04_suppinger.R)
(cd ../DeCovarT/article/scripts &&
  for f in fig04_suppinger figS_gastruloid_appendix; do
    latexmk -lualatex -outdir=../figs $f.tex && latexmk -c -outdir=../figs $f.tex &&
    pdftocairo -svg ../figs/$f.pdf ../figs/$f.svg
  done)
```

Panel j now has four more rows. If the labels touch, tell me and I will change
the height of its slot.

## 8. What to bring back

Commit and push these paths. They are all in Git already, except the logs:

- `output/deconvolution/*.csv`
- `output/references/*/deconvolution/*.csv` and
  `output/references/pijuan_sala/*.csv`
- `output/early_wnt_inference/references/`
- `output/sensitivity/omission/`
- `../DeCovarT/article/figs/`

I then update the numbers of the text that depend on them, and remove the
`[CHECK]` markers.
