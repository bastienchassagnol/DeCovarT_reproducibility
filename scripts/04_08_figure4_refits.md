# Figure 4: the refits of December 2026

Panels j and k of Figure 4 and panel b of the SI gastruloid figure follow the
model and the methods described in the paper since these runs (23 and 24
December 2026, 88 threads, 250 GB). This file says what was refitted, why, and
how to run it again.

| Refit | Reason | Panels |
| --- | --- | --- |
| `RNA-Sieve` | no cell trimming and no gene filter (were 2% and 0.2) | 4j, omission benchmark |
| `BayesPrism` | its shares of the RNA are converted to proportions of the cells; credible intervals from its last Gibbs draws | 4j, omission benchmark |
| `lsei`, WLS, GLS | new at every time; bulk and signatures on the same scale (shares of the RNA, then proportions). WLS and GLS use the covariance at the `lsei` estimate, with the shrinkage intensity that DeCovarT selected for the arm | 4j; `lsei` also in the omission benchmark |
| `DeCovarT`, every atlas class | (1) 20 of the 144 fits (9 at 72 h, 11 at 96 h) had stopped at the former limit of 100 iterations, below the maximum of the likelihood; the limit is now 1,000. (2) The likelihood has several maxima with this reference: every fit was restarted from the estimates at the other intensities of its bulk sample, which improved 65 of the 144 fits, by up to 747 nats. (3) Four other starts at the selected intensity (equal proportions, WLS, `RNA-Sieve`, `DeMixSC`) improved 4 of the 18 fits | 4j, 4k |
| GLS, every atlas class | its covariance uses the intensity that `DeCovarT` selects; after the restarts both arms select 0.625, 0.5 and 0.625 at 48, 72 and 96 h (before: 0.5, 0.25 and 0.5 for the control; 0.625, 0.375 and 0.625 for the early pulse) | 4j |
| Arm comparison of the figures (`04_07`) | one between-batch variance per arm (`spherical_group`; was one common variance). At 48 h the script had read the covariance family "ratio" instead of "shrinkage" for one control batch: fixed, the control is now pure epiblast in the three batches | 4k, SI panel b |
| Arm comparison of the text (`05_07`, new) | the fixed Gauss-Hermite nodes of `05_04` missed part of the integral; the new script keeps every cell type and checks the integral at each fit to 0.05 nat | abstract, Results, SI table of the arms |
| Nested panels (deviance share of at least 1% and 5%) | `DeCovarT` and nine other methods were still stored with the panels of November (151, 864 and 2,856 genes; 17, 140 and 635) instead of the final ones (150, 978 and 2,991; 17, 148 and 685) | SI table of the gene selection |
| `DeCovarT`, reduced references (96 h) | two more intensities, 0.75 and 0.9, because 0.625, the end of the former grid, was selected; then the same restarts | SI Appendix E3 |

- MEAD is no longer drawn: it needs several reference donors, and its stored
  fits had split the cells of one pool into pseudo-individuals. The rows remain
  in the tables under the name "MEAD (pseudo-individuals)".
- The other `DeCovarT` fits had converged and were kept. With the gastruloid
  reference and with the matched atlas classes, none of the starts above
  raises the likelihood by more than 0.001 at the selected intensity.
- The six other atlas references appear in chapter 4 of the book only.

## Run

From the root of this repository, with the `DeCovarT` repository beside it, the
packages of `renv.lock` installed, and Inkscape on the `PATH` for the PDF
figures:

```bash
dvc pull data/raw/GSE229386_AllHTSeqCountsWithGeneNames.txt.gz.dvc \
  output/feature_selection/tier_01/scored_slots.rds.dvc
setsid nohup bash scripts/04_08_run_figure4_refits.sh \
  > logs/04_08_run_$(date +%F).log 2>&1 < /dev/null &
```

A fit that is already stored is skipped. To refit a method, remove it from the
stores (`fits/<time>/comparators.rds`) first. The stores as they were before
these runs are kept beside them, as `before_2026-12-23_comparators.rds`:

```bash
Rscript --no-save --no-restore - <<'EOF'
refit <- c("rnasieve", "bayesprism", "lsei", "wls", "gls")
for (path in Sys.glob(c(
  "output/deconvolution/fits/*/comparators.rds",
  "output/references/*/deconvolution/fits/*/comparators.rds"
))) {
  store <- readRDS(path)
  saveRDS(lapply(store, function(d) d[!d$comparator %in% refit, ]), path)
}
EOF
```

The `DeCovarT` fits were run again with these commands, on the every-class
atlas as an example. A stored fit is replaced only by one of higher likelihood
(`stages=restarts`) or when its panel has changed (`stages=sweep`):

```bash
fit="Rscript scripts/04_01_stats_deconvolution.R reference=ps2024_spillover_wg \
  gene_sets=welch families=shrinkage"
# the 20 fits that had stopped early, removed from the store first
$fit stages=sweep
# every intensity, from the estimates at the others
$fit stages=restarts workers=4
# the selected intensity of one time, from four other compositions
$fit stages=restarts times=48h lambda_levels=0.625 workers=4 \
  extra_starts=equal,wls,rnasieve,demixsc_wnnls
```

The stores as they were before are beside the new ones
(`before_2026-12-24_shrinkage.rds`).

The arm comparison of the text runs apart from the figures, one job per time
and per seed:

```bash
OPENBLAS_NUM_THREADS=1 setsid nohup Rscript --no-save --no-restore \
  scripts/05_07_stats_arms_full_composition.R times=96h cores=16 seed=1 \
  > logs/05_07_arms_full_96h_1.log 2>&1 < /dev/null &
```

It keeps its exact likelihoods in
`output/early_wnt_inference/full_composition/evaluations_<time>_<seed>.rds`
(DVC), so a run that stops resumes from there. The tables come from a last run
on the complete stores, with a scan of each change:

```bash
dvc pull output/early_wnt_inference/full_composition/*.dvc
arms="Rscript --no-save --no-restore scripts/05_07_stats_arms_full_composition.R"
$arms times=48h,72h seed=1 cores=14 draws=8192 scan=yes tolerance=0.02
$arms times=96h seed=1 cores=22 draws=4096 scan=yes
```

The same with `seed=2`: the two seeds must agree. The table of the supplement is
written by `article/scripts/E_arm_comparison_table.R` in the `DeCovarT`
repository.

With `fit=stored` in place of `draws=` and `scan=`, a run starts from the stored
fit: it writes the tables again in one minute, and first refits the null
hypotheses with more draws if their integrals are off by more than `tolerance`.

| Step | Time |
| --- | --- |
| Methods, three references of Figure 4 | 1 h 15 to 3 h each, four references at a time |
| Methods, six other references | 40 min to 1 h 10 each |
| Methods, eight reduced references (96 h) | 20 min each |
| Arms, `suppinger` and `ps2024_knowledge_wg` | 2 h 50 each, together |
| Arms, `ps2024_spillover_wg` | 48 h: 31 min; 72 h: 1 h 08; 96 h: 2 h 03, up to 55 GB |
| Arms of the text, per time and seed, from the stored likelihoods | 48 h: 35 min (8 cores); 72 h: 30 to 55 min (14 cores); 96 h: 1 h 15 (22 cores, up to 70 GB) |
| The same without them | the exact likelihoods add about 2 h 20 at 96 h (36,000 compositions, 5 s each per core, 22 cores) |
| `DeCovarT`, 20 fits of the every-class atlas | 5 to 30 min each, at most 20 GB each |
| `DeCovarT`, restarts of the every-class atlas | 1 h to 1 h 30 per time, 4 fits at a time, up to 80 GB |
| Tables and figures | 5 min |

## Check

Every step must end with `exit=0` in `logs/04_08_status.tsv`, and every stored
arm comparison must say `spherical_group`:

```bash
Rscript --no-save --no-restore - <<'EOF'
for (f in Sys.glob("output/early_wnt_inference/references/*/groups_*.rds")) {
  g <- readRDS(f)
  cat(f, g$gaussian$covariance, g$hybrid$covariance,
    "| SD control, early pulse:", signif(g$hybrid$sd[, 1], 3), "\n")
}
EOF
```

An SD of 6.1e-06 is the lower bound of the optimiser: the variance of that arm
is estimated at zero.

## Results

- `output/deconvolution/*.csv`, `output/references/*/deconvolution/*.csv` and
  `output/references/pijuan_sala/*.csv`: estimates and errors (panel j);
- `output/early_wnt_inference/references/`: arm comparison (panel k, SI panel b);
- `output/early_wnt_inference/full_composition/`: arm comparison of the text;
- `output/sensitivity/omission/`: omission benchmark (SI Appendix E3).

The figures are drawn in the `DeCovarT` repository
(`article/scripts/fig04_suppinger.R`, build commands in its header).
