# Figure 4j: early pulse against control with the two atlas references

Runs for `mmg-sb-05`. They replace the intervals of the last panel of Figure 4
(letter j; k before 26 December 2026) by those of the model that the paper
describes: two-level logistic-normal, integrals checked against the exact
likelihood (`scripts/05_07_stats_arms_full_composition.R`).

The gastruloid reference is done
(`output/early_wnt_inference/full_composition/contrasts_*.csv`). Six runs are left:
two references, three times.

| Reference | Meaning | Cell types at 48, 72, 96 h | Genes at 48, 72, 96 h |
| --- | --- | --- | --- |
| `ps2024_knowledge_wg` | 2024 embryo atlas, matching classes | 2, 7, 9 | 1,281, 4,468, 4,091 |
| `ps2024_spillover_wg` | 2024 embryo atlas, every class | 5, 15, 15 | 5,893, 4,804, 5,575 |

## Rules, fixed before the runs

1. `nulls=no`: the figure needs the changes and their intervals, not the two omnibus
   tests, whose laws are the widest and give the hardest integrals.
2. Error limit of an integral: 0.05 log-likelihood units per bulk sample. Only for 15
   cell types (`ps2024_spillover_wg`, 72 and 96 h), 0.2: an interval end lies 1.92
   units below the maximum, so its half-width moves by about 5% and its nominal level
   stays between 93.6 and 96.1%.
3. Above 0.2, the figure draws the estimate as an open symbol, without interval.
4. No point is left out: the hard ones are those of the poorly matched reference.

The error reached by each fit goes into SI Appendix E.

## Before

```bash
ssh mmg-sb-05
cd /mnt/DATA_11TB/projects/dtoo_project/DeCovarT_reproducibility
git pull
mkdir -p logs
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
```

The moments (`output/references/<reference>/grn/plugin/moments_<time>_welch.rds`), the
stored fits and `scored_slots.rds` are already there.

## Runs

One after the other. Each evaluation holds the covariance of the bulk and its
Cholesky factor in memory: about 0.5 GB per core with 5,500 genes. With 20 cores the
largest run needs about 20 GB, on a machine of 246 GB.

```bash
nohup bash -c '
run() {  # reference time tolerance
  Rscript --no-save --no-restore scripts/05_07_stats_arms_full_composition.R \
    reference=$1 times=$2 tolerance=$3 nulls=no cores=20 \
    > logs/05_07_$1_$2.log 2>&1
  echo "$1 $2 exit $?" >> logs/05_07_atlas_status.log
}
run ps2024_knowledge_wg 48h 0.05
run ps2024_knowledge_wg 72h 0.05
run ps2024_knowledge_wg 96h 0.05
run ps2024_spillover_wg 48h 0.05
run ps2024_spillover_wg 72h 0.2
run ps2024_spillover_wg 96h 0.2
' > /dev/null 2>&1 &
```

- A run that stops starts again from its stored evaluations: same command.
- `logs/05_07_<reference>_<time>.log` ends with `done`, or with `stopped above the
  tolerance` after 15 rounds. The second case follows rule 3; do not raise the limit.
- Checked on a laptop, 6 cores: `ps2024_knowledge_wg` at 48 h, 35 s, largest error
  0.0004. Expected there: early pulse against control, primitive streak +0.493
  [0.056, 0.554].

## After

```bash
cd output/early_wnt_inference/full_composition
wc -l ps2024_*_wg/contrasts_*_1.csv      # one line per cell type, plus the header
cd -
dvc add output/early_wnt_inference/full_composition/ps2024_*_wg/evaluations_*.rds
dvc push
git add output/early_wnt_inference/full_composition/ps2024_*_wg
git commit -m "Early pulse against control with the two atlas references"
git push
```

Then, in DeCovarT on the laptop (Claude Code):

1. `git pull` in both repositories;
2. in `article/scripts/fig04_suppinger.R`, build the table `j_contrasts` from
   `full_composition/[<reference>/]contrasts_<time>_1.csv` for the three references,
   and draw panel j on the scale of the main text, percentage points;
3. redraw Figure 4, update the caption and the legend of panel j, the paragraph "Cell
   types compared between the two arms" of SI Appendix E1, and add the errors reached
   (`integration_error_<time>_1.csv`);
4. remove the `\todo` beside Figure 4 in `article/decovart.tex`, then this file.
