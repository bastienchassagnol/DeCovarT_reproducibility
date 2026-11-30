#!/usr/bin/env bash
# Detached chain of chapter 5 (early versus standard Wnt), fast steps first:
#   setsid nohup bash scripts/05_00_run_early_wnt_chain.sh [light_times] \
#     > logs/05_00_early_wnt_chain_$(date +%F).log 2>&1 < /dev/null &
# light_times defaults to 48h,72h,96h. Every step logs to logs/ and to
# output/early_wnt_inference/progress.tsv; a failed step does not stop the
# chain. Do not edit a script while the chain runs.
set -uo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_CORETYPE=Haswell
day=$(date +%F)
light_times=${1:-48h,72h,96h}
run() {
  local name=$1; shift
  echo "$(date) start $name"
  "$@" > "logs/05_00_${name}_${day}.log" 2>&1
  echo "$(date) end $name status $?"
}
R="Rscript --no-save --no-restore"
# 1. Fast intervals (node model, sub-composition, baselines), boundary tests.
run light $R scripts/05_04_stats_early_wnt_inference.R stage=light times="$light_times"
run boundary $R scripts/05_04_stats_early_wnt_inference.R stage=boundary
# 2. Figures and a first render.
run clr_panels $R scripts/05_01_vis_early_wnt_compositions.R
run clr_composite bash -c 'cd docs/images/src/early_wnt && latexmk -lualatex -interaction=nonstopmode early_wnt.tex && pdftocairo -svg early_wnt.pdf ../../fig_06_early_wnt.svg'
run figures $R scripts/05_04_vis_early_wnt_inference.R
run render_1 bash -c 'cd docs && quarto render 05-early-wnt-inference.qmd'
# 3. Heavy: bootstrap calibration (B = 1000, half the cores).
run bootstrap $R scripts/05_04_stats_early_wnt_inference.R stage=bootstrap n_boot=1000
run figures_2 $R scripts/05_04_vis_early_wnt_inference.R
run render_2 bash -c 'cd docs && quarto render 05-early-wnt-inference.qmd'
# 4. Longest: profile intervals of a_i and phi_i at 96 h (about 8 h each).
run scales_96h $R scripts/05_06_stats_nuisance_profile.R times=96h workers=6
run render_3 bash -c 'cd docs && quarto render 05-early-wnt-inference.qmd'
echo "$(date) chain done"
