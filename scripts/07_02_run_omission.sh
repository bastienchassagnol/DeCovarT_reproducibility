#!/usr/bin/env bash
# Reference-omission benchmark at 96 h (chapter 7, #sec-sens-misspec), end to end:
#   setsid nohup bash scripts/07_02_run_omission.sh \
#     > logs/07_02_run_$(date +%F).log 2>&1 < /dev/null &
# Each step logs to logs/07_02_<step>_<day>.log and appends start/end/exit
# lines to logs/07_02_status.tsv; a failed step does not stop the run.
# Reduced references: scripts/07_02_setup_omission_references.R (run here
# first). The full Suppinger 96 h fits and ps2024_spillover_wg are reused.
set -uo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
day=$(date +%F)
status=logs/07_02_status.tsv
R="Rscript --no-save --no-restore"
run() {
  local name=$1; shift
  printf '%s\tstart\t%s\n' "$(date '+%F %T')" "$name" >> "$status"
  "$@" > "logs/07_02_${name}_${day}.log" 2>&1
  local code=$?
  printf '%s\tend\t%s\texit=%s\n' "$(date '+%F %T')" "$name" "$code" >> "$status"
}
tags="sdf sdf_ect sdf_ect_gut caudal"

# 1. Reduced references (96 h slot without the removed types).
run setup $R scripts/07_02_setup_omission_references.R

# 2. LSEI on the full Suppinger reference (store only: panel j untouched),
#    alongside the permuted Welch gate of each reduced reference (no cap).
run 04_01_lsei_suppinger $R scripts/04_01_stats_deconvolution.R \
  times=96h gene_sets=welch stages=comparators comparators=lsei &
for t in $tags; do
  run 02_02_${t} $R scripts/02_02_stats_cross_cell_consistency.R reference=supp96_minus_${t} &
done
wait

# 3. Moments, then comparators and the DeCovarT sweep, one reference at a
#    time (each sweep budgets 160 GB). sdf first: the timed pilot.
for t in $tags; do
  run 03_05_${t} $R scripts/03_05_stats_plugin_covariance.R reference=supp96_minus_${t}
  run 04_01_${t} $R scripts/04_01_stats_deconvolution.R reference=supp96_minus_${t} \
    times=96h gene_sets=welch stages=comparators,sweep,restarts,tables families=shrinkage \
    comparators=dwls,bayesprism,rnasieve,demixsc_wnnls,mead,redeconv,cibersort,dicepro,lsei \
    lambda_levels=0.375,0.5,0.625,0.75,0.9,1
  # The fits restart from equal proportions and from two comparators.
  run 04_01_${t}_starts $R scripts/04_01_stats_deconvolution.R reference=supp96_minus_${t} \
    times=96h gene_sets=welch stages=restarts,tables families=shrinkage \
    lambda_levels=0.375,0.5,0.625,0.75,0.9 extra_starts=equal,rnasieve,demixsc_wnnls
done

# 4. Statistics and plots, when their scripts exist.
[ -f scripts/07_02_stats_omission.R ] && run 07_02_stats $R scripts/07_02_stats_omission.R
[ -f scripts/07_02_vis_omission.R ] && run 07_02_vis $R scripts/07_02_vis_omission.R
printf '%s\tdone\tall\n' "$(date '+%F %T')" >> "$status"
