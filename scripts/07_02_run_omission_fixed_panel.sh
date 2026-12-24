#!/usr/bin/env bash
# Fixed-panel arm of the reference-omission benchmark at 96 h (chapter 7,
# #sec-sens-misspec): the four reduced references with the Welch panel of
# the full Suppinger reference (5,893 genes) instead of a re-selected one.
#   setsid nohup bash scripts/07_02_run_omission_fixed_panel.sh \
#     > logs/07_02_fixed_run_$(date +%F).log 2>&1 < /dev/null &
# Same logging as scripts/07_02_run_omission.sh: logs/07_02_<step>_<day>.log
# and start/end/exit lines in logs/07_02_status.tsv; a failed step does not
# stop the run. No gate (02_02): the panel is copied by the setup script.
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

run setup_fixed $R scripts/07_02_setup_omission_references.R panel=fixed
for t in $tags; do
  ref=supp96_minus_${t}_fixed
  run 03_05_${t}_fixed $R scripts/03_05_stats_plugin_covariance.R reference=$ref
  run 04_01_${t}_fixed $R scripts/04_01_stats_deconvolution.R reference=$ref \
    times=96h gene_sets=welch stages=comparators,sweep,restarts,tables families=shrinkage \
    comparators=dwls,bayesprism,rnasieve,demixsc_wnnls,mead,redeconv,cibersort,dicepro,lsei \
    lambda_levels=0.375,0.5,0.625,0.75,0.9,1
  # The fits restart from equal proportions and from two comparators.
  run 04_01_${t}_fixed_starts $R scripts/04_01_stats_deconvolution.R reference=$ref \
    times=96h gene_sets=welch stages=restarts,tables families=shrinkage \
    lambda_levels=0.375,0.5,0.625,0.75,0.9 extra_starts=equal,rnasieve,demixsc_wnnls
done
run 07_02_stats_fixed $R scripts/07_02_stats_omission.R
run 07_02_vis_fixed $R scripts/07_02_vis_omission.R
printf '%s\tdone\tfixed\n' "$(date '+%F %T')" >> "$status"
