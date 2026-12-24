#!/usr/bin/env bash
# Refits of Figure 4 and of the SI gastruloid figure (scripts/04_08_figure4_refits.md):
#   setsid nohup bash scripts/04_08_run_figure4_refits.sh \
#     > logs/04_08_run_$(date +%F).log 2>&1 < /dev/null &
# 1. RNA-Sieve without filters and BayesPrism on cell proportions with credible
#    intervals, on every reference; lsei, WLS and GLS on the three references
#    of Figure 4, lsei on the reduced references (4 references at a time,
#    6 cores each for BayesPrism). A fit that is already stored is skipped.
# 2. Arm comparison with one between-bulk variance per arm (6 cores each).
# 3. Tables and figures of the references and of the omission benchmark.
# Each step logs to logs/04_08_<step>_<day>.log and appends start/end/exit
# lines to logs/04_08_status.tsv; a failed step does not stop the run.
set -uo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export day=$(date +%F) status=logs/04_08_status.tsv
export R="Rscript --no-save --no-restore"
run() {
  local name=$1; shift
  printf '%s\tstart\t%s\n' "$(date '+%F %T')" "$name" >> "$status"
  "$@" > "logs/04_08_${name}_${day}.log" 2>&1
  local code=$?
  printf '%s\tend\t%s\texit=%s\n' "$(date '+%F %T')" "$name" "$code" >> "$status"
}
export -f run

figure4="suppinger ps2024_knowledge_wg ps2024_spillover_wg"
atlases="ps2019_knowledge ps2019_spillover ps2024_knowledge ps2024_spillover \
ps2024_knowledge_fixed ps2024_spillover_fixed"

arms() {
  for ref in $figure4; do
    run arms_${ref} $R scripts/04_07_stats_reference_ilr.R reference=$ref cores=6 &
  done
  wait
}
arms &

{
  for ref in $figure4; do
    sets=welch; [ $ref = suppinger ] && sets=welch,r2_01,r2_05
    echo "methods_${ref} reference=$ref gene_sets=$sets comparators=rnasieve,bayesprism,lsei,wls,gls"
  done
  for ref in $atlases; do
    echo "methods_${ref} reference=$ref gene_sets=welch comparators=rnasieve,bayesprism"
  done
  for t in sdf sdf_ect sdf_ect_gut caudal; do
    for ref in supp96_minus_${t} supp96_minus_${t}_fixed; do
      echo "omission_${ref} reference=$ref times=96h gene_sets=welch comparators=rnasieve,bayesprism,lsei"
    done
  done
} | xargs -P 4 -L 1 bash -c \
  'name=$0; run "$name" $R scripts/04_01_stats_deconvolution.R stages=comparators,tables "$@"'

run summary $R scripts/04_06_stats_pijuan_summary.R
run misspecification $R scripts/04_07_stats_reference_misspecification.R
run misspecification_vis $R scripts/04_07_vis_reference_misspecification.R
run omission $R scripts/07_02_stats_omission.R
run omission_vis $R scripts/07_02_vis_omission.R
wait
printf '%s\tdone\tall\n' "$(date '+%F %T')" >> "$status"
