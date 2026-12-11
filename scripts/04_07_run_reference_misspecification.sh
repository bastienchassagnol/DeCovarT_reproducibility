#!/usr/bin/env bash
# Reference misspecification and ILR effects (Figure 4 j, k), end to end:
#   setsid nohup bash scripts/04_07_run_reference_misspecification.sh \
#     > logs/04_07_run_$(date +%F).log 2>&1 < /dev/null &
# Needs the Suppinger outputs (02_02, 03_05, 04_01, 05_03 fits) and the atlas
# draws of scripts/04_07_setup_misspecified_references.R. Each step logs to
# logs/04_07_<step>_<day>.log and appends start/end/exit lines to
# logs/04_07_chain_status.tsv; a failed step does not stop the run.
# Wall time on 88 cores / 250 GB (9-10 Dec 2026): about 20 h, most of it the
# ps2024_spillover_wg sweep at 96 h (5,575 genes x 15 classes, 35-100 min a fit).
#
# shortcut: the re-selected (wg) panels are capped at 5,893 genes, the
# largest Suppinger panel (96 h), so a dense G x G x J covariance of a
# spill-over reference fits in memory; drop n_select= if the gate passes
# fewer genes anyway (logged by 02_02).
set -uo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
day=$(date +%F)
status=logs/04_07_chain_status.tsv
R="Rscript --no-save --no-restore"
renv_lib=$($R -e 'writeLines(.libPaths()[1])' 2>/dev/null | grep '^/' | tail -n 1)
[ -d "$renv_lib" ] || { echo "renv library not found: '$renv_lib'"; exit 1; }
run() {
  local name=$1; shift
  printf '%s\tstart\t%s\n' "$(date '+%F %T')" "$name" >> "$status"
  "$@" > "logs/04_07_${name}_${day}.log" 2>&1
  local code=$?
  printf '%s\tend\t%s\texit=%s\n' "$(date '+%F %T')" "$name" "$code" >> "$status"
}

# 0. DeCovarT >= 3.0.0 from ../DeCovarT: the comparator wrappers
#    (deconvolute_dwls() and others), log_marginal_single_cell() and the
#    ILR-pivot profile. With 2.7.0 most comparators fail and 04_07 stops.
run install_decovart R CMD INSTALL --no-docs --no-multiarch --library="$renv_lib" ../DeCovarT

# 1. Suppinger only, alongside the atlas runs: CIBERSORT and DICEPro, and the
#    adaptive Gauss-Hermite sandbox (writes delta_close) then the Suppinger
#    ILR group model, which reads it.
run comparators_suppinger $R scripts/04_01_stats_deconvolution.R \
  gene_sets=welch stages=comparators,tables comparators=cibersort,dicepro &
( run 05_03_sandbox_adaptive $R scripts/05_03_stats_early_wnt_sandbox_adaptive.R cores=6
  run 04_07_ilr_suppinger $R scripts/04_07_stats_reference_ilr.R reference=suppinger cores=6 ) &

# 2. Permuted Welch gate on the atlas draws (Suppinger cell numbers).
for s in knowledge spillover; do
  run 02_02_ps2024_${s}_wg $R scripts/02_02_stats_cross_cell_consistency.R \
    reference=ps2024_${s}_wg n_select=5893 &
done
wait

# 3. Moments of the four atlas references.
for ref in ps2024_knowledge_wg ps2024_spillover_wg ps2024_knowledge_fixed ps2024_spillover_fixed; do
  run 03_05_${ref} $R scripts/03_05_stats_plugin_covariance.R reference=${ref}
done

# 4. CIBERSORT and DICEPro on the earlier atlas references (light).
for ref in ps2024_knowledge ps2024_spillover; do
  run 04_01_new_comparators_${ref} $R scripts/04_01_stats_deconvolution.R reference=${ref} \
    gene_sets=welch stages=comparators,tables comparators=cibersort,dicepro &
done

# 5. Deconvolution of the Figure 4 references: every comparator and DeCovarT
#    shrinkage (free scales, level by the summed bulk likelihood). One
#    reference at a time: each sweep budgets 160 GB.
for ref in ps2024_knowledge_wg ps2024_spillover_wg; do
  run 04_01_${ref} $R scripts/04_01_stats_deconvolution.R reference=${ref} \
    gene_sets=welch families=shrinkage stages=comparators,sweep,tables
done
wait

# 6. Union scoring, panel j metrics and the per-class supplement.
run 04_06_summary $R scripts/04_06_stats_pijuan_summary.R
run 04_07_metrics $R scripts/04_07_stats_reference_misspecification.R
run 04_07_vis $R scripts/04_07_vis_reference_misspecification.R

# 7. ILR group model of the two atlas references (panel k).
for ref in ps2024_knowledge_wg ps2024_spillover_wg; do
  run 04_07_ilr_${ref} $R scripts/04_07_stats_reference_ilr.R reference=${ref} cores=6 &
done
wait

# 8. Figure 4: R block, LuaLaTeX, SVG.
run fig04_r bash -c "cd ../DeCovarT && R_LIBS='$renv_lib' Rscript --no-save --no-restore article/scripts/fig04_suppinger.R"
run fig04_tex bash -c "cd ../DeCovarT/article/scripts && latexmk -lualatex -outdir=../figs fig04_suppinger.tex && latexmk -c -outdir=../figs fig04_suppinger.tex && cd ../figs && pdftocairo -svg fig04_suppinger.pdf fig04_suppinger.svg"
printf '%s\tdone\tfigure_4\n' "$(date '+%F %T')" >> "$status"

# 9. Supplement: the fixed gene universe (Suppinger panel x atlas genes).
for ref in ps2024_knowledge_fixed ps2024_spillover_fixed; do
  run 04_01_${ref} $R scripts/04_01_stats_deconvolution.R reference=${ref} \
    gene_sets=welch families=shrinkage stages=comparators,sweep,tables
done
run 04_06_summary_supplement $R scripts/04_06_stats_pijuan_summary.R
run 04_07_metrics_supplement $R scripts/04_07_stats_reference_misspecification.R
run 04_07_vis_supplement $R scripts/04_07_vis_reference_misspecification.R
printf '%s\tdone\tsupplement\n' "$(date '+%F %T')" >> "$status"
