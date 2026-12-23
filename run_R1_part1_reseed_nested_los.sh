#!/usr/bin/env bash
# MIBS Revision 1 - Part 1 of the remaining runs (shorter runs).
#   (a) seeded MIE-SE, kNN and mean imputation, merged into the main results (Reviewer 1.3)
#   (b) WHAS500 with length of stay (Reviewer 1.1)
#   (c) nested level-1 sensitivity in the benchmark datasets (Reviewer 1.2)
# Run from the MIBS_code_R1 folder:   bash run_R1_part1_reseed_nested_los.sh
# Every step uses checkpoints: if it stops, run the same command again and it resumes.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p logs
# clear analysis switches left in the shell, so each step gets only the ones given below
unset MIBS_ONLY_RESEEDED MIBS_NESTED_STUDY MIBS_WHAS_KEEP_LOS MIBS_ONLY_DATASETS MIBS_ROUND_DISCRETE
run() {  # run <log name> <env assignments...> -- <script>
  local name="$1"; shift
  echo "[$(date '+%Y-%m-%d %H:%M')] START $name"
  env "$@" 2>&1 | tee "logs/$name.log"
  echo "[$(date '+%Y-%m-%d %H:%M')] DONE  $name"
}
run 1a_pbc_reseeded        MIBS_ONLY_RESEEDED=1 Rscript 02_pbc_application.R
run 1b_benchmark_reseeded  MIBS_ONLY_RESEEDED=1 Rscript 01_benchmark_study.R
run 1c_whas500_with_los    MIBS_WHAS_KEEP_LOS=1 MIBS_ONLY_DATASETS=WHAS500 Rscript 01_benchmark_study.R
run 1d_nested_benchmark    MIBS_NESTED_STUDY=benchmark Rscript 04_nested_level1_sensitivity.R
echo "Part 1 finished. Logs in logs/."
