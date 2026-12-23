#!/usr/bin/env bash
# MIBS Revision 1 - Part 2 of the remaining runs (long run).
#   Rounding of NORM-imputed discrete predictors to the nearest observed level (Reviewer 2):
#   PBC application and the full benchmark study, written to *_rounded folders.
# Run from the MIBS_code_R1 folder:   bash run_R1_part2_rounding.sh
# Every step uses checkpoints: if it stops, run the same command again and it resumes.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p logs
# clear analysis switches left in the shell, so each step gets only the ones given below
unset MIBS_ONLY_RESEEDED MIBS_NESTED_STUDY MIBS_WHAS_KEEP_LOS MIBS_ONLY_DATASETS MIBS_ROUND_DISCRETE
run() {
  local name="$1"; shift
  echo "[$(date '+%Y-%m-%d %H:%M')] START $name"
  env "$@" 2>&1 | tee "logs/$name.log"
  echo "[$(date '+%Y-%m-%d %H:%M')] DONE  $name"
}
run 2a_pbc_rounded        MIBS_ROUND_DISCRETE=1 Rscript 02_pbc_application.R
run 2b_benchmark_rounded  MIBS_ROUND_DISCRETE=1 Rscript 01_benchmark_study.R
echo "Part 2 finished. Logs in logs/."
