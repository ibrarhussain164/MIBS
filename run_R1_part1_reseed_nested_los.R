# =============================================================================
# MIBS Revision 1 - Part 1: reseeded comparators, WHAS500 with los, nested benchmark
# Open this file in RStudio and press "Source" (or Ctrl/Cmd + Shift + S).
# Every step runs in its own fresh R process, writes a log to logs/, stops on an
# error, and resumes from checkpoints if you source this file again.
# =============================================================================
CODE_DIR <- "/Users/ibrarhussain/Desktop/project 7/MIBS_Revision_R1/5_Code/MIBS_code_R1"
setwd(CODE_DIR)
dir.create("logs", showWarnings = FALSE)
rscript <- file.path(R.home("bin"), "Rscript")
# Clear analysis switches that may still be set in this R session (e.g. by an earlier
# Sys.setenv()), so that each step gets only the switches given below.
Sys.unsetenv(c("MIBS_ONLY_RESEEDED", "MIBS_NESTED_STUDY", "MIBS_WHAS_KEEP_LOS",
               "MIBS_ONLY_DATASETS", "MIBS_ROUND_DISCRETE"))

run_step <- function(name, script, env) {
  cat(sprintf("[%s] START %s\n", format(Sys.time(), "%Y-%m-%d %H:%M"), name))
  log <- file.path("logs", paste0(name, ".log"))
  status <- system2(rscript, script, env = env, stdout = log, stderr = log)
  if (!identical(status, 0L))
    stop(sprintf("Step %s failed (exit code %s). See %s", name, status, log))
  cat(sprintf("[%s] DONE  %s\n", format(Sys.time(), "%Y-%m-%d %H:%M"), name))
}

run_step("1a_pbc_reseeded",       "02_pbc_application.R",            "MIBS_ONLY_RESEEDED=1")
run_step("1b_benchmark_reseeded", "01_benchmark_study.R",            "MIBS_ONLY_RESEEDED=1")
run_step("1c_whas500_with_los",   "01_benchmark_study.R",            c("MIBS_WHAS_KEEP_LOS=1", "MIBS_ONLY_DATASETS=WHAS500"))
run_step("1d_nested_benchmark",   "04_nested_level1_sensitivity.R",  "MIBS_NESTED_STUDY=benchmark")
cat("Part 1: reseeded comparators, WHAS500 with los, nested benchmark finished. Logs are in logs/.\n")
