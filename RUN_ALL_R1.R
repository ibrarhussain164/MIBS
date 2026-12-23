# =============================================================================
# MIBS - Revision 1: COMPLETE RUN of all analyses (one script)
#
# HOW TO USE
#   1. Open this file in RStudio (it must stay in the MIBS code folder, next to R/ and data/).
#   2. Press "Source" (or Cmd/Ctrl + Shift + S).
#   3. Leave the computer on (no sleep). Progress is printed in the Console; the full
#      output of every step is written to logs/<step>.log.
#   If it stops (error, power, sleep): just press "Source" again. It continues from the
#   checkpoints; nothing that is already finished is run again, and nothing is deleted.
#
# WHAT IT DOES
#   0. Moves an existing results folder Revision_R1_results to
#      Revision_R1_results_backup_<date-time> (only at the very first start; nothing is deleted).
#   Then, each step in its own fresh R process, with the revised code:
#   1. 00_check_metrics.R                      checks of C-index and IBS code
#   2. 02_pbc_application.R                    PBC application (main analysis)
#   3. 01_benchmark_study.R                    benchmark study, 6 datasets (main analysis,
#                                              WHAS500 without length of stay)
#   4. 04_nested_level1_sensitivity.R          nested level-1 check, PBC
#   5. same, MIBS_NESTED_STUDY=benchmark       nested level-1 check, benchmark
#   6. 01_benchmark_study.R, WHAS500 with los  sensitivity analysis
#   7. 02_pbc_application.R, rounded           discrete predictors rounded
#   8. 01_benchmark_study.R, rounded           discrete predictors rounded
#   Tables and figures afterwards: python3 03_tables_and_figures.py (see README.md).
#   All methods use fixed seeds (global seed 2024), so the results do not depend on the
#   computer or the number of cores, except computing times.
# =============================================================================

# ---- Code folder: the folder of this file -----------------------------------------------
.this_dir <- function() {
  for (i in rev(seq_len(sys.nframe()))) {
    of <- sys.frame(i)$ofile
    if (!is.null(of)) return(dirname(normalizePath(of)))
  }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    p <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
    if (nzchar(p)) return(dirname(normalizePath(p)))
  }
  getwd()
}
needed <- c("01_benchmark_study.R", "02_pbc_application.R", "04_nested_level1_sensitivity.R",
            "00_check_metrics.R", "R", "data")
# Candidates: folder of this file and the working directory
cands <- unique(c(.this_dir(), getwd()))
cands <- path.expand(cands)
ok <- vapply(cands, function(d) all(file.exists(file.path(d, needed))), logical(1))
CODE_DIR <- if (any(ok)) normalizePath(cands[ok][1]) else cands[1]
if (!any(ok))
  stop("RUN_ALL_R1.R must be in the MIBS code folder (with R/, data/ and the 0x_*.R scripts). ",
       "Folder found: ", CODE_DIR)
setwd(CODE_DIR)
dir.create("logs", showWarnings = FALSE)
rscript <- file.path(R.home("bin"), "Rscript")

# Analysis switches left in this R session (e.g. from an earlier Sys.setenv) are cleared, so
# that every step below gets only its own settings.
Sys.unsetenv(c("MIBS_ONLY_RESEEDED", "MIBS_NESTED_STUDY", "MIBS_WHAS_KEEP_LOS",
               "MIBS_ONLY_DATASETS", "MIBS_ROUND_DISCRETE"))

# ---- 0. Results folder: back up the old one at the first start ------------------------------
# Same rule as in 01/02: Revision_R1_results next to the code folder, unless MIBS_RESULTS_DIR is set.
RESULTS_ROOT <- Sys.getenv("MIBS_RESULTS_DIR",
                           file.path(dirname(CODE_DIR), "Revision_R1_results"))
marker <- file.path(RESULTS_ROOT, "RUN_ALL_R1_started.txt")
if (dir.exists(RESULTS_ROOT) && !file.exists(marker)) {
  backup <- paste0(RESULTS_ROOT, "_backup_", format(Sys.time(), "%Y%m%d_%H%M"))
  if (!file.rename(RESULTS_ROOT, backup))
    stop("Could not rename ", RESULTS_ROOT, " to ", backup,
         ". Close any file from that folder (Finder, Excel, RStudio) and press Source again.")
  cat("Old results moved to:", backup, "\n")
}
if (!dir.exists(RESULTS_ROOT)) dir.create(RESULTS_ROOT, recursive = TRUE)
if (!file.exists(marker))
  writeLines(c("Complete Revision 1 run with RUN_ALL_R1.R",
               paste("Started:", format(Sys.time()))), marker)
cat("Results folder:", RESULTS_ROOT, "\n\n")

# ---- Run one step in a fresh R process --------------------------------------------------------
run_step <- function(nr, name, script, env = character(0)) {
  log <- file.path("logs", paste0(nr, "_", name, ".log"))
  cat(sprintf("[%s] START %s. %s   (progress: %s)\n",
              format(Sys.time(), "%d %b %H:%M"), nr, name, file.path(CODE_DIR, log)))
  status <- system2(rscript, script, env = env, stdout = log, stderr = log)
  if (!identical(as.integer(status), 0L))
    stop(sprintf("Step %s (%s) failed. See the last lines of %s. ", nr, name, log),
         "Press Source again after the problem is solved; finished steps are not repeated.")
  cat(sprintf("[%s] DONE  %s. %s\n", format(Sys.time(), "%d %b %H:%M"), nr, name))
}

run_step(1, "check_metrics",        "00_check_metrics.R")
run_step(2, "pbc_main",             "02_pbc_application.R")
run_step(3, "benchmark_main",       "01_benchmark_study.R")
run_step(4, "nested_pbc",           "04_nested_level1_sensitivity.R")
run_step(5, "nested_benchmark",     "04_nested_level1_sensitivity.R", "MIBS_NESTED_STUDY=benchmark")
run_step(6, "whas500_with_los",     "01_benchmark_study.R",
         c("MIBS_WHAS_KEEP_LOS=1", "MIBS_ONLY_DATASETS=WHAS500"))
run_step(7, "pbc_rounded",          "02_pbc_application.R", "MIBS_ROUND_DISCRETE=1")
run_step(8, "benchmark_rounded",    "01_benchmark_study.R", "MIBS_ROUND_DISCRETE=1")

writeLines(paste("Finished:", format(Sys.time())), file.path(RESULTS_ROOT, "RUN_ALL_R1_finished.txt"))
cat("\nALL STEPS FINISHED. Results are in:", RESULTS_ROOT, "\n")
