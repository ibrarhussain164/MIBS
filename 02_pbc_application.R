# =============================================================================
# Multi-Imputation Bootstrap Stacking (MIBS)
# PBC application: natural missingness in the Mayo Clinic PBC data
#
# PBC (survival::pbc, n = 418) with its natural missing values; no values are
#   induced. Most missing values belong to the 106 non-trial patients.
# Each split: 70/30 training/test; the same pipeline as in the benchmark study
#   (outcome-blind MICE estimated from training rows only). 20 splits.
# MIBS: M = 5 imputed datasets per engine, B = 25 bootstrap learners, K = 3 level-0
#   folds, ridge Cox meta-learner with lambda chosen by 5-fold CV.
#
# Functions are in the folder R/ (sourced in section 3).
# =============================================================================

# ---- 0. Packages ----
needed <- c("survival", "gbm", "bnnSurvival", "mice", "glmnet",
            "riskRegression", "prodlim",          # IBS
            "dplyr", "tidyr", "ggplot2", "readr", "scales")
missing_pkgs <- needed[!needed %in% rownames(installed.packages())]
if (length(missing_pkgs) > 0) {
  # Install missing packages from CRAN (once)
  message("Installing missing packages: ", paste(missing_pkgs, collapse = ", "))
  install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
  still <- missing_pkgs[!missing_pkgs %in% rownames(installed.packages())]
  if (length(still) > 0) stop("These packages could not be installed: ", paste(still, collapse = ", "),
                              " - please install them manually with install.packages().")
}
suppressPackageStartupMessages(
  invisible(lapply(needed, library, character.only = TRUE))
)   # prodlim must be attached: the Score() formula uses Hist()
stopifnot(utils::packageVersion("mice") >= "3.0.0",
          utils::packageVersion("glmnet") >= "4.1")

GLOBAL_SEED <- 2024L
# Version stamp printed at the start of each run
SCRIPT_VERSION <- "R1 (revision 1; B = 25, K = 3, M = 5; C-index and IBS)"
cat("\n>>> SCRIPT_VERSION:", SCRIPT_VERSION, "\n")
set.seed(GLOBAL_SEED)

# =============================================================================
# 1. SETTINGS
# =============================================================================

# --- Natural missingness ---
RUN_MODE  <- "full"                   # "pilot" = 2 splits; "full" = 20 splits
N_SPLITS  <- if (identical(RUN_MODE, "pilot")) 2L else 20L
MAX_VAR_MISS <- 0.50                  # drop variables with more than 50% missing values

TRAIN_FRAC  <- 0.70

# --- MIBS and model settings ---
B_BOOT      <- 25L       # bootstrap learners per engine and imputed dataset
K_OOF       <- 3L        # level-0 out-of-fold cross-fitting folds
META_FOLDS  <- 5L        # cv.glmnet inner folds
MIE_SE_FOLDS <- 10L      # MIE-SE (Aleryani et al. 2020): folds for the level-1 out-of-fold predictions
META_LAMBDA <- "lambda.min"
META_NONNEG <- TRUE      # Ridge weights >= 0
M_IMP_MIBS   <- 5L        # imputed datasets for MIBS (and MIBS-Mean)
M_IMP_COMP  <- 5L        # imputed datasets for the single-engine comparators
MAXIT_MICE  <- 5L
N_GRID      <- 20L
AMPUTE_PATTERN_FRAC <- 0.6
N_CORES     <- max(1L, parallel::detectCores() - 1L)   # use 1L on Windows

SURV_NAMES  <- c("CoxPH", "GBM", "SurvKNN")
IMP_ENGINES <- c("pmm", "rf", "cart", "norm", "midastouch")
ENGINE_LABEL <- c(pmm = "PMM", rf = "RF", cart = "CART",
                  norm = "NORM", midastouch = "MIDASTOUCH")
ENG_LABS     <- unname(ENGINE_LABEL[IMP_ENGINES])
PROPOSED     <- "MIBS_Ridge"
METHOD_ORDER <- c(PROPOSED, "MIBS_Mean", "MIE_SE", ENG_LABS, "KNNSI", "MeanSI")

MTRY_FUN <- function(p) max(1L, ceiling(sqrt(p)))
GBM_N_TREES <- 100L; GBM_SHRINK <- 0.05; GBM_DEPTH <- 2L; GBM_MINOBS <- 10L
KNN_K <- 20L
KNNI_K <- 5L   # neighbours for kNN single imputation (not the SurvKNN learner's k)

# ---- Paths ----
# The code folder is found from the script's own location (Rscript, source() or RStudio),
# so the script works whatever the working directory is.
.script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) return(dirname(normalizePath(f[1])))
  for (i in rev(seq_len(sys.nframe()))) {
    of <- sys.frame(i)$ofile
    if (!is.null(of)) return(dirname(normalizePath(of)))
  }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    p <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
    if (nzchar(p) && dir.exists(file.path(dirname(p), "R"))) return(dirname(normalizePath(p)))
  }
  getwd()
}
PROJECT_ROOT <- normalizePath(.script_dir(), winslash = "/", mustWork = FALSE)
if (!dir.exists(file.path(PROJECT_ROOT, "R")))
  stop("Folder 'R' with the MIBS functions not found in ", PROJECT_ROOT,
       ". Run this script from the MIBS code folder (the folder that contains R/ and data/),",
       " e.g. setwd(\"<path>/Code_R1\") or, in Terminal: cd <path>/Code_R1 and then Rscript <script name>.")
DATA_DIR     <- file.path(path.expand("~"), "survival_data")
DATA_DIR2    <- file.path(PROJECT_ROOT, "survival_data", "data")
# Revision 1: new output folder; "_rounded" = sensitivity analysis with discrete predictors
# rounded to observed levels after imputation (environment variable MIBS_ROUND_DISCRETE=1)
ROUND_DISCRETE <- identical(Sys.getenv("MIBS_ROUND_DISCRETE"), "1")
# All revision results are saved in BMC_submission/Revision_R1_results (next to this code
# folder); set the environment variable MIBS_RESULTS_DIR to use another folder.
RESULTS_ROOT <- Sys.getenv("MIBS_RESULTS_DIR",
                           file.path(dirname(PROJECT_ROOT), "Revision_R1_results"))
dir.create(RESULTS_ROOT, recursive = TRUE, showWarnings = FALSE)
OUT_N        <- file.path(RESULTS_ROOT, paste0("surv_mibs_3_natural_pbc_R1", if (ROUND_DISCRETE) "_rounded" else ""))
for (d in file.path(OUT_N, c("checkpoints", "figures"))) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# 2. DATA — PBC (natural missingness, no induced missing values)
# =============================================================================
# Factors -> numeric codes; missing values are kept (no complete-case selection)
to_numeric_design <- function(d) {
  out <- list()
  for (nm in names(d)) {
    x <- d[[nm]]
    if (is.logical(x)) x <- as.integer(x)
    if (is.character(x)) x <- factor(x)
    if (is.factor(x)) {
      x <- droplevels(x); lv <- levels(x)
      if (length(lv) <= 1L) next
      if (length(lv) == 2L) { out[[nm]] <- as.integer(x == lv[2]); next }
      for (l in lv[-1]) out[[paste0(nm, "_", l)]] <- as.integer(x == l)
      next
    }
    out[[nm]] <- as.numeric(unclass(x))
  }
  as.data.frame(out, check.names = FALSE)
}

make_natural_ds <- function(X, time, event, max_var_miss = MAX_VAR_MISS) {
  time <- as.numeric(time); event <- as.integer(event)
  ok <- is.finite(time) & time > 0 & !is.na(event)
  X <- to_numeric_design(as.data.frame(X)[ok, , drop = FALSE])
  time <- time[ok]; event <- event[ok]
  X <- X[, colMeans(is.na(X)) <= max_var_miss, drop = FALSE]
  sdv <- vapply(X, function(v) stats::sd(v, na.rm = TRUE), numeric(1))
  X <- X[, is.finite(sdv) & sdv > 0, drop = FALSE]
  names(X) <- make.names(names(X), unique = TRUE)
  df <- data.frame(X, time = time, event = event, check.names = FALSE)
  rownames(df) <- NULL
  df
}

# PBC (Mayo Clinic, all 418 patients) with natural missing values in chol, trig, copper,
# alk.phos, ast and others. 'trt' is excluded (undefined for the 106 non-trial patients).
# Event = death (status == 2); transplantation is censored.
load_pbc_natural <- function() {
  d <- survival::pbc
  make_natural_ds(d[, setdiff(names(d), c("id", "time", "status", "trt"))],
                  d$time, d$status == 2)
}

# =============================================================================
# 3. FUNCTIONS (folder R/)
# =============================================================================
for (f in sort(list.files(file.path(PROJECT_ROOT, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)

# =============================================================================
# 4. MAIN LOOP — PBC, N_SPLITS (rate = 0: no induced missingness)
# =============================================================================
PBC <- load_pbc_natural()
Xp  <- PBC[, setdiff(names(PBC), c("time", "event")), drop = FALSE]
cat("==============================================================\n")
cat(" SCRIPT 3: natural missingness (PBC) | proposed =", PROPOSED, "\n")
cat(sprintf(" n=%d p=%d events=%d | missing cells=%.1f%% | rows with any NA=%.1f%%\n",
            nrow(PBC), ncol(Xp), sum(PBC$event), 100 * mean(is.na(Xp)),
            100 * mean(!complete.cases(Xp))))
cat(" splits =", N_SPLITS, "| B =", B_BOOT, "| K_OOF =", K_OOF, "| m (MIBS / competitors) =", M_IMP_MIBS, "/", M_IMP_COMP,
    "| cores =", N_CORES, "\n Output:", OUT_N, "\n")
cat("==============================================================\n")
readr::write_csv(data.frame(Variable = names(Xp), miss_pct = 100 * colMeans(is.na(Xp))),
                 file.path(OUT_N, "N_missing_by_variable.csv"))

ckpt <- file.path(OUT_N, "checkpoints", "PBC.rds")
ckpt_main <- ckpt
if (ONLY_MIESE) {   # MIBS_ONLY_RESEEDED run: own checkpoint, merged into the main one below
  dir.create(file.path(OUT_N, "checkpoints", "reseeded"), showWarnings = FALSE)
  ckpt <- file.path(OUT_N, "checkpoints", "reseeded", "PBC.rds")
}
prev <- if (file.exists(ckpt)) readRDS(ckpt) else NULL
if (!is.null(prev) && (!("K_OOF" %in% names(prev$results)) ||
                       any(prev$results$K_OOF != K_OOF, na.rm = TRUE) ||
                       !("M_MIBS" %in% names(prev$results)) ||
                       any(prev$results$M_MIBS != M_IMP_MIBS, na.rm = TRUE) ||
                       !("B" %in% names(prev$results)) ||
                       any(prev$results$B != B_BOOT, na.rm = TRUE) ||
                       !("MIE_SE" %in% prev$results$Method) ||
                       !("MIE_folds" %in% names(prev$results)) ||
                       any(prev$results$MIE_folds != MIE_SE_FOLDS, na.rm = TRUE) ||
                       !("MIE_meta" %in% names(prev$results)) ||
                       any(prev$results$MIE_meta != "hetero", na.rm = TRUE))) {
  # A checkpoint created with different settings is moved to checkpoints/old/ and the split is rerun
  dir.create(file.path(dirname(ckpt), "old"), showWarnings = FALSE)
  file.rename(ckpt, file.path(dirname(ckpt), "old",
                    paste0(sub("\\.rds$", "", basename(ckpt)), "_old_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".rds")))
  message("Checkpoint with different settings moved to old/: ", basename(ckpt))
  prev <- NULL
}
res_l  <- if (!is.null(prev)) list(prev$results) else list()
eng_l  <- if (!is.null(prev)) list(prev$engine_weights) else list()
feat_l <- if (!is.null(prev)) list(prev$feature_importance) else list()
tim_l  <- if (!is.null(prev)) list(prev$timing) else list()
dg_l   <- if (!is.null(prev)) list(prev$level0_diagnostics) else list()
dc_l   <- if (!is.null(prev)) list(prev$discrete_check) else list()
cat(">>> PBC ")
for (sp in seq_len(N_SPLITS)) {
  # If a split is complete except for KNNSI, run KNNSI only
  in_sp <- if (is.null(prev)) logical(0) else prev$results$Split == sp
  done_sp <- any(in_sp)
  if (done_sp && (ONLY_MIESE || any(in_sp & prev$results$Method == "KNNSI"))) { cat("~"); next }
  seed <- make_split_seed(sp, "PBC_natural", 0, "natural")
  res <- tryCatch(run_one_split(PBC, 0, "natural", seed, only_knnsi = done_sp && !ONLY_MIESE), error = function(e) {
    message(sprintf("\n  [ERR sp=%d] %s", sp, conditionMessage(e))); NULL })
  if (is.null(res)) { cat("x"); next }
  tm <- attr(res, "timing")
  tg <- list(Dataset = "PBC", Split = sp)
  res_l[[length(res_l) + 1L]]   <- do.call(tag_df, c(list(res), tg))
  eng_l[[length(eng_l) + 1L]]   <- do.call(tag_df, c(list(attr(res, "engine_weights")), tg))
  feat_l[[length(feat_l) + 1L]] <- do.call(tag_df, c(list(attr(res, "feature_importance")), tg))
  if (!done_sp) tim_l[[length(tim_l) + 1L]] <- data.frame(tg, sec_imp = tm[["sec_imp"]], sec_fit = tm[["sec_fit"]])
  dg_l[[length(dg_l) + 1L]] <- do.call(tag_df, c(list(attr(res, "level0_diagnostics")), tg))
  dc_l[[length(dc_l) + 1L]] <- do.call(tag_df, c(list(attr(res, "discrete_check")), tg))
  cat(sprintf("%s%.0fs", if (done_sp) "k" else ".", sum(tm)))
  saveRDS(list(results = dplyr::bind_rows(res_l), engine_weights = dplyr::bind_rows(eng_l),
               feature_importance = dplyr::bind_rows(feat_l),
               timing = dplyr::bind_rows(tim_l),
               level0_diagnostics = dplyr::bind_rows(dg_l),
               discrete_check = dplyr::bind_rows(dc_l)), ckpt)
}
cat("\n")
if (ONLY_MIESE) {   # merge the new MIE-SE, KNNSI and MeanSI rows; the summaries below then use the main checkpoint
  if (file.exists(ckpt)) merge_miese_checkpoint(ckpt_main, readRDS(ckpt)$results)
  ckpt <- ckpt_main
}

ck <- readRDS(ckpt)
resN <- ck$results
readr::write_csv(resN, file.path(OUT_N, "N_raw_results.csv"))
method_time_summary(resN, "Classifier", file.path(OUT_N, "N_method_time.csv"))
ibs_agreement(resN, file.path(OUT_N, "N_IBS_library_vs_manual.csv"))
readr::write_csv(ck$timing, file.path(OUT_N, "N_timing.csv"))
write_revision_checks(resN, ck$level0_diagnostics, ck$discrete_check, OUT_N, "N")

# (1) Each learner x method: mean and 95% CI over splits
summN <- resN %>%
  group_by(Classifier, Method) %>%
  summarise(n_splits = sum(is.finite(Cindex)),
            Cindex_lo = mean_ci(Cindex, -1), Cindex_hi = mean_ci(Cindex, 1),
            Cindex_m = mean(Cindex, na.rm = TRUE),
            IBS_lo = mean_ci(IBS, -1), IBS_hi = mean_ci(IBS, 1),
            IBS_m = mean(IBS, na.rm = TRUE),
            RidgeNonZero = mean(NonZero, na.rm = TRUE),
            fallback_rate = mean(Fallback), .groups = "drop") %>%
  rename(Cindex = Cindex_m, IBS = IBS_m) %>%
  mutate(Classifier = factor(Classifier, levels = SURV_NAMES),
         Method = factor(Method, levels = METHOD_ORDER)) %>%
  arrange(Classifier, Method)
readr::write_csv(summN, file.path(OUT_N, "N_summary.csv"))

# (2) MIBS versus each method, paired over splits (Wilcoxon; not reported in the paper)
pairedN <- resN %>%
  dplyr::select(Split, Classifier, Method, Cindex, IBS) %>%
  tidyr::pivot_longer(c(Cindex, IBS), names_to = "Metric", values_to = "val") %>%
  group_by(Split, Classifier, Metric) %>%
  mutate(prop = val[Method == PROPOSED][1]) %>% ungroup() %>%
  filter(Method != PROPOSED, is.finite(val), is.finite(prop)) %>%
  mutate(d = ifelse(Metric == "Cindex", prop - val, val - prop))   # positive = MIBS better
vsN <- pairedN %>%
  group_by(Classifier, Method, Metric) %>%
  summarise(mean_delta = mean(d), lo = mean_ci(d, -1), hi = mean_ci(d, 1),
            win_rate = mean(d > 0), wilcox_p = wilcox_p(d), n_splits = dplyr::n(),
            .groups = "drop") %>%
  arrange(Classifier, Metric, Method)
readr::write_csv(vsN, file.path(OUT_N, "N_ridge_vs_others.csv"))

# (3) Ranks (judges = splits) and Kendall's W within each learner (not reported in the paper)
rkN <- list()
for (met in c("Cindex", "IBS")) for (clf in SURV_NAMES) {
  sub <- resN %>% filter(Classifier == clf) %>% dplyr::select(Split, Method, val = all_of(met))
  wide <- tidyr::pivot_wider(sub, names_from = Split, values_from = val)
  sm <- as.matrix(wide[, -1, drop = FALSE]); rownames(sm) <- wide$Method
  rb <- rank_block(sm, identical(met, "Cindex"))
  if (!is.null(rb)) rkN[[length(rkN) + 1L]] <- data.frame(Classifier = clf, Metric = met, rb)
}
readr::write_csv(dplyr::bind_rows(rkN) %>% arrange(Classifier, Metric, MeanRank),
                 file.path(OUT_N, "N_ranks_by_split.csv"))

# (4) Ridge weights by imputation + feature importance
if (nrow(ck$engine_weights) > 0) readr::write_csv(
  ck$engine_weights %>% group_by(Classifier, Engine) %>%
    summarise(mean_share = mean(Share), .groups = "drop"),
  file.path(OUT_N, "N_ridge_weight_by_imputation.csv"))
if (nrow(ck$feature_importance) > 0) readr::write_csv(
  ck$feature_importance %>% group_by(Classifier, Feature) %>%
    summarise(mean_importance = mean(Importance), .groups = "drop") %>%
    arrange(Classifier, desc(mean_importance)),
  file.path(OUT_N, "N_feature_importance.csv"))

# (5) Figure: mean and 95% CI of each method, one panel per learner
for (met in c("Cindex", "IBS")) {
  pd <- summN %>% filter(is.finite(.data[[met]]))
  if (nrow(pd) == 0) next
  p <- ggplot(pd, aes(Method, .data[[met]], colour = Method)) +
    geom_point(aes(size = Method == PROPOSED)) +
    geom_errorbar(aes(ymin = .data[[paste0(met, "_lo")]], ymax = .data[[paste0(met, "_hi")]]),
                  width = 0.2) +
    scale_size_manual(values = c(`FALSE` = 1.8, `TRUE` = 3.2), guide = "none") +
    scale_colour_manual(values = METHOD_COLS) +
    facet_wrap(~ Classifier, scales = "free_y") +
    labs(title = sprintf("MIBS - PBC natural missingness: %s",
                         ifelse(met == "Cindex", "Harrell C-index", "IBS")),
         subtitle = sprintf("Mean +/- 95%% CI over %d splits | MIBS_Ridge = proposed", N_SPLITS),
         x = NULL, y = met) +
    theme_bw(base_size = 11) +
    theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path(OUT_N, "figures", sprintf("N_%s.png", met)), p, width = 12, height = 4.8, dpi = 200)
  ggsave(file.path(OUT_N, "figures", sprintf("N_%s.pdf", met)), p, width = 12, height = 4.8)
}
writeLines(capture.output(sessionInfo()), file.path(OUT_N, "sessionInfo.txt"))
cat("\nDone. Outputs:", OUT_N, "\n")
