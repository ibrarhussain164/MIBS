# =============================================================================
# Multi-Imputation Bootstrap Stacking (MIBS)
# Benchmark study: induced missingness in six survival datasets
#
# Datasets: WHAS500, GBSG2, MGUS2, WIHS, Colon, HeartFailure (complete cases)
# Missingness: mice::ampute (bycases = FALSE), MAR and MCAR, induced separately in
#   training and test data; proportions 10% to 50%; five splits per setting.
# MIBS: M = 5 imputed datasets per engine, B = 25 bootstrap learners, K = 3 level-0
#   folds, ridge Cox meta-learner with lambda chosen by 5-fold CV.
# Comparators: single-engine MICE (M = 5), MIE-SE, kNN and mean imputation.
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
ONLY_DATASETS <- NULL    # optional subset, e.g. c("WHAS500", "GBSG2")
if (nzchar(Sys.getenv("MIBS_ONLY_DATASETS")))   # e.g. MIBS_ONLY_DATASETS=WHAS500
  ONLY_DATASETS <- strsplit(Sys.getenv("MIBS_ONLY_DATASETS"), ",")[[1]]

# --- Benchmark study ---
A_MISS_RATES <- c(0.10, 0.20, 0.30, 0.40, 0.50)   # missing proportions
A_MECHS      <- c("MAR", "MCAR")
A_N_SPLITS   <- 5L
WHAS_DROP_LOS <- !identical(Sys.getenv("MIBS_WHAS_KEEP_LOS"), "1")   # TRUE in the revised main analysis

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
OUT_A        <- file.path(RESULTS_ROOT, paste0("surv_mibs_1_datasets_R1", if (ROUND_DISCRETE) "_rounded" else "",
                                                      if (!WHAS_DROP_LOS) "_WHAS_with_los" else ""))
for (d in file.path(OUT_A, c("checkpoints", "figures"))) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# 2. DATA
# =============================================================================
make_surv_ds <- function(X_num, time, event) {
  df <- data.frame(X_num, check.names = FALSE)
  df$time  <- as.numeric(time)
  df$event <- as.integer(event)
  df <- df[complete.cases(df[, c("time", "event")]) & df$time > 0, , drop = FALSE]
  pred <- setdiff(names(df), c("time", "event"))
  pred <- pred[vapply(df[, pred, drop = FALSE], is.numeric, logical(1))]
  df <- df[, c(pred, "time", "event"), drop = FALSE]
  df <- df[stats::complete.cases(df), , drop = FALSE]     # complete cases; missing values are induced later
  sdv <- vapply(df[, pred, drop = FALSE], stats::sd, numeric(1))
  df <- df[, c(pred[is.finite(sdv) & sdv > 0], "time", "event"), drop = FALSE]
  np <- ncol(df) - 2L
  names(df)[seq_len(np)] <- make.names(names(df)[seq_len(np)], unique = TRUE)
  rownames(df) <- NULL
  df
}

load_csv <- function(filename, drop = character(0)) {
  cand <- c(file.path(PROJECT_ROOT, "data", filename),
            file.path(DATA_DIR, filename), file.path(DATA_DIR2, filename))
  fpath <- Find(file.exists, cand)
  if (is.null(fpath)) stop("CSV file not found: ", filename)
  d <- read.csv(fpath, stringsAsFactors = FALSE, na.strings = c("", "NA", "NaN", "?"))
  X <- d[, setdiff(names(d), c("time", "event", drop)), drop = FALSE]
  X <- X[, vapply(X, is.numeric, logical(1)), drop = FALSE]
  make_surv_ds(X, d$time, d$event)
}

DATASETS_A <- list(
  # Revision 1 (Reviewer 1, comment 1): length of stay (los) is not known at admission,
  # the time origin of WHAS500, and equals the survival time for 40 in-hospital deaths.
  # It is removed from the main analysis; run with the environment variable
  # MIBS_WHAS_KEEP_LOS=1 to keep it (sensitivity analysis, as in the submitted version).
  list(name = "WHAS500",      loader = function() load_csv("WHAS500.csv",
                                                           drop = if (WHAS_DROP_LOS) "los" else character(0))),
  list(name = "GBSG2",        loader = function() load_csv("GBSG2.csv")),
  list(name = "MGUS2",        loader = function() load_csv("MGUS2.csv")),
  list(name = "WIHS",         loader = function() load_csv("WIHS.csv")),
  list(name = "Colon",        loader = function() load_csv("Colon.csv")),
  list(name = "HeartFailure", loader = function() load_csv("HeartFailure.csv"))
)

# =============================================================================
# 3. FUNCTIONS (folder R/)
# =============================================================================
for (f in sort(list.files(file.path(PROJECT_ROOT, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)

# =============================================================================
# 4. BENCHMARK STUDY — SIX DATASETS
# =============================================================================
{
  cat("\n==============================================================\n")
  cat(" PART 1: 6 datasets | proposed =", PROPOSED, "\n")
  cat(" Missing (ampute, bycases = FALSE):", paste0(100 * A_MISS_RATES, "%", collapse = ","),
      "| mechs:", paste(A_MECHS, collapse = ","), "| splits:", A_N_SPLITS, "\n")
  cat(" B =", B_BOOT, "| K_OOF =", K_OOF, "| m (MIBS / competitors) =", M_IMP_MIBS, "/", M_IMP_COMP, "| cores =", N_CORES, "\n")
  cat(" Output:", OUT_A, "\n")
  cat("==============================================================\n")

  ds_list <- DATASETS_A
  if (!is.null(ONLY_DATASETS)) ds_list <- Filter(function(d) d$name %in% ONLY_DATASETS, ds_list)

  for (ds in ds_list) {
    ckpt <- file.path(OUT_A, "checkpoints", paste0(ds$name, ".rds"))
    ckpt_main <- ckpt
    if (ONLY_MIESE) {   # MIBS_ONLY_RESEEDED run: own checkpoints, merged into the main ones below
      dir.create(file.path(OUT_A, "checkpoints", "reseeded"), showWarnings = FALSE)
      ckpt <- file.path(OUT_A, "checkpoints", "reseeded", basename(ckpt_main))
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
    df <- tryCatch(ds$loader(), error = function(e) {
      message("Load fail: ", ds$name, " - ", conditionMessage(e)); NULL })
    if (is.null(df)) next
    cat(sprintf("\n>>> %s  n=%d p=%d events=%d\n", ds$name, nrow(df),
                ncol(df) - 2L, sum(df$event)))
    res_l  <- if (!is.null(prev)) list(prev$results) else list()
    eng_l  <- if (!is.null(prev)) list(prev$engine_weights) else list()
    feat_l <- if (!is.null(prev)) list(prev$feature_importance) else list()
    tim_l  <- if (!is.null(prev)) list(prev$timing) else list()
    dg_l   <- if (!is.null(prev)) list(prev$level0_diagnostics) else list()
    dc_l   <- if (!is.null(prev)) list(prev$discrete_check) else list()

    for (mech in A_MECHS) for (rate in A_MISS_RATES) {
      cat(sprintf("  [%s %d%%] ", mech, as.integer(round(100 * rate))))
      for (sp in seq_len(A_N_SPLITS)) {
        # If a split is complete except for KNNSI, run KNNSI only
        in_sp <- if (is.null(prev)) logical(0) else
          prev$results$MissMech == mech & abs(prev$results$MissRate - rate) < 1e-9 &
          prev$results$Split == sp
        done_sp <- any(in_sp)
        if (done_sp && (ONLY_MIESE || any(in_sp & prev$results$Method == "KNNSI"))) { cat("~"); next }
        seed <- make_split_seed(sp, ds$name, rate, mech)
        res <- tryCatch(run_one_split(df, rate, mech, seed, only_knnsi = done_sp && !ONLY_MIESE), error = function(e) {
          message(sprintf("\n  [ERR %s %s r=%.2f sp=%d] %s", ds$name, mech, rate, sp,
                          conditionMessage(e))); NULL })
        if (is.null(res)) { cat("x"); next }
        tm <- attr(res, "timing")
        tg <- list(Dataset = ds$name, MissMech = mech, MissRate = rate, Split = sp)
        res_l[[length(res_l) + 1L]]   <- do.call(tag_df, c(list(res), tg))
        eng_l[[length(eng_l) + 1L]]   <- do.call(tag_df, c(list(attr(res, "engine_weights")), tg))
        feat_l[[length(feat_l) + 1L]] <- do.call(tag_df, c(list(attr(res, "feature_importance")), tg))
        if (!done_sp) tim_l[[length(tim_l) + 1L]] <- data.frame(tg, sec_imp = tm[["sec_imp"]], sec_fit = tm[["sec_fit"]])
        dg_l[[length(dg_l) + 1L]] <- do.call(tag_df, c(list(attr(res, "level0_diagnostics")), tg))
        dc_l[[length(dc_l) + 1L]] <- do.call(tag_df, c(list(attr(res, "discrete_check")), tg))
        cat(sprintf("%s%.0fs", if (done_sp) "k" else ".", sum(tm)))
        saveRDS(list(results = dplyr::bind_rows(res_l),
                     engine_weights = dplyr::bind_rows(eng_l),
                     feature_importance = dplyr::bind_rows(feat_l),
                     timing = dplyr::bind_rows(tim_l),
                     level0_diagnostics = dplyr::bind_rows(dg_l),
                     discrete_check = dplyr::bind_rows(dc_l)), ckpt)
      }
      cat("\n")
    }
    if (ONLY_MIESE && file.exists(ckpt)) merge_miese_checkpoint(ckpt_main, readRDS(ckpt)$results)
  }

  # ---- Combine all checkpoints ----
  cks <- list.files(file.path(OUT_A, "checkpoints"), pattern = "\\.rds$", full.names = TRUE)
  cks <- cks[sub("\\.rds$", "", basename(cks)) %in% vapply(DATASETS_A, `[[`, "", "name")]
  allck <- lapply(cks, readRDS)
  resA  <- dplyr::bind_rows(lapply(allck, `[[`, "results"))
  engA  <- dplyr::bind_rows(lapply(allck, `[[`, "engine_weights"))
  featA <- dplyr::bind_rows(lapply(allck, `[[`, "feature_importance"))
  timA  <- dplyr::bind_rows(lapply(allck, `[[`, "timing"))
  dgA   <- dplyr::bind_rows(lapply(allck, `[[`, "level0_diagnostics"))
  dcA   <- dplyr::bind_rows(lapply(allck, `[[`, "discrete_check"))

  if (nrow(resA) > 0) {
    readr::write_csv(resA, file.path(OUT_A, "A_raw_results.csv"))
    method_time_summary(resA, c("Dataset", "Classifier"), file.path(OUT_A, "A_method_time_by_dataset.csv"))
    method_time_summary(resA, "Classifier", file.path(OUT_A, "A_method_time.csv"))
    ibs_agreement(resA, file.path(OUT_A, "A_IBS_library_vs_manual.csv"))
    readr::write_csv(timA, file.path(OUT_A, "A_timing.csv"))
    write_revision_checks(resA, dgA, dcA, OUT_A, "A")

    # (1) Dataset-level means (over splits)
    dsA <- resA %>%
      group_by(Dataset, Classifier, MissMech, MissRate, Method) %>%
      summarise(Cindex = mean(Cindex, na.rm = TRUE), IBS = mean(IBS, na.rm = TRUE),
                RidgeNonZero = mean(NonZero, na.rm = TRUE),
                fallback_rate = mean(Fallback), .groups = "drop")
    readr::write_csv(dsA, file.path(OUT_A, "A_dataset_means.csv"))

    # (2) Grand mean + 95% CI across the six datasets (not reported in the paper)
    grandA <- dsA %>%
      group_by(Classifier, MissMech, MissRate, Method) %>%
      summarise(n_datasets = sum(is.finite(Cindex)),
                Cindex_lo = mean_ci(Cindex, -1), Cindex_hi = mean_ci(Cindex, 1),
                Cindex_m = mean(Cindex, na.rm = TRUE),
                IBS_lo = mean_ci(IBS, -1), IBS_hi = mean_ci(IBS, 1),
                IBS_m = mean(IBS, na.rm = TRUE), .groups = "drop") %>%
      rename(Cindex = Cindex_m, IBS = IBS_m) %>%
      mutate(Classifier = factor(Classifier, levels = SURV_NAMES),
             Method = factor(Method, levels = METHOD_ORDER)) %>%
      arrange(Classifier, MissMech, MissRate, Method)
    readr::write_csv(grandA, file.path(OUT_A, "A_grand_means.csv"))

    # (3) Kendall's W for each learner x mechanism x proportion x measure (judges = 6 datasets)
    rk <- list()
    for (met in c("Cindex", "IBS")) {
      grp <- dsA %>% distinct(Classifier, MissMech, MissRate)
      for (g in seq_len(nrow(grp))) {
        sub <- dsA %>% semi_join(grp[g, ], by = names(grp)) %>%
          dplyr::select(Dataset, Method, val = all_of(met))
        wide <- tidyr::pivot_wider(sub, names_from = Dataset, values_from = val)
        sm <- as.matrix(wide[, -1, drop = FALSE]); rownames(sm) <- wide$Method
        rb <- rank_block(sm, identical(met, "Cindex"))
        if (!is.null(rb)) rk[[length(rk) + 1L]] <- data.frame(grp[g, ], Metric = met, rb)
      }
    }
    # Ranks need at least two datasets (e.g. not for a WHAS500-only sensitivity run)
    ranksA <- if (length(rk)) dplyr::bind_rows(rk) %>%
      mutate(Method = factor(Method, levels = METHOD_ORDER)) %>%
      arrange(Classifier, MissMech, MissRate, Metric, MeanRank) else data.frame()
    if (nrow(ranksA) > 0) readr::write_csv(ranksA, file.path(OUT_A, "A_kendall_by_setting.csv"))

    # (4) Kendall's W pooled over proportions for each learner x mechanism x measure
    #     (not reported in the paper). Judges = datasets (Demsar 2006): each dataset is
    #     averaged over proportions and splits, so that it acts as one independent judge.
    rk2 <- list()
    for (met in c("Cindex", "IBS")) for (clf in SURV_NAMES) for (mech in A_MECHS) {
      sub <- dsA %>% filter(Classifier == clf, MissMech == mech) %>%
        group_by(Dataset, Method) %>%
        summarise(val = mean(.data[[met]], na.rm = TRUE), .groups = "drop")
      if (nrow(sub) == 0) next
      wide <- tidyr::pivot_wider(sub, names_from = Dataset, values_from = val)
      sm <- as.matrix(wide[, -1, drop = FALSE]); rownames(sm) <- wide$Method
      rb <- rank_block(sm, identical(met, "Cindex"))
      if (!is.null(rb)) rk2[[length(rk2) + 1L]] <- data.frame(Classifier = clf, MissMech = mech,
                                                              Metric = met, rb)
    }
    ranksA2 <- if (length(rk2)) dplyr::bind_rows(rk2) %>%
      mutate(Method = factor(Method, levels = METHOD_ORDER)) %>%
      arrange(Classifier, MissMech, Metric, MeanRank) else data.frame()
    if (nrow(ranksA2) > 0) readr::write_csv(ranksA2, file.path(OUT_A, "A_kendall_overall_by_dataset.csv"))

    # =========================================================================
    # (4b) Kendall rank tables + LaTeX
    #   (i)  PER MISSING PROPORTION: rank table for each learner x mechanism x
    #        proportion x measure (columns = datasets, mean rank; Kendall's W,
    #        chi^2 and p in the footer). Judges = datasets.
    #   (ii) OVERALL: each dataset averaged over proportions, then rank table and
    #        Kendall's W (not reported in the paper). Judges = datasets.
    #   Output: OUT_A/latex/  (CSV + .tex files)
    # =========================================================================
    tryCatch({
      LATEX_DIR <- file.path(OUT_A, "latex")
      dir.create(LATEX_DIR, recursive = TRUE, showWarnings = FALSE)
      METRICS_ALL <- c("Cindex", "IBS")
      METHOD_DISPLAY <- c(MIBS_Ridge = "MIBS-Ridge (proposed)", MIBS_Mean = "MIBS-Mean", MIE_SE = "MIE-SE",
                          PMM = "PMM", RF = "RF", CART = "CART", NORM = "NORM",
                          MIDASTOUCH = "MIDASTOUCH", KNNSI = "kNN SI", MeanSI = "MeanSI")

      latex_preamble <- function(pt = 10) c(
        sprintf("\\documentclass[%dpt]{article}", pt),
        "\\usepackage[margin=1.5cm,a4paper]{geometry}",
        "\\usepackage{booktabs,multirow,array,graphicx}",
        "\\usepackage{amsmath}", "\\begin{document}", "")

      # Kendall's W (rows = methods, columns = datasets)
      compute_kendall_w <- function(rank_mat) {
        valid_cols <- colSums(!is.na(rank_mat)) >= 2
        valid_rows <- rowSums(!is.na(rank_mat[, valid_cols, drop = FALSE])) >= 2
        rm <- rank_mat[valid_rows, valid_cols, drop = FALSE]
        n_obj <- nrow(rm); m_j <- ncol(rm)
        out <- list(W = NA_real_, chi2 = NA_real_, df = NA_real_, p = NA_real_,
                    signif = "ns", n_obj = n_obj, m = m_j)
        if (n_obj < 2 || m_j < 2) return(out)
        S <- sum((rowSums(rm, na.rm = TRUE) - m_j * (n_obj + 1) / 2)^2)
        W <- 12 * S / (m_j^2 * (n_obj^3 - n_obj))
        chi2 <- m_j * (n_obj - 1) * W
        p <- pchisq(chi2, df = n_obj - 1, lower.tail = FALSE)
        sig <- if (p < 0.001) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
        list(W = W, chi2 = chi2, df = n_obj - 1, p = p, signif = sig, n_obj = n_obj, m = m_j)
      }

      # One rank block. rate = NA -> overall (averaged over proportions)
      make_rank_block <- function(clf, mech, rate, metric) {
        hb <- identical(metric, "Cindex")
        sub <- dsA %>% filter(Classifier == clf, MissMech == mech)
        if (!is.na(rate)) sub <- sub %>% filter(abs(MissRate - rate) < 1e-6)
        sub <- sub %>% group_by(Dataset, Method) %>%
          summarise(val = mean(.data[[metric]], na.rm = TRUE), .groups = "drop") %>%
          filter(is.finite(val))
        if (nrow(sub) < 2) return(NULL)
        wide <- tidyr::pivot_wider(sub, names_from = Dataset, values_from = val)
        datasets <- setdiff(names(wide), "Method")
        if (length(datasets) < 2) return(NULL)
        wide <- wide[match(intersect(METHOD_ORDER, wide$Method), wide$Method), , drop = FALSE]
        score_mat <- as.matrix(wide[, datasets, drop = FALSE])
        rownames(score_mat) <- as.character(wide$Method)
        rank_mat <- apply(score_mat, 2, function(x) {
          if (sum(!is.na(x)) < 2) return(rep(NA_real_, length(x)))
          rank(if (hb) -x else x, ties.method = "average", na.last = "keep")
        })
        if (is.null(dim(rank_mat))) return(NULL)
        rownames(rank_mat) <- rownames(score_mat)
        kw <- compute_kendall_w(rank_mat)
        mean_rank <- rowMeans(rank_mat, na.rm = TRUE)
        ord <- order(mean_rank, na.last = TRUE)
        list(clf = clf, mech = mech, rate = rate, metric = metric, datasets = datasets,
             rank_mat = rank_mat[ord, , drop = FALSE], mean_rank = mean_rank[ord],
             kw = kw, higher_better = hb)
      }

      method_tex <- function(m) {
        lab <- unname(METHOD_DISPLAY[as.character(m)])
        if (is.na(lab)) lab <- as.character(m)
        lab <- gsub("_", "\\_", lab, fixed = TRUE)
        if (as.character(m) == PROPOSED) paste0("\\textbf{", lab, "}") else lab
      }
      metric_tex <- function(metric) if (metric == "Cindex") "Harrell C-index" else "IBS"
      rate_lab <- function(rate) if (is.na(rate)) "all rates (dataset average)" else sprintf("%.0f\\%%", rate * 100)
      rate_tag <- function(rate) if (is.na(rate)) "overall" else sprintf("%02d", as.integer(round(rate * 100)))

      rank_block_to_latex <- function(blk) {
        if (is.null(blk)) return("")
        ds <- blk$datasets; rm <- blk$rank_mat; mr <- blk$mean_rank; kw <- blk$kw
        n_ds <- length(ds)
        ds_hdr <- paste(sprintf("\\textbf{\\rotatebox{45}{%s}}", ds), collapse = " & ")
        lines <- c("\\begin{table}[!ht]", "  \\centering",
          sprintf(paste0("  \\caption{Ranks within \\texttt{%s} (\\emph{%s}, %s, %s; %s).",
                         " Methods ordered by mean rank (best first). Cell rank~1 = best on that",
                         " dataset; \\textbf{Mean} = average rank. Footer: Kendall's $W$",
                         " (datasets as judges) with $\\chi^2$ and $p$.",
                         " $^{***}p<0.001$, $^{**}p<0.01$, $^{*}p<0.05$, ns = not significant.}"),
                  blk$clf, metric_tex(blk$metric), blk$mech, rate_lab(blk$rate),
                  if (blk$higher_better) "higher score = better" else "lower score = better"),
          sprintf("  \\label{tab:rank_%s_%s_%s_%s}", tolower(blk$clf), tolower(blk$metric),
                  tolower(blk$mech), rate_tag(blk$rate)),
          "  \\resizebox{\\linewidth}{!}{%",
          sprintf("  \\begin{tabular}{@{}cl%s@{}}", paste(rep("c", n_ds + 1L), collapse = "")),
          "  \\toprule",
          paste0("  \\textbf{\\#} & \\textbf{Method} & ", ds_hdr, " & \\textbf{Mean} \\\\"),
          "  \\midrule")
        best_col <- apply(rm, 2, function(x) suppressWarnings(min(x, na.rm = TRUE)))
        best_mean <- suppressWarnings(min(mr, na.rm = TRUE))
        for (i in seq_len(nrow(rm))) {
          cells <- vapply(seq_len(n_ds), function(j) {
            v <- rm[i, j]
            if (!is.finite(v)) return("--")
            s <- sprintf("%.1f", v)
            if (abs(v - best_col[j]) < 1e-8) paste0("\\textbf{", s, "}") else s
          }, character(1))
          ms <- if (is.finite(mr[i])) { s <- sprintf("%.2f", mr[i])
            if (abs(mr[i] - best_mean) < 1e-8) paste0("\\textbf{", s, "}") else s } else "--"
          lines <- c(lines, paste0("  ", i, " & ", method_tex(rownames(rm)[i]), " & ",
                                   paste(cells, collapse = " & "), " & ", ms, " \\\\"))
        }
        p_tex <- if (is.na(kw$p)) "$p$ = --" else if (kw$p < 0.001) "$p < 0.001$" else sprintf("$p = %.3f$", kw$p)
        w_line <- sprintf("  & Kendall's $W$ & \\multicolumn{%d}{c}{$W = %s$,\\ $\\chi^2_{%s} = %s$,\\ %s\\ %s} \\\\",
                          n_ds + 1L, ifelse(is.na(kw$W), "--", sprintf("%.4f", kw$W)),
                          ifelse(is.na(kw$df), "?", as.character(as.integer(kw$df))),
                          ifelse(is.na(kw$chi2), "--", sprintf("%.3f", kw$chi2)), p_tex, kw$signif)
        c(lines, "  \\midrule", w_line, "  \\bottomrule", "  \\end{tabular}%", "  }", "\\end{table}", "")
      }

      grand_to_latex <- function(clf, mech, metric) {
        hb <- identical(metric, "Cindex")
        sub <- grandA %>% filter(Classifier == clf, MissMech == mech) %>%
          transmute(Method = as.character(Method), MissRate, val = .data[[metric]])
        if (nrow(sub) == 0) return("")
        wide <- tidyr::pivot_wider(sub, names_from = MissRate, values_from = val)
        wide <- wide[match(intersect(METHOD_ORDER, wide$Method), wide$Method), , drop = FALSE]
        rn <- setdiff(names(wide), "Method"); rn <- rn[order(as.numeric(rn))]
        mat <- as.matrix(wide[, rn, drop = FALSE])
        best <- apply(mat, 2, function(x) if (hb) max(x, na.rm = TRUE) else min(x, na.rm = TRUE))
        lines <- c("\\begin{table}[!ht]", "  \\centering",
          sprintf("  \\caption{Grand-mean %s for \\texttt{%s} under %s (mean over datasets). Best per column in \\textbf{bold}.}",
                  metric_tex(metric), clf, mech),
          sprintf("  \\label{tab:grand_%s_%s_%s}", tolower(clf), tolower(metric), tolower(mech)),
          sprintf("  \\begin{tabular}{@{}l%s@{}}", paste(rep("c", length(rn)), collapse = "")),
          "  \\toprule",
          paste0("  \\textbf{Method} & ", paste(sprintf("\\textbf{%.0f\\%%}", as.numeric(rn) * 100), collapse = " & "), " \\\\"),
          "  \\midrule")
        for (i in seq_len(nrow(wide))) {
          cells <- vapply(seq_along(rn), function(j) {
            v <- mat[i, j]; if (!is.finite(v)) return("--")
            s <- sprintf("%.4f", v); if (abs(v - best[j]) < 1e-10) paste0("\\textbf{", s, "}") else s
          }, character(1))
          lines <- c(lines, paste0("  ", method_tex(wide$Method[i]), " & ", paste(cells, collapse = " & "), " \\\\"))
        }
        c(lines, "  \\bottomrule", "  \\end{tabular}", "\\end{table}", "")
      }

      mechs_present <- unique(as.character(dsA$MissMech))
      rates_present <- sort(unique(dsA$MissRate))
      kendall_rows <- list(); rank_rows <- list()
      for (clf in SURV_NAMES) for (mech in mechs_present) for (metric in METRICS_ALL) {
        tex_body <- character(0)
        for (rate in c(rates_present, NA)) {        # NA = overall
          blk <- make_rank_block(clf, mech, rate, metric)
          if (is.null(blk)) next
          kw <- blk$kw
          kendall_rows[[length(kendall_rows) + 1L]] <- data.frame(
            Classifier = clf, MissMech = mech,
            MissRate = if (is.na(rate)) "overall" else as.character(rate),
            Metric = metric, Kendall_W = kw$W, Chi2 = kw$chi2, df = kw$df,
            p_value = kw$p, Signif = kw$signif, n_methods = kw$n_obj, n_datasets = kw$m,
            MIBS_Ridge_mean_rank = if (PROPOSED %in% names(blk$mean_rank))
              unname(blk$mean_rank[PROPOSED]) else NA_real_,
            stringsAsFactors = FALSE)
          rank_rows[[length(rank_rows) + 1L]] <- data.frame(
            Classifier = clf, MissMech = mech,
            MissRate = if (is.na(rate)) "overall" else as.character(rate),
            Metric = metric, Method = names(blk$mean_rank),
            MeanRank = as.numeric(blk$mean_rank), Kendall_W = kw$W, stringsAsFactors = FALSE)
          tex_body <- c(tex_body, rank_block_to_latex(blk))
        }
        tex_body <- c(tex_body, grand_to_latex(clf, mech, metric))
        if (length(tex_body) > 0)
          writeLines(c(latex_preamble(9), tex_body, "\\end{document}"),
                     file.path(LATEX_DIR, sprintf("tables_%s_%s_%s.tex", clf, metric, mech)))
      }
      kendall_df <- dplyr::bind_rows(kendall_rows)
      readr::write_csv(kendall_df, file.path(LATEX_DIR, "kendall_W_summary.csv"))
      readr::write_csv(kendall_df, file.path(OUT_A, "A_kendall_W_summary.csv"))
      readr::write_csv(dplyr::bind_rows(rank_rows), file.path(LATEX_DIR, "rank_mean_all_methods.csv"))

      # Summary table: W (sig) (MIBS-Ridge mean rank), columns = rates + overall
      kendall_summary_latex <- function(metric) {
        sub <- kendall_df %>% filter(Metric == metric)
        if (nrow(sub) == 0) return("")
        cols <- c(as.character(rates_present), "overall")
        hdr <- paste(c(sprintf("\\textbf{%.0f\\%%}", rates_present * 100), "\\textbf{Overall}"), collapse = " & ")
        lines <- c("\\begin{table}[!ht]", "  \\centering",
          sprintf(paste0("  \\caption{Kendall's coefficient of concordance $W$ for within-classifier",
                         " method rankings (%s). Judges = datasets; objects = methods. Per missing",
                         " proportion and overall (dataset average over proportions). Cell: $W$",
                         " (significance) (MIBS-Ridge mean rank, 1 = best).",
                         " $^{***}p<0.001$, $^{**}p<0.01$, $^{*}p<0.05$.}"), metric_tex(metric)),
          sprintf("  \\label{tab:kendall_W_%s}", tolower(metric)),
          "  \\resizebox{\\linewidth}{!}{%",
          sprintf("  \\begin{tabular}{@{}ll%s@{}}", paste(rep("c", length(cols)), collapse = "")),
          "  \\toprule", paste0("  \\textbf{Classifier} & \\textbf{Mech} & ", hdr, " \\\\"), "  \\midrule")
        for (clf in SURV_NAMES) {
          for (mech in mechs_present) {
            cells <- vapply(cols, function(r) {
              row <- sub %>% filter(Classifier == clf, MissMech == mech, MissRate == r)
              if (nrow(row) == 0 || is.na(row$Kendall_W[1])) return("--")
              sprintf("%.3f%s (%.2f)", row$Kendall_W[1],
                      if (row$Signif[1] == "ns") "" else paste0("$^{", row$Signif[1], "}$"),
                      row$MIBS_Ridge_mean_rank[1])
            }, character(1))
            lines <- c(lines, sprintf("  %s & %s & %s \\\\", if (mech == mechs_present[1]) clf else "",
                                      mech, paste(cells, collapse = " & ")))
          }
          if (clf != SURV_NAMES[length(SURV_NAMES)]) lines <- c(lines, "  \\midrule")
        }
        c(lines, "  \\bottomrule", "  \\end{tabular}%", "  }", "\\end{table}", "")
      }
      writeLines(c(latex_preamble(10), kendall_summary_latex("Cindex"), kendall_summary_latex("IBS"),
                   "\\end{document}"), file.path(LATEX_DIR, "kendall_W_summary.tex"))

      # Main manuscript file: summary + per-rate + overall rank tables (C-index)
      main_lines <- c(latex_preamble(10), "\\section*{Kendall's $W$ summary}",
                      kendall_summary_latex("Cindex"), kendall_summary_latex("IBS"))
      for (clf in SURV_NAMES) {
        main_lines <- c(main_lines, sprintf("\\section*{%s}", clf))
        for (mech in mechs_present) {
          main_lines <- c(main_lines, sprintf("\\subsection*{%s}", mech))
          for (rate in c(rates_present, NA))
            main_lines <- c(main_lines, rank_block_to_latex(make_rank_block(clf, mech, rate, "Cindex")))
        }
      }
      writeLines(c(main_lines, "\\end{document}"), file.path(LATEX_DIR, "main_manuscript_tables.tex"))

      supp_lines <- c(latex_preamble(10), "\\section*{Supplement: grand means}")
      for (clf in SURV_NAMES) for (mech in mechs_present) for (metric in METRICS_ALL)
        supp_lines <- c(supp_lines, grand_to_latex(clf, mech, metric))
      writeLines(c(supp_lines, "\\end{document}"), file.path(LATEX_DIR, "supplement_tables.tex"))

      cat(sprintf("\nSaved Kendall tables + LaTeX: %s\n", LATEX_DIR))
      cat("  - kendall_W_summary.csv / .tex  (per rate + overall)\n")
      cat("  - tables_<Classifier>_<Metric>_<Mech>.tex  (rank tables per rate + overall + grand means)\n")
      cat("  - main_manuscript_tables.tex, supplement_tables.tex\n")
    }, error = function(e) message(">>> Kendall LaTeX section error: ", conditionMessage(e)))

    # (5) MIBS versus each method: dataset-level paired differences (Wilcoxon; not reported in the paper)
    pairedA <- dsA %>%
      dplyr::select(Dataset, Classifier, MissMech, MissRate, Method, Cindex, IBS) %>%
      tidyr::pivot_longer(c(Cindex, IBS), names_to = "Metric", values_to = "val") %>%
      group_by(Dataset, Classifier, MissMech, MissRate, Metric) %>%
      mutate(prop = val[Method == PROPOSED][1]) %>% ungroup() %>%
      filter(Method != PROPOSED, is.finite(val), is.finite(prop)) %>%
      mutate(d = ifelse(Metric == "Cindex", prop - val, val - prop))   # positive = MIBS better
    vsA <- pairedA %>%
      group_by(Classifier, MissMech, MissRate, Method, Metric) %>%
      summarise(mean_delta = mean(d), lo = mean_ci(d, -1), hi = mean_ci(d, 1),
                win_rate = mean(d > 0), wilcox_p = wilcox_p(d),
                n_datasets = dplyr::n(), .groups = "drop") %>%
      arrange(Classifier, Method, Metric, MissMech, MissRate)
    readr::write_csv(vsA, file.path(OUT_A, "A_ridge_vs_others.csv"))

    # (6) Share of ridge weight by imputation engine and feature importance
    if (nrow(engA) > 0) readr::write_csv(
      engA %>% group_by(Classifier, MissMech, MissRate, Engine) %>%
        summarise(mean_share = mean(Share), .groups = "drop"),
      file.path(OUT_A, "A_ridge_weight_by_imputation.csv"))
    if (nrow(featA) > 0) readr::write_csv(
      featA %>% group_by(Dataset, Classifier, Feature) %>%
        summarise(mean_importance = mean(Importance), .groups = "drop") %>%
        arrange(Dataset, Classifier, desc(mean_importance)),
      file.path(OUT_A, "A_feature_importance.csv"))

    # (7) Diagnostic figures: grand mean vs missing proportion; mean-rank heatmap
    for (mech in A_MECHS) for (met in c("Cindex", "IBS")) {
      pd <- grandA %>% filter(MissMech == mech, is.finite(.data[[met]]))
      if (nrow(pd) == 0) next
      p <- ggplot(pd, aes(MissRate, .data[[met]], colour = Method, group = Method)) +
        geom_line(aes(linewidth = Method == PROPOSED)) + geom_point(size = 1.6) +
        scale_linewidth_manual(values = c(`FALSE` = 0.6, `TRUE` = 1.5), guide = "none") +
        scale_colour_manual(values = METHOD_COLS) +
        scale_x_continuous(labels = scales::percent_format(accuracy = 1), breaks = A_MISS_RATES) +
        facet_wrap(~ Classifier, scales = "free_y") +
        labs(title = sprintf("MIBS - %s (%s, ampute bycases = FALSE, train + test)",
                             ifelse(met == "Cindex", "Harrell C-index", "IBS"), mech),
             subtitle = "Grand mean over 6 datasets | MIBS_Ridge bold",
             x = "Missing cells", y = met) +
        theme_bw(base_size = 11) +
        theme(legend.position = "bottom", legend.title = element_blank())
      ggsave(file.path(OUT_A, "figures", sprintf("A_%s_%s.png", met, tolower(mech))),
             p, width = 13, height = 5.5, dpi = 200)
      ggsave(file.path(OUT_A, "figures", sprintf("A_%s_%s.pdf", met, tolower(mech))),
             p, width = 13, height = 5.5)
    }
    if (nrow(ranksA) > 0) {
      p <- ggplot(ranksA, aes(factor(MissRate), Method, fill = MeanRank)) +
        geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.1f", MeanRank)), size = 2.6) +
        scale_fill_gradient(low = "steelblue", high = "white") +
        facet_grid(Metric + MissMech ~ Classifier) +
        labs(title = "Mean rank over 6 datasets (1 = best)", x = "Missing rate", y = NULL) +
        theme_bw(base_size = 9)
      ggsave(file.path(OUT_A, "figures", "A_mean_rank_heatmap.png"), p,
             width = 12, height = 10, dpi = 200)
    }
    writeLines(capture.output(sessionInfo()), file.path(OUT_A, "sessionInfo.txt"))
    cat("\nPART 1 done. Outputs:", OUT_A, "\n")
  }
}

cat("\nAll done.\n")
