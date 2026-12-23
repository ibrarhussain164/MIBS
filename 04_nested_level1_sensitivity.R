# =============================================================================
# Multi-Imputation Bootstrap Stacking (MIBS)
# Revision 1, Reviewer 1 comment 2: nested sensitivity analysis of the level-1 step.
#
# In the main analysis, imputation and level-0 cross-fitting are done once on all
# training rows; the ridge meta-learner then uses its own 5-fold split, and its
# pre-validated (out-of-fold) predictions are used to map MIBS scores to survival
# curves for the IBS. Outcomes of patients held out at level 1 may therefore have
# informed level-0 predictions of other patients used to train the meta-learner.
#
# Here, for each of the 5 level-1 folds, imputation (5 engines x M copies) and level-0
# cross-fitting are repeated on the other 4 folds only; the meta-learner is fitted
# there and predicts the held-out fold. The resulting fully nested out-of-fold scores
# replace the pre-validated scores in the recalibration step. Test-set risk scores are
# those of the main analysis, so the C-index is identical and only the IBS can change.
#
# Usage (from the code folder):
#   Rscript 04_nested_level1_sensitivity.R                 # PBC, 20 splits
#   MIBS_NESTED_STUDY=benchmark Rscript 04_nested_level1_sensitivity.R
#        # six benchmark datasets, MAR, 30% missing, 5 splits
# Output: surv_mibs_4_nested_level1/<study>_nested_results.csv and _summary.csv
# =============================================================================

#   In RStudio: open this file from the code folder and click "Source"; for the benchmark
#   version run Sys.setenv(MIBS_NESTED_STUDY = "benchmark") first.
STUDY <- Sys.getenv("MIBS_NESTED_STUDY", "PBC")

# ---- Code folder: found from this script's location, whatever the working directory ----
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
CODE_DIR <- .script_dir()
if (!file.exists(file.path(CODE_DIR, "02_pbc_application.R")))
  stop("02_pbc_application.R not found in ", CODE_DIR, ". Run this script from the MIBS code ",
       "folder (Code_R1), e.g. setwd(\"<path>/Code_R1\"), or in Terminal: cd <path>/Code_R1 ",
       "and then Rscript 04_nested_level1_sensitivity.R")
stopifnot(STUDY %in% c("PBC", "benchmark"))

# ---- Load settings and functions from the main script (everything before its main loop) ----
load_definitions <- function(script, header_regex) {
  src <- readLines(script)
  stop_line <- grep(header_regex, src)[1]
  if (is.na(stop_line)) stop("Main-loop header not found in ", script)
  ex <- parse(script, keep.source = TRUE); sr <- attr(ex, "srcref")
  for (i in seq_along(ex)) {
    if (sr[[i]][1] >= stop_line) break
    eval(ex[[i]], envir = globalenv())
  }
}
if (STUDY == "PBC") {
  load_definitions(file.path(CODE_DIR, "02_pbc_application.R"), "^# 4\\. MAIN LOOP")
} else {
  load_definitions(file.path(CODE_DIR, "01_benchmark_study.R"), "^# 4\\. BENCHMARK STUDY")
}
NEST_MECH  <- "MAR"; NEST_RATE <- 0.30; NEST_SPLITS_BENCH <- 5L
OUT_X <- file.path(RESULTS_ROOT, "surv_mibs_4_nested_level1")   # RESULTS_ROOT from the main script
dir.create(file.path(OUT_X, "checkpoints"), recursive = TRUE, showWarnings = FALSE)

# MIBS stacked score for one (training, prediction) pair of imputed data lists.
# imp_list[[lab]]$train / $test: lists of M imputed copies. Returns the stacked score for
# the prediction rows and the pre-validated training score, averaged over copies.
mibs_scores <- function(clf, imp_list, time_tr, event_tr, plan, foldid_l0, foldid_meta, sb) {
  tasks <- expand.grid(lab = ENG_LABS, k = seq_len(M_IMP_MIBS), stringsAsFactors = FALSE)
  l0 <- par_lapply(seq_len(nrow(tasks)), function(ti) {
    lab <- tasks$lab[ti]; k <- tasks$k[ti]
    Xtr <- imp_list[[lab]]$train[[k]]; Xpr <- imp_list[[lab]]$test[[k]]
    tryCatch({
      Z_tr <- oof_mibs_matrix(clf, Xtr, time_tr, event_tr, plan, foldid_l0, sb + 10L)
      ens  <- fit_mibs_ensemble(clf, Xtr, time_tr, event_tr, plan, sb + 20L)
      Z_pr <- predict_mibs_ensemble(ens, Xpr)
      colnames(Z_tr) <- colnames(Z_pr) <- paste0(lab, "_B", seq_along(plan))
      list(Z_tr = Z_tr, Z_pr = Z_pr)
    }, error = function(e) NULL)
  })
  n_pr <- nrow(imp_list[[ENG_LABS[1]]]$test[[1]])
  s_pr <- matrix(NA_real_, n_pr, M_IMP_MIBS); s_tr <- matrix(NA_real_, length(time_tr), M_IMP_MIBS)
  ctr <- rep(NA_real_, M_IMP_MIBS)   # mean in-sample stacked score on the training rows
  for (k in seq_len(M_IMP_MIBS)) {
    parts <- Filter(Negate(is.null), l0[tasks$k == k])
    if (!length(parts)) next
    Z_tr <- do.call(cbind, lapply(parts, `[[`, "Z_tr"))
    Z_pr <- do.call(cbind, lapply(parts, `[[`, "Z_pr"))
    mt <- fit_meta_ridge(Z_tr, time_tr, event_tr, foldid_meta)
    if (is.null(mt) || mt$n_nonzero == 0L) {
      s_tr[, k] <- rowMeans(Z_tr, na.rm = TRUE); s_pr[, k] <- rowMeans(Z_pr, na.rm = TRUE)
      ctr[k] <- mean(s_tr[, k], na.rm = TRUE)
    } else {
      s_tr[, k] <- mt$oof; s_pr[, k] <- predict_meta(mt, Z_pr)
      ctr[k] <- mean(predict_meta(mt, Z_tr), na.rm = TRUE)
    }
  }
  list(pred = rowMeans(s_pr, na.rm = TRUE), oof = rowMeans(s_tr, na.rm = TRUE),
       center = mean(ctr, na.rm = TRUE))
}

impute_all <- function(X_a, X_b, seed) {
  setNames(lapply(seq_along(IMP_ENGINES), function(j)
    impute_traintest_mice(X_a, X_b, IMP_ENGINES[j], m = M_IMP_MIBS, seed = seed + 100L * j)),
    ENG_LABS)
}

recal_slope <- function(score, time, event) {
  f <- tryCatch(survival::coxph(survival::Surv(time, event) ~ score), error = function(e) NULL)
  if (is.null(f)) NA_real_ else unname(coef(f))
}

nested_one_split <- function(df, miss_rate, mech, split_seed) {
  # Same split and missing values as run_one_split()
  set.seed(split_seed)
  i1 <- which(df$event == 1L); i0 <- which(df$event == 0L)
  tr_idx <- c(sample(i1, floor(TRAIN_FRAC * length(i1))),
              sample(i0, floor(TRAIN_FRAC * length(i0))))
  te_idx <- setdiff(seq_len(nrow(df)), tr_idx)
  feats  <- setdiff(names(df), c("time", "event"))
  X_tr0 <- df[tr_idx, feats, drop = FALSE]; rownames(X_tr0) <- NULL
  X_te0 <- df[te_idx, feats, drop = FALSE]; rownames(X_te0) <- NULL
  time_tr <- df$time[tr_idx]; event_tr <- df$event[tr_idx]
  time_te <- df$time[te_idx]; event_te <- df$event[te_idx]
  X_tr <- inject_missing(X_tr0, miss_rate, mech, split_seed + 1L)$X
  X_te <- inject_missing(X_te0, miss_rate, mech, split_seed + 2L)$X

  times_grid  <- make_time_grid(time_tr, event_tr)
  k_l0        <- max(2L, min(K_OOF, sum(event_tr == 1L)))
  k_meta      <- max(3L, min(META_FOLDS, sum(event_tr == 1L)))
  foldid_l0   <- make_strat_folds(event_tr, k_l0, split_seed + 11L)
  foldid_meta <- make_strat_folds(event_tr, k_meta, split_seed + 13L)

  imp_full <- impute_all(X_tr, X_te, split_seed)          # as in the main analysis
  # Nested: imputation of each level-1 training set (4 folds), applied to its held-out fold
  imp_nest <- lapply(seq_len(k_meta), function(v) {
    inn <- foldid_meta != v
    impute_all(X_tr[inn, , drop = FALSE], X_tr[!inn, , drop = FALSE], split_seed + 7919L * v)
  })

  out <- list()
  for (ci in seq_along(SURV_NAMES)) {
    clf <- SURV_NAMES[ci]; t0 <- tic()
    sb   <- split_seed + 1000000L * ci
    plan <- make_feature_plan(feats, B_BOOT, sb)
    std  <- mibs_scores(clf, imp_full, time_tr, event_tr, plan, foldid_l0, foldid_meta, sb)
    nested_oof <- rep(NA_real_, length(time_tr)); nested_raw <- nested_oof
    for (v in seq_len(k_meta)) {
      inn <- foldid_meta != v
      ev_in <- event_tr[inn]
      f_l0  <- make_strat_folds(ev_in, k_l0, split_seed + 11L + 101L * v)
      f_mt  <- make_strat_folds(ev_in, k_meta, split_seed + 13L + 101L * v)
      sv <- mibs_scores(clf, imp_nest[[v]], time_tr[inn], ev_in, plan, f_l0, f_mt, sb + 7L * v)
      # Scores of models fitted to different level-1 training sets have different origins
      # (a Cox linear predictor is defined up to a constant), so each held-out fold is
      # centred at the mean in-sample score of its own training set before pooling.
      nested_oof[!inn] <- sv$pred - sv$center
      nested_raw[!inn] <- sv$pred
    }
    ibs_of <- function(tr_score, te_score = std$pred) {
      S <- calibrate_surv(tr_score, time_tr, event_tr, te_score, times_grid)
      c(ibs_riskreg(S, times_grid, time_te, event_te), ipcw_ibs(S, times_grid, time_te, event_te))
    }
    # Nested: training scores centred per fold, test scores centred at the mean in-sample
    # score of the full training set, so that both are on the same origin.
    i_std <- ibs_of(std$oof); i_nst <- ibs_of(nested_oof, std$pred - std$center)
    i_raw <- ibs_of(nested_raw)
    out[[ci]] <- data.frame(
      Classifier = clf,
      Cindex_test = compute_cindex(std$pred, time_te, event_te),
      IBS_standard = i_std[1], IBS_nested = i_nst[1],
      IBS_manual_standard = i_std[2], IBS_manual_nested = i_nst[2],
      IBS_nested_uncentred = i_raw[1],
      Cindex_oof_standard = compute_cindex(std$oof, time_tr, event_tr),
      Cindex_oof_nested = compute_cindex(nested_oof, time_tr, event_tr),
      Recal_slope_standard = recal_slope(std$oof, time_tr, event_tr),
      Recal_slope_nested = recal_slope(nested_oof, time_tr, event_tr),
      Sec = tic() - t0)
  }
  dplyr::bind_rows(out)
}

# ---- Main loop ----
if (STUDY == "PBC") {
  runs <- list(list(name = "PBC", df = load_pbc_natural(), mech = "natural", rate = 0,
                    splits = seq_len(N_SPLITS), tag = "PBC_natural"))
} else {
  runs <- lapply(DATASETS_A, function(d) list(name = d$name, df = d$loader(), mech = NEST_MECH,
                                              rate = NEST_RATE, splits = seq_len(NEST_SPLITS_BENCH),
                                              tag = d$name))
}
cat("Nested level-1 sensitivity analysis:", STUDY, "| cores =", N_CORES, "\n")
all_res <- list()
for (r in runs) {
  ckpt <- file.path(OUT_X, "checkpoints", paste0(STUDY, "_", r$name, ".rds"))
  res_l <- if (file.exists(ckpt)) readRDS(ckpt) else list()
  cat(">>>", r$name, "")
  for (sp in r$splits) {
    if (!is.null(res_l[[as.character(sp)]])) { cat("~"); next }
    seed <- make_split_seed(sp, r$tag, r$rate, r$mech)    # same seeds as the main analysis
    res <- tryCatch(nested_one_split(r$df, r$rate, r$mech, seed), error = function(e) {
      message("\n  [ERR ", r$name, " sp=", sp, "] ", conditionMessage(e)); NULL })
    if (is.null(res)) { cat("x"); next }
    res_l[[as.character(sp)]] <- data.frame(Dataset = r$name, MissMech = r$mech,
                                            MissRate = r$rate, Split = sp, res)
    saveRDS(res_l, ckpt)
    cat(sprintf(".%.0fs", sum(res$Sec)))
  }
  cat("\n")
  all_res[[r$name]] <- dplyr::bind_rows(res_l)
}
resX <- dplyr::bind_rows(all_res)
readr::write_csv(resX, file.path(OUT_X, paste0(STUDY, "_nested_results.csv")))
summX <- resX %>%
  dplyr::mutate(dIBS = IBS_nested - IBS_standard) %>%
  dplyr::group_by(Classifier) %>%
  dplyr::summarise(n = dplyr::n(),
                   IBS_standard = mean(IBS_standard, na.rm = TRUE),
                   IBS_nested = mean(IBS_nested, na.rm = TRUE),
                   mean_diff = mean(dIBS, na.rm = TRUE),
                   min_diff = min(dIBS, na.rm = TRUE), max_diff = max(dIBS, na.rm = TRUE),
                   mean_abs_diff = mean(abs(dIBS), na.rm = TRUE),
                   Cindex_oof_standard = mean(Cindex_oof_standard, na.rm = TRUE),
                   Cindex_oof_nested = mean(Cindex_oof_nested, na.rm = TRUE),
                   Recal_slope_standard = mean(Recal_slope_standard, na.rm = TRUE),
                   Recal_slope_nested = mean(Recal_slope_nested, na.rm = TRUE),
                   .groups = "drop")
readr::write_csv(summX, file.path(OUT_X, paste0(STUDY, "_nested_summary.csv")))
print(as.data.frame(summX))
writeLines(capture.output(sessionInfo()), file.path(OUT_X, paste0(STUDY, "_sessionInfo.txt")))
cat("Done. Output:", OUT_X, "\n")
