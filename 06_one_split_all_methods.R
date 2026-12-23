# =============================================================================
# Multi-Imputation Bootstrap Stacking (MIBS)
# One train/test split: missingness, imputation, MIBS, MIBS-Mean, MIE-SE and the
# individual imputation methods, evaluated with every base learner.
# Sourced by 01_benchmark_study.R and 02_pbc_application.R.
# =============================================================================

# =============================================================================
# ONE TRAIN/TEST SPLIT
# =============================================================================
run_one_split <- function(df, miss_rate, mech, split_seed, only_knnsi = FALSE) {
  # only_knnsi = TRUE: run only KNNSI (adds KNNSI to splits that are otherwise complete)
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
  n_te <- nrow(X_te0)

  # --- Missingness: ampute (bycases = FALSE), separately in training and test data ---
  inj_tr <- inject_missing(X_tr0, miss_rate, mech, split_seed + 1L)
  inj_te <- inject_missing(X_te0, miss_rate, mech, split_seed + 2L)
  X_tr <- inj_tr$X; X_te <- inj_te$X
  miss_tr <- mean(is.na(X_tr)); miss_te <- mean(is.na(X_te))
  amp_fb  <- c(if (inj_tr$fallback) "ampute_fallback_train",
               if (inj_te$fallback) "ampute_fallback_test")

  # --- Imputation ---
  t_imp0 <- proc.time()[3]
  imp <- list()
  sec_eng <- setNames(rep(NA_real_, length(ENG_LABS)), ENG_LABS)   # time of each MICE engine (M_IMP_COMP datasets)
  if (!only_knnsi) for (j in seq_along(IMP_ENGINES)) {
    if (ONLY_MIESE && ENG_LABS[j] != "PMM") next   # of the MICE engines, only PMM (MIE-SE) is needed
    t_e <- tic()
    imp[[ENG_LABS[j]]] <- impute_traintest_mice(X_tr, X_te, IMP_ENGINES[j],
                                                seed = split_seed + 100L * j)
    sec_eng[[ENG_LABS[j]]] <- tic() - t_e
  }
  t_e <- tic()
  mu_tr <- colMeans(X_tr, na.rm = TRUE); mu_tr[!is.finite(mu_tr)] <- 0
  X_tr_mean <- fill_with_means(X_tr, mu_tr)
  X_te_mean <- fill_with_means(X_te, mu_tr)
  sec_meanimp <- tic() - t_e
  t_e <- tic()
  knn_si    <- knn_impute_traintest(X_tr, X_te, KNNI_K)   # kNN single imputation (training donors)
  sec_knnimp <- tic() - t_e
  # MIBS uses the first M_IMP_MIBS datasets; mice time is linear in the number of datasets,
  # so the MIBS imputation time is (M_IMP_MIBS / M_IMP_COMP) x the time of all engines
  sec_imp_mibs <- sum(sec_eng, na.rm = TRUE) * M_IMP_MIBS / M_IMP_COMP
  sec_imp <- as.numeric(proc.time()[3] - t_imp0)

  times_grid  <- make_time_grid(time_tr, event_tr)
  k_l0        <- max(2L, min(K_OOF, sum(event_tr == 1L)))
  k_meta      <- max(3L, min(META_FOLDS, sum(event_tr == 1L)))
  foldid_l0   <- make_strat_folds(event_tr, k_l0, split_seed + 11L)
  foldid_meta <- make_strat_folds(event_tr, k_meta, split_seed + 13L)
  k_mie       <- max(2L, min(MIE_SE_FOLDS, sum(event_tr == 1L)))
  foldid_mie  <- make_strat_folds(event_tr, k_mie, split_seed + 17L)   # MIE-SE level-1 folds

  eval_row <- function(clf, method, lp, tr_score, nonzero = NA_real_,
                       fb = character(0), skip_ibs = FALSE, sec = NULL) {
    # sec = c(imputation, level-0 learners, meta/combination) in seconds (metrics excluded)
    sec <- if (is.null(sec)) rep(NA_real_, 3) else as.numeric(sec)
    ibs <- rep(NA_real_, 4)
    if (!skip_ibs) {
      S <- calibrate_surv(tr_score, time_tr, event_tr, lp, times_grid)
      ibs <- c(ibs_riskreg(S, times_grid, time_te, event_te),   # main (riskRegression, left rule)
               ipcw_ibs(S, times_grid, time_te, event_te),      # independent cross-check (trapezoid)
               ipcw_ibs(S, times_grid, time_te, event_te, rule = "left"),   # same rule as riskRegression
               ibs_riskreg(S, times_grid, time_te, event_te, ibs_method = "trapezoidal"))
    }
    fb <- c(amp_fb, fb)
    data.frame(Classifier = clf, Method = method,
               Cindex = compute_cindex(lp, time_te, event_te),   # Harrell's C via survival::concordance
               IBS = ibs[1], IBS_manual = ibs[2], IBS_manual_left = ibs[3], IBS_trap = ibs[4],
               NonZero = nonzero, Fallback = as.integer(length(fb) > 0),
               FallbackType = if (length(fb)) paste(fb, collapse = "|") else NA_character_,
               n_train = length(time_tr), events_train = sum(event_tr),
               n_test = n_te, events_test = sum(event_te),
               TrainMiss = miss_tr, TestMiss = miss_te, K_OOF = K_OOF, B = B_BOOT, M_MIBS = M_IMP_MIBS, MIE_folds = MIE_SE_FOLDS, MIE_meta = "hetero",
               Sec_imp = sec[1], Sec_level0 = sec[2], Sec_meta = sec[3], Sec_total = sum(sec),
               stringsAsFactors = FALSE)
  }

  rows <- list(); eng_rows <- list(); feat_rows <- list(); diag_rows <- list()
  t_fit0 <- proc.time()[3]

  # ===== MIE-SE base layer (Aleryani et al., 2020): heterogeneous base learners =====
  # On each PMM dataset (M = 5), all three survival learners (CoxPH, GBM, SurvKNN) use
  # all features: 10-fold out-of-fold training scores (level 1) and full-fit test scores,
  # 3 x 5 = 15 columns. Only the meta-learner differs between the three blocks.
  mie_tasks <- expand.grid(clf = SURV_NAMES, k = seq_len(M_IMP_COMP), stringsAsFactors = FALSE)
  mie_base  <- if (only_knnsi || is.null(imp[["PMM"]])) list() else
    par_lapply(seq_len(nrow(mie_tasks)), function(ti) {
      c0 <- mie_tasks$clf[ti]; k <- mie_tasks$k[ti]
      set.seed(split_seed + 3000000L + ti)   # Revision 1: fixed seed per task, as for MIBS
      Xtr <- imp[["PMM"]]$train[[k]]; Xte <- imp[["PMM"]]$test[[k]]
      t0 <- tic()
      out <- tryCatch({
        f0 <- fit_l0(c0, Xtr, time_tr, event_tr)
        list(oof = oof_single(c0, Xtr, time_tr, event_tr, foldid_mie),
             te  = predict_l0(f0, Xte))
      }, error = function(e) NULL)
      if (is.null(out)) return(NULL)
      out$sec <- tic() - t0
      out
    })

  # MIE-SE row for base learner clf (block ci); its random steps use fixed seeds (Revision 1)
  mie_se_row <- function(clf, ci) {
    # (a2) MIE-SE: Multiple Imputation Ensemble with stacking (Aleryani et al., 2020),
    #      survival version. Same PMM datasets as MIBS (M = 5, maxit = 5).
    #      Heterogeneous base layer ('mie_base' above): CoxPH + GBM + SurvKNN on each PMM
    #      dataset, 10-fold out-of-fold level-1 data (15 columns). Meta-learner = the
    #      learner of this block (no ridge). Test: full-fit base scores -> meta-learner.
    #      Survival curves for the IBS: 5-fold out-of-fold scores of the meta-learner.
    okm <- vapply(mie_base, function(o) is.list(o) && length(o$oof) == length(time_tr) &&
                    length(o$te) == n_te, logical(1))
    fbp <- na.omit(imp[["PMM"]]$fallback)
    if (sum(okm) < 2L) {
      return(eval_row(clf, "MIE_SE", rep(NA_real_, n_te), NULL,
                      fb = c(fbp, "level0_failed"), skip_ibs = TRUE))
    } else {
      t_c <- tic()
      Zs_tr <- sapply(mie_base[okm], `[[`, "oof")   # level 1: 10-fold out-of-fold scores, 3 learners x M datasets
      Zs_te <- sapply(mie_base[okm], `[[`, "te")
      if (is.null(dim(Zs_te))) Zs_te <- matrix(Zs_te, nrow = n_te)
      colnames(Zs_tr) <- colnames(Zs_te) <- paste0(mie_tasks$clf[okm], "_m", mie_tasks$k[okm])
      med_tr <- apply(Zs_tr, 2, stats::median, na.rm = TRUE); med_tr[!is.finite(med_tr)] <- 0
      Zs_trf <- fill_cols(Zs_tr, med_tr); Zs_tef <- fill_cols(Zs_te, med_tr)
      # learners score on different scales -> standardise with training means/SDs (also for test)
      mu_z <- colMeans(Zs_trf); sd_z <- apply(Zs_trf, 2, stats::sd); sd_z[!is.finite(sd_z) | sd_z < 1e-10] <- 1
      Zs_trf <- as.data.frame(sweep(sweep(Zs_trf, 2, mu_z), 2, sd_z, "/"))
      Zs_tef <- as.data.frame(sweep(sweep(Zs_tef, 2, mu_z), 2, sd_z, "/"))
      ms <- with_seed(split_seed + 4000000L + ci, fit_l0(clf, Zs_trf, time_tr, event_tr))   # meta-learner = learner of this block
      lp_se <- predict_l0(ms, Zs_tef)
      if (is.null(ms) || !any(is.finite(lp_se))) {
        lp_se <- rowMeans(Zs_te, na.rm = TRUE); tr_se <- rowMeans(Zs_tr, na.rm = TRUE)
        fbp <- c(fbp, "miese_fallback_mean")
      } else {
        tr_se <- with_seed(split_seed + 5000000L + ci,
                           oof_single(clf, Zs_trf, time_tr, event_tr, foldid_meta))   # out-of-fold meta-learner scores (IBS)
      }
      nz_se <- NA_real_
      sec_se <- tic() - t_c
      return(eval_row(clf, "MIE_SE", lp_se, tr_se, nonzero = nz_se, fb = fbp,
        sec = c(sec_eng[["PMM"]], sum(vapply(mie_base[okm], function(o) o$sec, numeric(1))), sec_se)))
    }
  }

  # MeanSI row for base learner clf (block ci), with fixed seeds (Revision 1)
  mean_si_row <- function(clf, ci) {
    t_f   <- tic()
    s_fit <- with_seed(split_seed + 7000000L + ci, fit_l0(clf, X_tr_mean, time_tr, event_tr))
    m_lp  <- predict_l0(s_fit, X_te_mean)
    m_oof <- with_seed(split_seed + 7500000L + ci, oof_single(clf, X_tr_mean, time_tr, event_tr, foldid_l0))
    eval_row(clf, "MeanSI", m_lp, m_oof, sec = c(sec_meanimp, tic() - t_f, 0))
  }

  # ===== One block per base learner: CoxPH -> GBM -> SurvKNN =====
  for (ci in seq_along(SURV_NAMES)) {
    clf  <- SURV_NAMES[ci]
    sb   <- split_seed + 1000000L * ci
    # KNNSI: kNN single imputation (training donors), then the learner on all features.
    # Runs first so that a KNNSI-only run (only_knnsi = TRUE) uses identical splits and seeds.
    t_f   <- tic()
    k_fit <- with_seed(split_seed + 6000000L + ci, fit_l0(clf, knn_si$train, time_tr, event_tr))
    k_lp  <- predict_l0(k_fit, knn_si$test)
    k_oof <- with_seed(split_seed + 6500000L + ci, oof_single(clf, knn_si$train, time_tr, event_tr, foldid_l0))
    rows[[length(rows) + 1L]] <- eval_row(clf, "KNNSI", k_lp, k_oof,
                                          sec = c(sec_knnimp, tic() - t_f, 0))
    if (only_knnsi) next     # KNNSI-only run
    if (ONLY_MIESE) {        # MIBS_ONLY_RESEEDED: KNNSI (above), MIE-SE and MeanSI only
      rows[[length(rows) + 1L]] <- mie_se_row(clf, ci)
      rows[[length(rows) + 1L]] <- mean_si_row(clf, ci)
      next
    }
    plan <- make_feature_plan(feats, B_BOOT, sb)

    # Level 0: B bootstrap learners per (engine, imputed dataset); parallel, fixed seeds
    tasks <- expand.grid(lab = ENG_LABS, k = seq_len(M_IMP_COMP), stringsAsFactors = FALSE)
    l0 <- par_lapply(seq_len(nrow(tasks)), function(ti) {
      lab <- tasks$lab[ti]; k <- tasks$k[ti]
      tryCatch(level0_one(clf, imp[[lab]]$train[[k]], imp[[lab]]$test[[k]],
                          time_tr, event_tr, plan, foldid_l0, sb, lab,
                          do_boot = k <= M_IMP_MIBS),   # bootstrap learners only on the MIBS datasets
               error = function(e) NULL)
    })
    get_l0 <- function(lab, k) l0[[which(tasks$lab == lab & tasks$k == k)]]

    # (a) Single MICE engines (learner on all features, averaged over the m datasets)
    for (lab in ENG_LABS) {
      ok <- Filter(function(o) is.list(o) && !is.null(o$s_te),
                   lapply(seq_len(M_IMP_COMP), function(k) get_l0(lab, k)))
      fb <- na.omit(imp[[lab]]$fallback)
      if (length(ok) == 0L) {
        rows[[length(rows) + 1L]] <- eval_row(clf, lab, rep(NA_real_, n_te), NULL,
                                              fb = c(fb, "level0_failed"), skip_ibs = TRUE)
        next
      }
      rows[[length(rows) + 1L]] <- eval_row(
        clf, lab, rowMeans(sapply(ok, `[[`, "s_te"), na.rm = TRUE),
        rowMeans(sapply(ok, `[[`, "s_oof"), na.rm = TRUE), fb = fb,
        sec = c(sec_eng[[lab]], sum(vapply(ok, function(o) o$sec_single, numeric(1))), 0))
    }

    rows[[length(rows) + 1L]] <- mie_se_row(clf, ci)

    # (b) MeanSI
    rows[[length(rows) + 1L]] <- mean_si_row(clf, ci)

    # (c) MIBS (proposed) and MIBS-Mean (equal-weight ablation)
    r_lp <- matrix(NA_real_, n_te, M_IMP_MIBS); r_tr <- matrix(NA_real_, length(time_tr), M_IMP_MIBS)
    a_lp <- r_lp; a_tr <- r_tr; r_nz <- rep(NA_real_, M_IMP_MIBS); r_fb <- 0L
    # Level-0 time: B bootstrap learners for 5 engines x M_IMP_MIBS datasets (shared by MIBS and MIBS-Mean)
    sec_boot_mibs <- sum(vapply(ENG_LABS, function(lab) sum(vapply(seq_len(M_IMP_MIBS), function(k) {
      o <- get_l0(lab, k); if (is.list(o) && is.finite(o$sec_boot)) o$sec_boot else 0 }, numeric(1))),
      numeric(1)))
    sec_meta_ridge <- 0; sec_avg <- 0
    for (k in seq_len(M_IMP_MIBS)) {
      parts <- Filter(function(o) is.list(o) && !is.null(o$Z_tr),
                      lapply(ENG_LABS, function(lab) get_l0(lab, k)))
      if (length(parts) == 0L) next
      Z_tr <- do.call(cbind, lapply(parts, `[[`, "Z_tr"))    # n_train x 5B
      Z_te <- do.call(cbind, lapply(parts, `[[`, "Z_te"))    # n_test  x 5B
      diag_rows[[length(diag_rows) + 1L]] <- data.frame(
        Classifier = clf, Copy = k, level0_diagnostics(Z_tr, Z_te, foldid_l0))
      t_c <- tic()
      a_tr[, k] <- rowMeans(Z_tr, na.rm = TRUE)              # ablation: equal weights
      a_lp[, k] <- rowMeans(Z_te, na.rm = TRUE)
      sec_avg <- sec_avg + (tic() - t_c)
      t_c <- tic()
      mt <- fit_meta_ridge(Z_tr, time_tr, event_tr, foldid_meta)
      # columns kept by fit_meta_ridge (finite variance, at most 50% missing); NA = meta-learner failed
      diag_rows[[length(diag_rows)]]$cols_retained <- if (is.null(mt)) NA_integer_ else length(mt$keep)
      diag_rows[[length(diag_rows)]]$meta_fallback <- as.integer(is.null(mt) || mt$n_nonzero == 0L)
      if (is.null(mt) || mt$n_nonzero == 0L) {
        r_fb <- r_fb + 1L
        r_tr[, k] <- a_tr[, k]; r_lp[, k] <- a_lp[, k]
        if (!is.null(mt)) r_nz[k] <- 0
        sec_meta_ridge <- sec_meta_ridge + (tic() - t_c)
      } else {
        r_tr[, k] <- mt$oof                                  # pre-validated (out-of-fold) linear predictor
        r_lp[, k] <- predict_meta(mt, Z_te)
        sec_meta_ridge <- sec_meta_ridge + (tic() - t_c)
        r_nz[k]   <- mt$n_nonzero
        sh <- meta_weight_shares(mt, plan, feats)
        if (!is.null(sh)) {
          eng_rows[[length(eng_rows) + 1L]]   <- data.frame(Classifier = clf, Copy = k, sh$engine)
          feat_rows[[length(feat_rows) + 1L]] <- data.frame(Classifier = clf, Copy = k, sh$feature)
        }
      }
    }
    rows[[length(rows) + 1L]] <- eval_row(
      clf, PROPOSED, rowMeans(r_lp, na.rm = TRUE), rowMeans(r_tr, na.rm = TRUE),
      nonzero = mean(r_nz, na.rm = TRUE),
      fb = if (r_fb > 0) paste0("ridge_fallback_mean_x", r_fb) else character(0),
      sec = c(sec_imp_mibs, sec_boot_mibs, sec_meta_ridge))
    rows[[length(rows) + 1L]] <- eval_row(
      clf, "MIBS_Mean", rowMeans(a_lp, na.rm = TRUE), rowMeans(a_tr, na.rm = TRUE),
      sec = c(sec_imp_mibs, sec_boot_mibs, sec_avg))
  }

  out <- dplyr::bind_rows(rows)
  attr(out, "engine_weights") <- dplyr::bind_rows(eng_rows)
  attr(out, "feature_importance") <- dplyr::bind_rows(feat_rows)
  attr(out, "level0_diagnostics") <- dplyr::bind_rows(diag_rows)
  attr(out, "discrete_check") <- dplyr::bind_rows(lapply(names(imp), function(lab)
    if (is.null(imp[[lab]]$discrete_check)) NULL else
      data.frame(Engine = lab, imp[[lab]]$discrete_check)))
  attr(out, "timing") <- c(sec_imp = sec_imp, sec_fit = as.numeric(proc.time()[3] - t_fit0))
  out
}
