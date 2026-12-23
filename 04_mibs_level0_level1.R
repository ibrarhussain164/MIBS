# =============================================================================
# Multi-Imputation Bootstrap Stacking (MIBS)
# MIBS level 0 and level 1: random feature plan, event-stratified bootstrap
# learners, out-of-fold level-0 predictions, ridge Cox meta-learner with non-negative
# weights, and the share of the meta-learner weights by engine and predictor.
# Sourced by 01_benchmark_study.R and 02_pbc_application.R.
# =============================================================================

# One feature plan per base learner, shared by all engines, imputed datasets and folds
make_feature_plan <- function(feats, B, seed) {
  set.seed(seed)
  mtry <- MTRY_FUN(length(feats))
  lapply(seq_len(B), function(b) sort(sample(feats, mtry)))
}

strat_boot_idx <- function(event, seed) {
  set.seed(seed)
  unlist(lapply(split(seq_along(event), event), function(ix)
    ix[sample.int(length(ix), length(ix), replace = TRUE)]), use.names = FALSE)
}

fit_mibs_ensemble <- function(clf, X, time, event, plan, seed_base) {
  lapply(seq_along(plan), function(b) {
    idx <- strat_boot_idx(event, seed_base + b)
    fs  <- plan[[b]]
    list(feats = fs,
         fit = fit_l0(clf, X[idx, fs, drop = FALSE], time[idx], event[idx]))
  })
}

predict_mibs_ensemble <- function(ens, Xnew) {
  n <- nrow(Xnew)
  Z <- vapply(ens, function(e) predict_l0(e$fit, Xnew[, e$feats, drop = FALSE]),
              numeric(n))
  if (is.null(dim(Z))) Z <- matrix(Z, nrow = n)
  Z
}

oof_mibs_matrix <- function(clf, X, time, event, plan, foldid, seed_base) {
  Z <- matrix(NA_real_, nrow(X), length(plan))
  for (f in sort(unique(foldid))) {
    te <- which(foldid == f); tr <- which(foldid != f)
    ens <- fit_mibs_ensemble(clf, X[tr, , drop = FALSE], time[tr], event[tr],
                            plan, seed_base + 100000L * f)
    Z[te, ] <- predict_mibs_ensemble(ens, X[te, , drop = FALSE])
  }
  Z
}

oof_single <- function(clf, X, time, event, foldid) {
  s <- rep(NA_real_, nrow(X))
  for (f in sort(unique(foldid))) {
    te <- which(foldid == f); tr <- which(foldid != f)
    fit <- fit_l0(clf, X[tr, , drop = FALSE], time[tr], event[tr])
    s[te] <- predict_l0(fit, X[te, , drop = FALSE])
  }
  s
}

# One (engine, imputed dataset): out-of-fold Z_train and full-fit Z_test of the B
# bootstrap learners, plus out-of-fold and test scores of the single learner (all features).
# do_boot = FALSE -> single learner only
level0_one <- function(clf, X_tr, X_te, time_tr, event_tr, plan, foldid, sb, lab,
                       do_boot = TRUE, foldid_mie = NULL) {
  Z_tr <- NULL; Z_te <- NULL
  t0 <- tic()
  if (do_boot) {
    Z_tr <- oof_mibs_matrix(clf, X_tr, time_tr, event_tr, plan, foldid, sb + 10L)
    ens  <- fit_mibs_ensemble(clf, X_tr, time_tr, event_tr, plan, sb + 20L)
    Z_te <- predict_mibs_ensemble(ens, X_te)
    cn <- paste0(lab, "_B", seq_along(plan))
    colnames(Z_tr) <- cn; colnames(Z_te) <- cn
  }
  sec_boot <- if (do_boot) tic() - t0 else 0     # MIBS: B bootstrap learners (out-of-fold + full fit + predict)
  t1 <- tic()
  s_fit <- fit_l0(clf, X_tr, time_tr, event_tr)
  sec_full <- tic() - t1                         # full-data fit only (MIE-SE timing)
  s_oof <- oof_single(clf, X_tr, time_tr, event_tr, foldid)
  s_te  <- predict_l0(s_fit, X_te)
  sec_single <- tic() - t1                       # single-engine comparator: fit + out-of-fold + predict
  # MIE-SE (PMM datasets only): 10-fold out-of-fold level-1 predictions
  s_oof_mie <- NULL; sec_mie <- 0
  if (!is.null(foldid_mie)) {
    t2 <- tic()
    s_oof_mie <- oof_single(clf, X_tr, time_tr, event_tr, foldid_mie)
    sec_mie <- tic() - t2
  }
  list(Z_tr = Z_tr, Z_te = Z_te, s_oof = s_oof, s_te = s_te, s_oof_mie = s_oof_mie,
       sec_boot = sec_boot, sec_single = sec_single, sec_full = sec_full, sec_mie = sec_mie)
}

# Level-0 diagnostics for one imputed copy (Reviewer 1, comment 5).
# A failed level-0 fit gives an all-missing block: in Z_tr, the rows of one cross-fitting
# fold in one column; in Z_te, a whole column. Non-finite predictions from a successful
# fit are counted separately. All missing cells are later replaced by column medians.
level0_diagnostics <- function(Z_tr, Z_te, foldid) {
  bad_tr <- !is.finite(Z_tr); bad_te <- !is.finite(Z_te)
  folds  <- sort(unique(foldid))
  failed_cv <- 0L
  for (f in folds) failed_cv <- failed_cv + sum(colSums(!bad_tr[foldid == f, , drop = FALSE]) == 0L)
  failed_full <- sum(colSums(!bad_te) == 0L)
  data.frame(n_cols = ncol(Z_tr),
             fits_total = ncol(Z_tr) * (length(folds) + 1L),
             fits_failed_cv = failed_cv, fits_failed_full = failed_full,
             cells_train = length(Z_tr), cells_train_median_filled = sum(bad_tr),
             cells_test = length(Z_te), cells_test_median_filled = sum(bad_te),
             cols_retained = NA_integer_)
}

fill_cols <- function(Z, fill) {
  for (j in seq_len(ncol(Z))) {
    bad <- !is.finite(Z[, j])
    if (any(bad)) Z[bad, j] <- fill[j]
  }
  Z
}

# Ridge Cox meta-learner (alpha = 0, weights >= 0). keep = TRUE gives the pre-validated
# (out-of-fold) linear predictor 'oof', used to map scores to survival curves for the IBS.
fit_meta_ridge <- function(Z, time, event, foldid) {
  med <- apply(Z, 2, stats::median, na.rm = TRUE); med[!is.finite(med)] <- 0
  Z[!is.finite(Z)] <- NA
  Zf  <- fill_cols(Z, med)
  sds <- apply(Zf, 2, stats::sd)
  keep <- which(is.finite(sds) & sds > 1e-10 &
                  colSums(is.finite(Z)) >= 0.5 * nrow(Z))
  if (length(keep) < 2L) return(NULL)
  cv <- tryCatch(suppressWarnings(
    glmnet::cv.glmnet(Zf[, keep, drop = FALSE], survival::Surv(time, event),
                      family = "cox", alpha = 0, foldid = foldid,
                      standardize = TRUE, keep = TRUE,
                      lower.limits = if (META_NONNEG) 0 else -Inf)),
    error = function(e) NULL)
  if (is.null(cv)) return(NULL)
  beta <- as.numeric(coef(cv, s = META_LAMBDA))
  names(beta) <- colnames(Z)[keep]
  in_sample <- as.numeric(predict(cv, newx = Zf[, keep, drop = FALSE],
                                  s = META_LAMBDA, type = "link"))
  oof <- in_sample
  if (!is.null(cv$fit.preval)) {
    i_min <- which.min(abs(cv$lambda - cv[[META_LAMBDA]]))
    pv <- as.numeric(cv$fit.preval[, i_min])
    ok <- is.finite(pv)
    oof[ok] <- pv[ok]
  }
  list(cv = cv, keep = keep, med = med, beta = beta, sd_keep = sds[keep],
       n_nonzero = sum(beta != 0), lambda = cv[[META_LAMBDA]], oof = oof)
}

predict_meta <- function(meta, Znew) {
  Zf <- fill_cols(Znew, meta$med)
  as.numeric(predict(meta$cv, newx = Zf[, meta$keep, drop = FALSE],
                     s = META_LAMBDA, type = "link"))
}

# Share of the standardised ridge weights by imputation engine and by feature
meta_weight_shares <- function(meta, plan, feats) {
  if (is.null(meta) || meta$n_nonzero == 0) return(NULL)
  w <- abs(meta$beta * meta$sd_keep)
  if (sum(w) <= 0) return(NULL)
  eng <- sub("_B[0-9]+$", "", names(w))
  b   <- as.integer(sub("^.*_B", "", names(w)))
  eng_share <- tapply(w, eng, sum) / sum(w)
  fimp <- setNames(numeric(length(feats)), feats)
  for (i in seq_along(w)) {
    if (w[i] == 0) next
    fs <- plan[[b[i]]]
    fimp[fs] <- fimp[fs] + w[i] / length(fs)
  }
  fimp <- fimp / sum(fimp)
  list(engine = data.frame(Engine = names(eng_share), Share = as.numeric(eng_share)),
       feature = data.frame(Feature = feats, Importance = as.numeric(fimp)))
}
