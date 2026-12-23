# =============================================================================
# Multi-Imputation Bootstrap Stacking (MIBS)
# Base learners: Cox proportional hazards (CoxPH), gradient boosting (GBM) and
# survival k-nearest neighbours (SurvKNN): fitting and prediction of risk scores.
# Sourced by 01_benchmark_study.R and 02_pbc_application.R.
# =============================================================================

surv_formula <- function(vars) {
  as.formula(paste("Surv(time, event) ~", paste(vars, collapse = " + ")))
}

fit_l0 <- function(clf, X, time, event) {
  X <- as.data.frame(X)
  if (nrow(X) < 10L || sum(event == 1L) < 3L) return(NULL)
  df <- data.frame(X, time = time, event = event, check.names = FALSE)
  f  <- surv_formula(names(X))
  tryCatch(suppressWarnings(switch(clf,
    CoxPH = {
      fit <- survival::coxph(f, data = df, ties = "efron",
                             control = survival::coxph.control(iter.max = 50))
      b <- coef(fit); b[!is.finite(b)] <- 0
      list(type = "cox", beta = b)
    },
    GBM = {
      fit <- gbm::gbm(f, data = df, distribution = "coxph",
                      n.trees = GBM_N_TREES, shrinkage = GBM_SHRINK,
                      interaction.depth = GBM_DEPTH, bag.fraction = 0.5,
                      n.minobsinnode = GBM_MINOBS, verbose = FALSE)
      list(type = "gbm", fit = fit)
    },
    SurvKNN = {
      fit <- bnnSurvival::bnnSurvival(
        f, df, k = max(1L, min(KNN_K, nrow(X) - 1L)),
        num_base_learners = 1L, num_features_per_base_learner = ncol(X),
        replace = FALSE, sample_fraction = 1)
      list(type = "knn", fit = fit)
    },
    NULL)), error = function(e) NULL)
}

predict_l0 <- function(fit, Xnew) {
  Xnew <- as.data.frame(Xnew); n <- nrow(Xnew)
  if (is.null(fit)) return(rep(NA_real_, n))
  out <- tryCatch(switch(fit$type,
    cox = drop(as.matrix(Xnew[, names(fit$beta), drop = FALSE]) %*% fit$beta),
    gbm = gbm::predict.gbm(fit$fit, newdata = Xnew, n.trees = GBM_N_TREES),
    knn = {
      S <- bnnSurvival::predictions(predict(fit$fit, Xnew))
      if (is.null(dim(S))) S <- matrix(S, nrow = n)
      -rowMeans(log(pmax(S, 1e-6)), na.rm = TRUE)
    }), error = function(e) rep(NA_real_, n))
  out <- as.numeric(out)
  if (length(out) != n) out <- rep(NA_real_, n)
  out[!is.finite(out)] <- NA_real_
  out
}
