# =============================================================================
# Multi-Imputation Bootstrap Stacking (MIBS)
# Performance measures: conversion of risk scores to survival probabilities,
# Harrell's C-index, integrated Brier score (riskRegression::Score and an independent
# IPCW implementation) and the time grid.
# Sourced by 01_benchmark_study.R and 02_pbc_application.R.
# =============================================================================

# ---- Metrics ----
survfit_to_grid <- function(fit, newdata, times_grid) {
  n <- nrow(newdata); empty <- matrix(NA_real_, n, length(times_grid))
  tryCatch({
    sf <- survival::survfit(fit, newdata = newdata, se.fit = FALSE)
    S <- if (is.null(dim(sf$surv))) matrix(sf$surv, ncol = 1L) else sf$surv
    if (ncol(S) != n) return(empty)
    out <- matrix(1, n, length(times_grid))
    for (j in seq_along(times_grid)) {
      idx <- max(which(sf$time <= times_grid[j]), 0L)
      out[, j] <- if (idx == 0L) 1 else as.numeric(S[idx, ])
    }
    pmin(pmax(out, 0), 1)
  }, error = function(e) empty)
}

# Risk score -> S(t): Cox model Surv ~ score fitted to out-of-fold training scores (same for all methods)
calibrate_surv <- function(score_tr, time_tr, event_tr, score_te, times_grid) {
  n_te <- length(score_te); empty <- matrix(NA_real_, n_te, length(times_grid))
  d <- data.frame(score = as.numeric(score_tr), time = time_tr, event = event_tr)
  d <- d[is.finite(d$score), , drop = FALSE]
  if (nrow(d) < 5L || sum(d$event == 1L) < 2L) return(empty)
  fit <- tryCatch(survival::coxph(Surv(time, event) ~ score, data = d,
                                  ties = "efron", x = TRUE), error = function(e) NULL)
  if (is.null(fit)) return(empty)
  nd <- data.frame(score = as.numeric(score_te))
  nd$score[!is.finite(nd$score)] <- stats::median(d$score)
  survfit_to_grid(fit, nd, times_grid)
}

compute_cindex <- function(risk, time, event) {
  ok <- is.finite(risk) & is.finite(time) & time > 0
  if (sum(ok) < 5L || sum(event[ok] == 1L) < 2L) return(NA_real_)
  tryCatch(survival::concordance(
    survival::Surv(time[ok], event[ok]) ~ I(-risk[ok]))$concordance,
    error = function(e) NA_real_)
}

# IBS — MANUAL cross-check: Graf IPCW Brier score on the grid, integrated and divided by
# tau = max(times). rule = "trapezoid" (submitted version) averages the Brier scores at both
# ends of each grid interval; rule = "left" holds the Brier score at the left end of each
# interval and starts at 0 with BS(0) = 0, which is the default rule of
# riskRegression::Score (ibs.method = "left", the original Dint). Under both rules the
# interval from 0 to the first grid point contributes zero.
ipcw_ibs <- function(surv_mat, times, time_te, event_te, rule = c("trapezoid", "left")) {
  rule <- match.arg(rule)
  n <- length(time_te)
  if (n < 5L || sum(event_te == 1L) < 2L) return(NA_real_)
  if (is.null(dim(surv_mat)) || nrow(surv_mat) != n ||
      ncol(surv_mat) != length(times)) return(NA_real_)
  Gfit <- tryCatch(survival::survfit(survival::Surv(time_te, 1L - event_te) ~ 1),
                   error = function(e) NULL)
  if (is.null(Gfit)) return(NA_real_)
  G_at <- function(t) {
    idx <- max(which(Gfit$time <= t), 0L)
    if (idx == 0L) 1 else max(as.numeric(Gfit$surv[idx]), 1e-6)
  }
  bt <- rep(NA_real_, length(times))
  for (j in seq_along(times)) {
    t0 <- times[j]; S_hat <- surv_mat[, j]
    w <- rep(0, n); y <- rep(NA_real_, n)
    for (i in seq_len(n)) {
      if (!is.finite(S_hat[i])) next
      if (time_te[i] <= t0 && event_te[i] == 1L) { w[i] <- 1 / G_at(time_te[i]); y[i] <- 0 }
      else if (time_te[i] > t0) { w[i] <- 1 / G_at(t0); y[i] <- 1 }
    }
    ok <- w > 0 & is.finite(y)
    if (sum(ok) >= 2L) bt[j] <- sum(w[ok] * (y[ok] - S_hat[ok])^2) / sum(w[ok])
  }
  okb <- is.finite(bt); tau <- max(times)
  if (sum(okb) < 2L) return(NA_real_)
  b <- bt[okb]; tt <- times[okb]
  if (rule == "left") return(sum(diff(tt) * head(b, -1)) / tau)
  sum(diff(tt) * (head(b, -1) + tail(b, -1)) / 2) / tau
}

# IBS (main): riskRegression::Score (Gerds et al.)
# Predicted risk = 1 - S(t) on the same time grid; censoring = Kaplan-Meier
# (IPCW) on the test data. ipcw_ibs() above is an independent cross-check.
# ibs_method = "trapezoidal" needs a riskRegression version with the ibs.method argument;
# with an older version NA is returned.
RR_HAS_IBS_METHOD <- "ibs.method" %in% names(formals(riskRegression::Score))
ibs_riskreg <- function(surv_mat, times, time_te, event_te, ibs_method = NULL) {
  if (!is.null(ibs_method) && !RR_HAS_IBS_METHOD) return(NA_real_)
  n <- length(time_te)
  if (n < 5L || sum(event_te == 1L) < 2L) return(NA_real_)
  if (is.null(dim(surv_mat)) || nrow(surv_mat) != n ||
      ncol(surv_mat) != length(times) || anyNA(surv_mat)) return(NA_real_)
  d <- data.frame(time = as.numeric(time_te), event = as.integer(event_te))
  risk <- 1 - surv_mat
  args <- list(list(m = risk), formula = Hist(time, event) ~ 1, data = d, times = times,
               metrics = "brier", summary = "ibs", null.model = FALSE, cens.model = "km",
               conf.int = FALSE, split.method = "none", verbose = -1)
  if (!is.null(ibs_method)) args$ibs.method <- ibs_method
  sc <- tryCatch(suppressWarnings(suppressMessages(do.call(riskRegression::Score, args))),
                 error = function(e) NULL)
  if (is.null(sc) || is.null(sc$Brier$score)) return(NA_real_)
  b <- as.data.frame(sc$Brier$score)
  b <- b[as.character(b$model) == "m", , drop = FALSE]
  if (nrow(b) == 0 || is.null(b$IBS)) return(NA_real_)
  v <- b$IBS[which.max(b$times)]
  if (is.finite(v)) as.numeric(v) else NA_real_
}

# Time grid for the IBS: N_GRID equally spaced points from the earliest training event
# time to tau, the 75th percentile of the training event times.
make_time_grid <- function(time_tr, event_tr, n_grid = N_GRID) {
  ev <- time_tr[event_tr == 1L]
  if (length(ev) < 4L) ev <- time_tr
  tau  <- as.numeric(stats::quantile(ev, 0.75))
  tmin <- max(min(ev[ev > 0]), 1e-6)
  if (!is.finite(tmin) || tmin >= tau) tmin <- tau / n_grid
  seq(tmin, tau, length.out = n_grid)
}
