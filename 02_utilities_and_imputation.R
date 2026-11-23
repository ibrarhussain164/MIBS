# =============================================================================
# Multi-Imputation Bootstrap Stacking (MIBS)
# Utilities (seeds, stratified folds, timing, parallel apply) and the imputation
# methods: mean imputation, kNN imputation and outcome-blind MICE estimated from
# training rows only.
# Sourced by 01_benchmark_study.R and 02_pbc_application.R.
# =============================================================================

make_split_seed <- function(sp, tag, rate, mech) {
  mech_off <- switch(mech, MAR = 9999L, MCAR = 19999L, 0L)
  sp * 137L + as.integer(round(rate * 1000)) + sum(utf8ToInt(tag)) + mech_off
}

make_strat_folds <- function(event, k, seed) {
  set.seed(seed)
  fid <- integer(length(event))
  for (lv in unique(event)) {
    idx <- which(event == lv)
    fid[idx] <- sample(rep_len(seq_len(k), length(idx)))
  }
  fid
}

# ---- Computation time (standalone time of each method, seconds) ----
# Each component is timed inside the process that runs it (including parallel
# workers) and the times are summed, which approximates single-core sequential time.
# Shared components (e.g. the MICE datasets) are counted in full for every method
# that needs them, so each total is the cost of running that method on its own.
tic <- function() proc.time()[["elapsed"]]

par_lapply <- function(X, FUN) {
  if (N_CORES > 1L && .Platform$OS.type == "unix") {
    parallel::mclapply(X, FUN, mc.cores = N_CORES, mc.preschedule = FALSE)
  } else lapply(X, FUN)
}

fill_with_means <- function(X, mu) {
  for (nm in names(X)) {
    ix <- is.na(X[[nm]])
    if (any(ix)) X[[nm]][ix] <- mu[[nm]]
  }
  X
}

# kNN single imputation (KNNSI comparator). Donors are training rows only and the
# outcome (time/event) is not used, so no test information leaks.
# Distance: root-mean-squared difference over features observed in both rows, after
# standardisation with training means/SDs. Continuous -> mean of k donors; binary -> mode.
knn_impute_traintest <- function(X_tr, X_te, k = KNNI_K) {
  nms <- names(X_tr)
  Xtr <- as.matrix(X_tr); Xte <- as.matrix(X_te)
  storage.mode(Xtr) <- "double"; storage.mode(Xte) <- "double"
  mu  <- colMeans(Xtr, na.rm = TRUE); mu[!is.finite(mu)] <- 0
  sdv <- apply(Xtr, 2, stats::sd, na.rm = TRUE); sdv[!is.finite(sdv) | sdv == 0] <- 1
  Otr  <- !is.na(Xtr)
  Ztr0 <- sweep(sweep(Xtr, 2, mu), 2, sdv, "/"); Ztr0[!Otr] <- 0
  binary <- apply(Xtr, 2, function(v) length(unique(v[!is.na(v)])) <= 2L)
  fill <- function(X, self) {
    Z <- sweep(sweep(X, 2, mu), 2, sdv, "/")
    out <- X
    for (i in which(rowSums(is.na(X)) > 0L)) {
      o <- !is.na(X[i, ]); miss <- which(!o)
      if (!any(o)) { out[i, miss] <- mu[miss]; next }       # fully missing row -> training means
      D   <- Otr[, o, drop = FALSE]
      dif <- (Ztr0[, o, drop = FALSE] -
                matrix(Z[i, o], nrow(Ztr0), sum(o), byrow = TRUE))^2 * D
      nsh <- rowSums(D)
      d   <- sqrt(rowSums(dif) / pmax(nsh, 1)); d[nsh == 0] <- Inf
      if (self) d[i] <- Inf                                  # a training row is never its own donor
      ord <- order(d)
      for (j in miss) {
        cand <- ord[Otr[ord, j] & is.finite(d[ord])]
        if (!length(cand)) { out[i, j] <- mu[j]; next }
        v <- Xtr[cand[seq_len(min(k, length(cand)))], j]
        out[i, j] <- if (binary[j]) as.numeric(names(which.max(table(v)))) else mean(v)
      }
    }
    out <- as.data.frame(out); names(out) <- nms; out
  }
  list(train = fill(Xtr, TRUE), test = fill(Xte, FALSE))
}

# Outcome-blind MICE: models are estimated from training rows only (test rows are
# flagged with 'ignore'); missing values in both training and test rows are imputed
impute_traintest_mice <- function(X_tr_miss, X_te_miss, engine, m = M_IMP_COMP,
                                  seed = 1, maxit = MAXIT_MICE) {
  cols <- names(X_tr_miss); n_tr <- nrow(X_tr_miss); n_te <- nrow(X_te_miss)
  mu <- colMeans(X_tr_miss, na.rm = TRUE); mu[!is.finite(mu)] <- 0
  comb <- rbind(X_tr_miss[, cols, drop = FALSE], X_te_miss[, cols, drop = FALSE])
  ign  <- c(rep(FALSE, n_tr), rep(TRUE, n_te))
  pm   <- mice::make.predictorMatrix(comb)
  run <- function(eng, s) {
    meth <- setNames(rep(eng, length(cols)), cols)
    meth[colSums(is.na(comb)) == 0] <- ""
    tryCatch(suppressMessages(suppressWarnings(
      mice::mice(comb, m = m, method = meth, predictorMatrix = pm,
                 maxit = maxit, seed = s, printFlag = FALSE, ignore = ign))),
      error = function(e) NULL)
  }
  fb <- NA_character_
  mids <- run(engine, seed)
  if (is.null(mids)) {
    for (alt in setdiff(c("pmm", "cart", "norm"), engine)) {
      mids <- run(alt, seed + 7L)
      if (!is.null(mids)) { fb <- paste0("swap_", engine, "_to_", alt); break }
    }
  }
  if (is.null(mids)) {
    return(list(train = replicate(m, fill_with_means(X_tr_miss, mu), simplify = FALSE),
                test  = replicate(m, fill_with_means(X_te_miss, mu), simplify = FALSE),
                fallback = "mice_failed_meanfill"))
  }
  get_rows <- function(i, rows) {
    out <- mice::complete(mids, i)[rows, cols, drop = FALSE]
    if (anyNA(out)) out <- fill_with_means(out, mu)
    rownames(out) <- NULL
    out
  }
  list(train = lapply(seq_len(m), get_rows, rows = seq_len(n_tr)),
       test  = lapply(seq_len(m), get_rows, rows = n_tr + seq_len(n_te)),
       fallback = fb)
}
