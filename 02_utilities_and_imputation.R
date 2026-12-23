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

# ---- Numerically coded binary and ordinal predictors (Reviewer 2, comment 2) ----
# A predictor is treated as discrete when its observed training values have at most
# DISCRETE_MAX_LEVELS distinct values. NORM can impute values between or outside these
# levels; PMM, Midastouch, CART and RF draw observed values only. discrete_check() counts
# such values; with ROUND_DISCRETE = TRUE they are set to the nearest observed level
# (sensitivity analysis; set the environment variable MIBS_ROUND_DISCRETE=1).
if (!exists("DISCRETE_MAX_LEVELS")) DISCRETE_MAX_LEVELS <- 10L
if (!exists("ROUND_DISCRETE")) ROUND_DISCRETE <- identical(Sys.getenv("MIBS_ROUND_DISCRETE"), "1")
# Revision 1: MIE-SE, KNNSI and MeanSI now use fixed seeds of their own (as MIBS and the
# single MICE engines already did), so every method gives the same result whatever the number
# of cores and whatever methods run before it. MIBS_ONLY_RESEEDED=1 recomputes only these three
# methods and merges their rows into the existing checkpoints; all other rows are left unchanged.
RESEEDED_METHODS <- c("MIE_SE", "KNNSI", "MeanSI")
if (!exists("ONLY_MIESE")) ONLY_MIESE <- identical(Sys.getenv("MIBS_ONLY_RESEEDED"), "1")

# Run expr with a fixed seed without changing the random-number stream of the caller,
# so that seeding one method does not change the results of the methods fitted after it.
with_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = globalenv())
  on.exit(if (had) assign(".Random.seed", old, envir = globalenv())
          else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
            rm(".Random.seed", envir = globalenv()))
  set.seed(seed)
  expr
}

# Replace the MIE-SE, KNNSI and MeanSI rows of an existing checkpoint by those of a
# MIBS_ONLY_RESEEDED run
# (matched on dataset, mechanism, proportion, split and base learner). The old checkpoint is
# kept in checkpoints/old/.
merge_miese_checkpoint <- function(main_ckpt, miese_results) {
  if (!file.exists(main_ckpt) || is.null(miese_results) || !nrow(miese_results)) return(invisible(FALSE))
  ck  <- readRDS(main_ckpt)
  key <- function(d) do.call(paste, lapply(c("Dataset", "MissMech", "MissRate", "Split", "Classifier"),
    function(v) if (!v %in% names(d)) rep("", nrow(d)) else
      if (is.numeric(d[[v]])) format(round(d[[v]], 6)) else as.character(d[[v]])))
  new <- miese_results[miese_results$Method %in% RESEEDED_METHODS, , drop = FALSE]
  drop <- ck$results$Method %in% RESEEDED_METHODS &
    paste(key(ck$results), ck$results$Method) %in% paste(key(new), new$Method)
  dir.create(file.path(dirname(main_ckpt), "old"), showWarnings = FALSE)
  file.copy(main_ckpt, file.path(dirname(main_ckpt), "old",
            paste0(sub("\\.rds$", "", basename(main_ckpt)), "_before_reseeded_",
                   format(Sys.time(), "%Y%m%d_%H%M%S"), ".rds")))
  ck$results <- dplyr::bind_rows(ck$results[!drop, , drop = FALSE], new)
  saveRDS(ck, main_ckpt)
  message(sprintf("MIE-SE, KNNSI and MeanSI rows replaced in %s: %d", basename(main_ckpt), sum(drop)))
  invisible(TRUE)
}

discrete_levels <- function(X_tr_miss) {
  lv <- lapply(X_tr_miss, function(v) sort(unique(v[!is.na(v)])))
  lv[vapply(lv, function(l) length(l) >= 2L && length(l) <= DISCRETE_MAX_LEVELS, logical(1))]
}

# Count (and optionally round) imputed values of discrete predictors that are not observed
# levels. 'miss' = missingness indicator of the incomplete data, same shape as X.
check_round_discrete <- function(X, miss, levels, round_values = ROUND_DISCRETE) {
  n_imp <- 0L; n_off <- 0L; n_out <- 0L
  for (nm in names(levels)) {
    ix <- which(miss[, nm]); if (!length(ix)) next
    lv <- levels[[nm]]; v <- X[[nm]][ix]
    off <- !vapply(v, function(x) any(abs(x - lv) < 1e-8), logical(1))
    n_imp <- n_imp + length(v); n_off <- n_off + sum(off)
    n_out <- n_out + sum(v < min(lv) - 1e-8 | v > max(lv) + 1e-8)
    if (round_values && any(off))
      X[[nm]][ix[off]] <- vapply(v[off], function(x) lv[which.min(abs(x - lv))], numeric(1))
  }
  list(X = X, counts = c(n_imputed = n_imp, n_not_level = n_off, n_out_of_range = n_out))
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
  lv_disc <- discrete_levels(X_tr_miss)
  miss_all <- is.na(comb[, cols, drop = FALSE])
  chk <- list()
  get_rows <- function(i, rows, part) {
    out <- mice::complete(mids, i)[rows, cols, drop = FALSE]
    if (anyNA(out)) out <- fill_with_means(out, mu)
    cr <- check_round_discrete(out, miss_all[rows, , drop = FALSE], lv_disc)
    chk[[length(chk) + 1L]] <<- data.frame(Copy = i, Part = part, t(cr$counts))
    out <- cr$X
    rownames(out) <- NULL
    out
  }
  tr_list <- lapply(seq_len(m), get_rows, rows = seq_len(n_tr), part = "train")
  te_list <- lapply(seq_len(m), get_rows, rows = n_tr + seq_len(n_te), part = "test")
  list(train = tr_list, test = te_list, fallback = fb,
       discrete_check = data.frame(do.call(rbind, chk), n_discrete_vars = length(lv_disc),
                                   rounded = ROUND_DISCRETE))
}
