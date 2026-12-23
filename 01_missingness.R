# =============================================================================
# Multi-Imputation Bootstrap Stacking (MIBS)
# Induced missingness for the benchmark study: mice::ampute (bycases = FALSE)
# with MAR or MCAR patterns, and a flagged fallback used only if ampute fails.
# Sourced by 01_benchmark_study.R and 02_pbc_application.R.
# =============================================================================

# Each pattern removes ceil(frac * p) variables (cyclic window); at least one
# variable is always observed. p patterns with equal frequency.
make_ampute_patterns <- function(vars, frac = AMPUTE_PATTERN_FRAC) {
  p <- length(vars)
  k <- max(1L, min(p - 1L, ceiling(frac * p)))
  pat <- matrix(1L, p, p, dimnames = list(NULL, vars))
  for (i in seq_len(p)) pat[i, ((i - 1L + 0:(k - 1L)) %% p) + 1L] <- 0L
  pat
}

# Fallback, used only if ampute fails (e.g. a constant column in a small subset):
# MAR = logistic in the other covariates, MCAR = random. The fallback is flagged.
inject_fallback <- function(X, rate, mech) {
  n <- nrow(X); p <- ncol(X); Xm <- X
  for (j in seq_len(p)) {
    if (mech == "MAR" && p > 1) {
      Xo <- scale(as.matrix(X[, -j, drop = FALSE])); Xo[!is.finite(Xo)] <- 0
      sc <- rowMeans(Xo)
      a <- tryCatch(uniroot(function(a) mean(plogis(a + log(9) * sc)) - rate,
                            c(-50, 50))$root, error = function(e) qlogis(rate))
      Xm[runif(n) < plogis(a + log(9) * sc), j] <- NA
    } else {
      Xm[sample(n, max(1L, round(rate * n))), j] <- NA
    }
  }
  Xm
}

inject_missing <- function(X, rate, mech, seed) {
  X <- as.data.frame(X)
  if (rate <= 0) return(list(X = X, fallback = FALSE))
  set.seed(seed)
  pat <- make_ampute_patterns(names(X))
  am <- tryCatch(suppressWarnings(suppressMessages(
    mice::ampute(X, prop = rate, patterns = pat, mech = mech, bycases = FALSE))),
    error = function(e) NULL)
  if (!is.null(am) && anyNA(am$amp)) {
    out <- as.data.frame(am$amp); rownames(out) <- NULL
    # safety: no column may be entirely missing
    if (all(colSums(!is.na(out)) >= 3L)) return(list(X = out, fallback = FALSE))
  }
  set.seed(seed + 99L)
  list(X = inject_fallback(X, rate, mech), fallback = TRUE)
}
