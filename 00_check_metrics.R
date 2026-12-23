# =============================================================================
# Multi-Imputation Bootstrap Stacking (MIBS)
# Independent checks of the performance measures (PASS / FAIL)
#
# Loads the function definitions of 02_pbc_application.R (without running its
# main loop) and recomputes each measure in an independent way:
#   T0  S(t) matrix      : values in [0, 1] and non-increasing in t
#   T1  Harrell C-index  : survival::concordance versus brute-force pair counting
#   T2  IBS              : riskRegression::Score versus a manual Graf IPCW implementation
#   T3  IBS sanity       : on simulated data the true model has a lower IBS than a random model
#   T7  kNN imputation   : no missing values left; test rows are never donors
#   T8  End-to-end       : one PBC split (B = 5); all methods and output columns present
#
# Usage: setwd("<code folder>"); source("00_check_metrics.R")  (about 2-4 minutes)
# =============================================================================

# Locate the PBC application script
cand <- c("02_pbc_application.R", file.path("Code", "02_pbc_application.R"))
SCRIPT <- cand[file.exists(cand)][1]
if (is.na(SCRIPT)) stop("02_pbc_application.R not found. Please setwd() to the code folder.")

# ---- Load only the definitions (everything before section 4, MAIN LOOP; this includes sourcing the folder R/) ----
src_lines <- readLines(SCRIPT)
stop_line <- grep("^# 4\\. MAIN LOOP", src_lines)[1]
if (is.na(stop_line)) stop("MAIN LOOP header not found - please check the script version.")
exprs <- parse(SCRIPT, keep.source = TRUE)
sr <- attr(exprs, "srcref")
for (i in seq_along(exprs)) {
  if (sr[[i]][1] >= stop_line) break
  eval(exprs[[i]], envir = globalenv())
}
cat("Loaded:", SCRIPT_VERSION, "\n\n")

RESULTS <- data.frame(test = character(0), status = character(0), detail = character(0))
check <- function(test, ok, detail) {
  ok <- isTRUE(ok)
  RESULTS[nrow(RESULTS) + 1L, ] <<- list(test, if (ok) "PASS" else "FAIL", detail)
  cat(sprintf("[%s] %-38s %s\n", if (ok) "PASS" else "FAIL", test, detail))
}

# ---- Test data: PBC complete cases, stratified 70/30, Cox model predictions ----
PBC <- load_pbc_natural()
cc  <- PBC[stats::complete.cases(PBC), ]
set.seed(2026)
i1 <- which(cc$event == 1L); i0 <- which(cc$event == 0L)
tr <- c(sample(i1, floor(0.7 * length(i1))), sample(i0, floor(0.7 * length(i0))))
dtr <- cc[tr, ]; dte <- cc[-tr, ]
fit <- survival::coxph(survival::Surv(time, event) ~ ., data = dtr, x = TRUE)
lp_tr <- as.numeric(predict(fit, newdata = dtr, type = "lp"))
lp_te <- as.numeric(predict(fit, newdata = dte, type = "lp"))
grid  <- make_time_grid(dtr$time, dtr$event)
S     <- calibrate_surv(lp_tr, dtr$time, dtr$event, lp_te, grid)
cat(sprintf("PBC complete cases: train %d, test %d (events %d)\n\n",
            nrow(dtr), nrow(dte), sum(dte$event)))

# ---- T0: S(t) matrix valid ----
check("T0 S(t) valid (0..1, non-increasing)",
      all(S >= 0 & S <= 1) && all(apply(S, 1, function(r) all(diff(r) <= 1e-10))),
      sprintf("dim %d x %d", nrow(S), ncol(S)))

# ---- T1: Harrell C — brute force ----
brute_c <- function(risk, time, event) {
  num <- 0; den <- 0; n <- length(time)
  for (i in seq_len(n)) {
    if (event[i] != 1L) next
    j <- which(time > time[i] | (time == time[i] & event == 0L))
    den <- den + length(j)
    num <- num + sum(risk[i] > risk[j]) + 0.5 * sum(risk[i] == risk[j])
  }
  num / den
}
c_lib <- compute_cindex(lp_te, dte$time, dte$event)
c_bf  <- brute_c(lp_te, dte$time, dte$event)
check("T1 Harrell C (library vs brute force)", abs(c_lib - c_bf) < 1e-8,
      sprintf("library %.6f | brute %.6f", c_lib, c_bf))
c_lib2 <- compute_cindex(round(lp_te, 1), dte$time, dte$event)   # with tied risk scores
c_bf2  <- brute_c(round(lp_te, 1), dte$time, dte$event)
check("T1b Harrell C with tied risks", abs(c_lib2 - c_bf2) < 1e-8,
      sprintf("library %.6f | brute %.6f", c_lib2, c_bf2))

# ---- T2: IBS library vs manual ----
ibs_l <- ibs_riskreg(S, grid, dte$time, dte$event)
ibs_m <- ipcw_ibs(S, grid, dte$time, dte$event)
check("T2 IBS (riskRegression vs manual)", is.finite(ibs_l) && abs(ibs_l - ibs_m) < 0.01,
      sprintf("library %.5f | manual %.5f", ibs_l, ibs_m))

# ---- T3: IBS sanity on simulated data (true model better than a random model) ----
set.seed(11); n <- 2000
x <- rnorm(n); lam <- 0.10 * exp(0.8 * x)
tt <- rexp(n, lam); cens <- pmin(rexp(n, 0.05), 20)
time <- pmin(tt, cens); event <- as.integer(tt <= cens)
gsim <- make_time_grid(time, event)
S_true <- exp(-outer(lam, gsim))                               # true S(t|x)
S_rand <- exp(-outer(0.10 * exp(0.8 * sample(x)), gsim))       # shuffled x: uninformative model
ibs_true <- ibs_riskreg(S_true, gsim, time, event); ibs_true_m <- ipcw_ibs(S_true, gsim, time, event)
ibs_rand <- ibs_riskreg(S_rand, gsim, time, event)
check("T3a IBS: true model < random model", is.finite(ibs_true) && ibs_true < ibs_rand - 0.005,
      sprintf("true %.4f | random %.4f", ibs_true, ibs_rand))
check("T3b IBS true model: library vs manual", abs(ibs_true - ibs_true_m) < 0.01,
      sprintf("library %.4f | manual %.4f", ibs_true, ibs_true_m))
c_true <- compute_cindex(log(lam), time, event); c_rand <- compute_cindex(sample(log(lam)), time, event)
check("T3c C-index: true model >> random (~0.5)", c_true > 0.6 && abs(c_rand - 0.5) < 0.05,
      sprintf("true %.3f | random %.3f", c_true, c_rand))

# ---- T7: kNN imputation ----
Xp <- PBC[, setdiff(names(PBC), c("time", "event"))]
set.seed(3); itr <- sample(nrow(Xp), floor(0.7 * nrow(Xp)))
Xtr <- Xp[itr, ]; Xte <- Xp[-itr, ]
Xte_marked <- Xte; num_col <- names(Xte)[which(colSums(is.na(Xte)) == 0 & vapply(Xte, function(v) length(unique(v)) > 2, TRUE))[1]]
kn <- knn_impute_traintest(Xtr, Xte)
check("T7a kNN: no NA left", !anyNA(kn$train) && !anyNA(kn$test),
      sprintf("train NA %d -> %d, test NA %d -> %d", sum(is.na(Xtr)), sum(is.na(kn$train)), sum(is.na(Xte)), sum(is.na(kn$test))))
check("T7b kNN: observed values unchanged",
      isTRUE(all.equal(as.matrix(kn$test)[!is.na(as.matrix(Xte))], as.numeric(as.matrix(Xte)[!is.na(as.matrix(Xte))]))),
      "observed test cells unchanged")
# add an extreme value to a test column: training imputations must not change (test rows are never donors)
if (!is.na(num_col)) {
  Xte_marked[[num_col]] <- Xte_marked[[num_col]] + 1e6
  kn2 <- knn_impute_traintest(Xtr, Xte_marked)
  check("T7c kNN: test never a donor", isTRUE(all.equal(kn$train, kn2$train)),
        sprintf("test '%s' changed, training imputations unchanged", num_col))
}

# ---- T8: end-to-end, one PBC split (small B) ----
B_BOOT <- 5L
cat("\nT8: running one PBC split (B = 5), 1-3 minutes...\n")
res <- run_one_split(PBC, 0, "natural", make_split_seed(1, "CHECK", 0, "natural"))
exp_methods <- METHOD_ORDER
got <- unique(res$Method)
check("T8a all methods present", all(exp_methods %in% got) && nrow(res) == length(exp_methods) * length(SURV_NAMES),
      sprintf("%d rows; methods: %s", nrow(res), paste(got, collapse = ", ")))
need_cols <- c("Cindex", "IBS", "IBS_manual", "Sec_imp", "Sec_level0", "Sec_meta", "Sec_total")
check("T8b all metric columns present", all(need_cols %in% names(res)),
      paste(setdiff(need_cols, names(res)), collapse = ", "))
fin <- function(v) mean(is.finite(res[[v]]))
check("T8c C-index / IBS finite (>= 90% rows)",
      min(fin("Cindex"), fin("IBS")) >= 0.9,
      sprintf("C %.0f%% IBS %.0f%%", 100 * fin("Cindex"), 100 * fin("IBS")))
ok_ibs <- is.finite(res$IBS) & is.finite(res$IBS_manual)
check("T8d IBS library vs manual (all rows)", all(abs(res$IBS[ok_ibs] - res$IBS_manual[ok_ibs]) < 0.02),
      sprintf("max |diff| %.4f", max(abs(res$IBS[ok_ibs] - res$IBS_manual[ok_ibs]))))
check("T8e ranges valid", all(res$Cindex[is.finite(res$Cindex)] > 0 & res$Cindex[is.finite(res$Cindex)] < 1) &&
        all(res$IBS[is.finite(res$IBS)] >= 0 & res$IBS[is.finite(res$IBS)] < 0.25) &&
        all(res$Sec_total[is.finite(res$Sec_total)] >= 0),
      "C in (0,1); IBS in [0, 0.25); time >= 0")
check("T8f MIBS time > MeanSI time",
      all(tapply(seq_len(nrow(res)), res$Classifier, function(ix) {
        r <- res[ix, ]; r$Sec_total[r$Method == "MIBS_Ridge"] > r$Sec_total[r$Method == "MeanSI"] })),
      "for every base learner")
cat("\n"); print(res[, c("Classifier", "Method", "Cindex", "IBS", "IBS_manual", "Sec_total")],
                 digits = 3, row.names = FALSE)

# ---- Summary ----
nf <- sum(RESULTS$status == "FAIL")
cat("\n==============================================================\n")
cat(sprintf(" %d checks: %d PASS, %d FAIL\n", nrow(RESULTS), nrow(RESULTS) - nf, nf))
if (nf == 0) cat(" ALL CHECKS PASSED.\n") else {
  cat(" FAILED:\n"); print(RESULTS[RESULTS$status == "FAIL", ], row.names = FALSE)
}
cat("==============================================================\n")
write.csv(RESULTS, "MIBS_check_results.csv", row.names = FALSE)
