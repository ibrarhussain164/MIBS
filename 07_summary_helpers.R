# =============================================================================
# Multi-Imputation Bootstrap Stacking (MIBS)
# Summary helpers: Kendall's W with the Friedman chi-square test, mean ranks,
# IBS agreement check and computation-time summaries.
# Sourced by 01_benchmark_study.R and 02_pbc_application.R.
# =============================================================================

mean_ci <- function(x, side) {
  x <- x[is.finite(x)]; k <- length(x)
  if (k < 2L) return(NA_real_)
  mean(x) + side * stats::qt(0.975, k - 1) * stats::sd(x) / sqrt(k)
}
wilcox_p <- function(d) {
  d <- d[is.finite(d)]
  if (length(d) < 3L || all(d == 0)) return(NA_real_)
  tryCatch(suppressWarnings(stats::wilcox.test(d, mu = 0, exact = FALSE)$p.value),
           error = function(e) NA_real_)
}
# Kendall's W (methods = rows, judges = columns), with the Friedman chi-square test
kendall_w <- function(rank_mat) {
  rm <- rank_mat[, colSums(!is.na(rank_mat)) == nrow(rank_mat), drop = FALSE]
  n <- nrow(rm); m <- ncol(rm)
  if (n < 2 || m < 2) return(c(W = NA, chisq = NA, df = NA, p = NA, judges = m))
  S <- sum((rowSums(rm) - m * (n + 1) / 2)^2)
  W <- 12 * S / (m^2 * (n^3 - n))
  chisq <- m * (n - 1) * W
  c(W = W, chisq = chisq, df = n - 1, p = pchisq(chisq, n - 1, lower.tail = FALSE), judges = m)
}
# Ranks and W from one (judge x method) table. higher_better = TRUE for the C-index.
rank_block <- function(wide_mat, higher_better) {
  wide_mat <- wide_mat[rowSums(is.finite(wide_mat)) > 0, , drop = FALSE]
  if (nrow(wide_mat) < 2L || ncol(wide_mat) < 2L) return(NULL)
  rmat <- apply(wide_mat, 2, function(x) rank(if (higher_better) -x else x, na.last = "keep"))
  if (is.null(dim(rmat))) return(NULL)
  rownames(rmat) <- rownames(wide_mat)
  kw <- kendall_w(rmat)
  data.frame(Method = rownames(rmat), MeanRank = rowMeans(rmat, na.rm = TRUE),
             Kendall_W = kw[["W"]], Friedman_chisq = kw[["chisq"]], df = kw[["df"]],
             p_value = kw[["p"]], n_judges = kw[["judges"]], row.names = NULL)
}

METHOD_COLS <- c(MIBS_Ridge = "blue", MIBS_Mean = "skyblue", MIE_SE = "darkgoldenrod", PMM = "grey50",
                 RF = "lightgreen", CART = "lightpink", NORM = "orange",
                 MIDASTOUCH = "brown", KNNSI = "purple", MeanSI = "red")

# IBS check: riskRegression versus the independent implementation
ibs_agreement <- function(res, path) {
  ok <- is.finite(res$IBS) & is.finite(res$IBS_manual)
  out <- data.frame(n_rows = sum(ok),
                    correlation = if (sum(ok) > 2) stats::cor(res$IBS[ok], res$IBS_manual[ok]) else NA,
                    mean_abs_diff = if (any(ok)) mean(abs(res$IBS[ok] - res$IBS_manual[ok])) else NA,
                    max_abs_diff = if (any(ok)) max(abs(res$IBS[ok] - res$IBS_manual[ok])) else NA,
                    riskRegression_NA = sum(!is.finite(res$IBS) & is.finite(res$IBS_manual)))
  readr::write_csv(out, path)
  cat(sprintf("\nIBS check (library vs manual): r = %.4f, mean |diff| = %.5f\n",
              out$correlation, out$mean_abs_diff))
  invisible(out)
}

# Method-wise computation time summary (Sec_total = imputation + level-0 + meta/combine)
method_time_summary <- function(res, keys, path) {
  if (!all(c("Sec_imp", "Sec_level0", "Sec_meta", "Sec_total") %in% names(res))) return(invisible(NULL))
  tt <- res %>% filter(is.finite(Sec_total)) %>%
    group_by(across(all_of(c(keys, "Method")))) %>%
    summarise(n_splits = dplyr::n(),
              Sec_imp = mean(Sec_imp, na.rm = TRUE), Sec_level0 = mean(Sec_level0, na.rm = TRUE),
              Sec_meta = mean(Sec_meta, na.rm = TRUE), Sec_total = mean(Sec_total, na.rm = TRUE),
              Sec_total_sd = stats::sd(Sec_total, na.rm = TRUE), .groups = "drop") %>%
    group_by(across(all_of(keys))) %>%
    mutate(ratio_vs_MIBS_Mean = Sec_total / Sec_total[Method == "MIBS_Mean"][1],
           ratio_vs_MeanSI   = Sec_total / Sec_total[Method == "MeanSI"][1]) %>% ungroup()
  readr::write_csv(tt, path)
  invisible(tt)
}

# Revision 1 checks written next to the main results:
#  <P>_IBS_rules.csv          agreement of the IBS implementations under the same and different
#                             integration rules (Reviewer 2, comment 4)
#  <P>_level0_diagnostics.csv failed level-0 fits, median-filled cells, retained columns
#                             per base learner (Reviewer 1, comment 5)
#  <P>_discrete_check.csv     imputed values of discrete predictors that are not observed
#                             levels or lie outside the observed range, by engine (Reviewer 2, comment 2)
write_revision_checks <- function(res, dg, dc, out_dir, prefix) {
  cmp <- function(a, b, label) {
    if (!all(c(a, b) %in% names(res))) return(NULL)
    ok <- is.finite(res[[a]]) & is.finite(res[[b]])
    if (sum(ok) < 3L) return(data.frame(comparison = label, n_rows = sum(ok)))
    d <- res[[a]][ok] - res[[b]][ok]
    data.frame(comparison = label, n_rows = sum(ok), correlation = stats::cor(res[[a]][ok], res[[b]][ok]),
               mean_diff = mean(d), mean_abs_diff = mean(abs(d)), max_abs_diff = max(abs(d)))
  }
  rules <- dplyr::bind_rows(
    cmp("IBS", "IBS_manual", "riskRegression (left) vs manual (trapezoid) [submitted check]"),
    cmp("IBS", "IBS_manual_left", "riskRegression (left) vs manual (left) [same rule]"),
    cmp("IBS_trap", "IBS_manual", "riskRegression (trapezoidal) vs manual (trapezoid) [same rule]"),
    cmp("IBS_manual", "IBS_manual_left", "manual trapezoid vs manual left [rule only]"))
  readr::write_csv(rules, file.path(out_dir, paste0(prefix, "_IBS_rules.csv")))
  if (!is.null(dg) && nrow(dg) > 0) {
    readr::write_csv(dg, file.path(out_dir, paste0(prefix, "_level0_diagnostics_raw.csv")))
    s <- dg %>% group_by(Classifier) %>%
      summarise(copies = dplyr::n(),
                fits_total = sum(fits_total),
                fits_failed = sum(fits_failed_cv + fits_failed_full),
                pct_fits_failed = 100 * fits_failed / fits_total,
                pct_train_cells_median_filled = 100 * sum(cells_train_median_filled) / sum(cells_train),
                pct_test_cells_median_filled = 100 * sum(cells_test_median_filled) / sum(cells_test),
                copies_with_any_fill = sum(cells_train_median_filled + cells_test_median_filled > 0),
                cols_retained_mean = mean(cols_retained, na.rm = TRUE),
                cols_retained_min = suppressWarnings(min(cols_retained, na.rm = TRUE)),
                meta_fallbacks = sum(meta_fallback, na.rm = TRUE), .groups = "drop")
    readr::write_csv(s, file.path(out_dir, paste0(prefix, "_level0_diagnostics.csv")))
  }
  if (!is.null(dc) && nrow(dc) > 0) {
    keys <- intersect(c("Dataset", "Engine"), names(dc))
    s <- dc %>% group_by(across(all_of(keys))) %>%
      summarise(n_imputed = sum(n_imputed), n_not_level = sum(n_not_level),
                n_out_of_range = sum(n_out_of_range),
                pct_not_level = 100 * n_not_level / pmax(n_imputed, 1),
                pct_out_of_range = 100 * n_out_of_range / pmax(n_imputed, 1),
                rounded = any(rounded), .groups = "drop")
    readr::write_csv(s, file.path(out_dir, paste0(prefix, "_discrete_check.csv")))
  }
  invisible(NULL)
}

tag_df <- function(d, ...) {
  if (is.null(d) || nrow(d) == 0) return(d)
  extra <- list(...)
  for (nm in names(extra)) d[[nm]] <- extra[[nm]]
  d
}
