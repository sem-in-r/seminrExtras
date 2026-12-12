options(width=250); x <- readRDS(commandArgs(TRUE)[1]); meth <- c("PLS_modeA","PLS_modeB","BP_structural","BP_lam0.25","BP_gsca","BP_lam4","BP_gsca_EA","PLSc","CBSEM")
for (i in seq_along(x$res)) { r <- x$res[[i]]; r <- r[sapply(r, is.list)]; R <- length(r); tr <- x$pops[[i]]$truth
  opt <- do.call(rbind, lapply(r, `[[`, "optimal"))
  tab <- sapply(meth, function(m) { ok <- !sapply(r, function(z) is.null(z[[m]])); M <- do.call(rbind, lapply(r[ok], function(z) z[[m]])); P <- M[, 1:5, drop = FALSE]
    c(usable = mean(ok), bias_of_median = mean(abs(apply(P, 2, median) - tr)), median_abs_error = median(abs(sweep(P, 2, tr))), path_iqr = mean(apply(P, 2, IQR)),
      weight_cos = mean(M[, "wcos"]), excess_DA_pct = 100 * mean(M[, "rmse_DA"] / opt[ok, "rmse_DA"] - 1, na.rm = TRUE), excess_EA_pct = 100 * mean(M[, "rmse_EA"] / opt[ok, "rmse_EA"] - 1, na.rm = TRUE)) })
  cat("\n====", x$cells$scenario[i], "|", x$cells$pop[i], "| n =", x$cells$n[i], "| reps", R, "| optimal RMSE DA", round(mean(opt[, 1]), 4), "EA", round(mean(opt[, 2]), 4), "\n"); print(round(tab, 4))
  d <- function(col) sapply(meth[-1], function(m) { a <- sapply(r, function(z) if (is.null(z[[m]]) || is.null(z$PLS_modeA)) NA else z[[m]][col] - z$PLS_modeA[col]); c(diff = mean(a, na.rm = TRUE), p = if (sum(!is.na(a)) > 2) t.test(a)$p.value else NA) })
  cat("RMSE minus PLS_modeA, paired over replications (each with its own test set): DA then EA\n"); print(signif(rbind(d("rmse_DA"), d("rmse_EA")), 2))
  if (x$cells$n[i] == 1000) { cat("median path estimates; reference:", round(tr, 3), "\n"); print(round(sapply(meth, function(m) apply(do.call(rbind, lapply(r, function(z) z[[m]]))[, 1:5, drop = FALSE], 2, median)), 3)) } }
