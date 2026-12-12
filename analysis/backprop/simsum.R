options(width=220); x <- readRDS(commandArgs(TRUE)[1]); meth <- c("PLS_modeA","PLS_modeB","BP_structural","BP_lam0.25","BP_gsca","BP_lam4","PLSc","CBSEM")
for (i in seq_len(nrow(x$cells))) { r <- x$res[[i]]; R <- length(r)
  tab <- sapply(meth, function(m) { M <- do.call(rbind, lapply(r, function(z) z[[m]])); if (is.null(M)) return(rep(NA, 7))
    P <- M[, 1:5, drop = FALSE]; ok <- nrow(M)
    c(usable = ok / R, mean_abs_bias = mean(abs(colMeans(P) - x$truth)), path_rmse = sqrt(mean(sweep(P, 2, x$truth)^2)), path_sd = sqrt(mean(apply(P, 2, var))),
      max_abs_path = max(abs(P)), weight_cos = mean(M[, "wcos"]), pred_rmse = mean(M[, "rmse"])) })
  rownames(tab) <- c("usable", "mean_abs_bias", "path_rmse", "path_sd", "max_abs_path", "weight_cos", "pred_rmse")
  cat("\n==== population:", x$cells$pop[i], " n =", x$cells$n[i], " reps =", R, " | Bayes-optimal prediction RMSE:", round(x$bayes[x$cells$pop[i]], 4), "\n"); print(round(tab, 4))
  if (x$cells$n[i] == 1000) { cat("mean path estimates (truth:", x$truth, ")\n"); print(round(sapply(meth, function(m) colMeans(do.call(rbind, lapply(r, function(z) z[[m]]))[, 1:5, drop = FALSE])), 3)) }
  # paired comparison of prediction RMSE vs PLS_modeA on reps where both exist
  pv <- sapply(meth[-1], function(m) { a <- sapply(r, function(z) if (is.null(z[[m]]) || is.null(z$PLS_modeA)) NA else z[[m]]["rmse"] - z$PLS_modeA["rmse"]); c(diff = mean(a, na.rm = TRUE), p = if (sum(!is.na(a)) > 2) t.test(a)$p.value else NA) })
  cat("prediction RMSE minus PLS_modeA (paired over replications)\n"); print(signif(pv, 3)) }
