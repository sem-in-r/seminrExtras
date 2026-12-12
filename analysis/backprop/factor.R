# Indicator-variance ("factor philosophy") objectives compared with PLS and GSCA on the two data sets
options(width=230); source("factor_losses.R"); gsca <- loss_sum(list(loss_structural(), loss_measurement()))
for (nm in c("corp", "mobi")) { d <- if (nm == "mobi") mobi else corp_rep; mm <- if (nm == "mobi") mobi_mms[[1]] else corp_rep_mms[[1]]; sm <- if (nm == "mobi") mobi_sm else corp_rep_sm
  fitters <- list(PLS = fit_pls(mm, sm), composite_backprop = fit_bp(mm, sm, gsca), A_own = fit_own(mm, sm), B_reflective = fit_reflective(mm, sm),
                  factor_backprop = fit_factor(mm, sm, "ULS"), factor_backprop_ML = fit_factor(mm, sm, "ML"))
  cv <- lab_cv(d, fitters, reps = 5, cores = 4); saveRDS(cv[c("DA", "EA")], paste0("results/factor_", nm, ".rds")); full <- cv$full; net <- full$PLS$net
  cat("\n=====", nm, "\n-- standardized paths (full sample)\n")
  P <- sapply(full, function(f) f$B[net$sm_mask]); rownames(P) <- paste0(rownames(net$sm_mask)[row(net$sm_mask)[net$sm_mask]], ">", colnames(net$sm_mask)[col(net$sm_mask)[net$sm_mask]]); print(round(P, 3))
  own <- sapply(full, function(f) if (!is.null(f$Sig)) mean(f$communality) else mean(cor_loadings(net, f$W)[net$mm_mask]^2))
  r2c <- sapply(full, function(f) if (!is.null(f$Sig)) NA else { H <- net$X %*% f$W; mean(sapply(net$endogenous, function(k) 1 - sum((H[, k] - H %*% f$B[, k])^2) / sum(H[, k]^2))) })
  cat("-- variance explained (full sample)\n"); print(round(rbind(indicators_by_own_construct = own, mean_R2_of_outcome_constructs = r2c), 3))
  if (any(sapply(full, function(f) !is.null(f$Sig)))) cat("factor models: largest factor correlation ULS", round(max(abs(full$factor_backprop$factor_cor[upper.tri(full$factor_backprop$factor_cor)])), 3), "ML", round(max(abs(full$factor_backprop_ML$factor_cor[upper.tri(full$factor_backprop_ML$factor_cor)])), 3), "\n")
  for (tq in c("DA", "EA")) { x <- cv[[tq]]
    cat("\n--", tq, ": indicator RMSE, outcome indicators\n"); print(round(rbind(in_sample = x$rmse_in, out_of_sample = x$rmse_out, overfit_pct = 100 * (x$rmse_out / x$rmse_in - 1), p_vs_PLS = c(NA, x$p_items_vs_first)), 4))
    cat("--", tq, ": out-of-sample R2 of each outcome's scale score\n"); print(round(x$r2_out, 3)) } }
