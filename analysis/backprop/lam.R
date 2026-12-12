options(width=220); source("harness.R")
lams <- c(0, 0.05, 0.25, 1, 4, 25)
for (nm in c("mobi", "corp")) { d <- if (nm == "mobi") mobi else corp_rep; mms <- if (nm == "mobi") mobi_mms else corp_rep_mms; sm <- if (nm == "mobi") mobi_sm else corp_rep_sm
  fitters <- c(lapply(mms, function(mm) fit_pls(mm, sm)), setNames(lapply(lams, function(l) fit_bp(mms[[1]], sm, loss_sum(list(loss_structural(), loss_measurement()), c(1, l)))), paste0("lam_", lams)))
  cv <- lab_cv(d, fitters, reps = 5); saveRDS(cv[c("DA","EA")], paste0("lam_", nm, ".rds"))
  cat("\n=====", nm, ": structural + lambda * measurement; 10-fold CV x 5\n")
  print(round(rbind(DA_rmse_in = cv$DA$rmse_in, DA_rmse_out = cv$DA$rmse_out, DA_overfit_pct = 100 * (cv$DA$rmse_out / cv$DA$rmse_in - 1), DA_p_vs_first = c(NA, cv$DA$p_items_vs_first),
                    EA_rmse_out = cv$EA$rmse_out, EA_p_vs_first = c(NA, cv$EA$p_items_vs_first)), 4))
  cat("out-of-sample R2 of scale scores (DA)\n"); print(round(cv$DA$r2_out, 3)) }
