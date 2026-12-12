options(width=230); source("harness.R")
gsca <- loss_sum(list(loss_structural(), loss_measurement()))
for (nm in c("mobi", "corp")) { d <- if (nm == "mobi") mobi else corp_rep; mm <- if (nm == "mobi") mobi_mms[[1]] else corp_rep_mms[[1]]; sm <- if (nm == "mobi") mobi_sm else corp_rep_sm
  net <- sem_network(suppressMessages(estimate_pls(d, mm, sm))); target <- tail(net$endogenous, 1)
  omega <- setNames(as.numeric(net$endogenous == target), net$endogenous)
  fitters <- list(PLS = fit_pls(mm, sm), BP_gsca = fit_bp(mm, sm, gsca), sum_R2 = fit_bp(mm, sm, loss_structural()),
                  logdet = fit_bp(mm, sm, loss_logdet()),
                  target_only = fit_bp(mm, sm, loss_structural(omega)),
                  plspredict_DA = fit_bp(mm, sm, loss_plspredict_DA()),
                  gsca_plus_pred = fit_bp(mm, sm, loss_sum(list(gsca, loss_plspredict_DA()))),
                  items_DA_free = fit_bp(mm, sm, loss_item_DA(), free_loadings = TRUE, calibrate = "DA"),
                  items_EA_free = fit_bp(mm, sm, loss_item_EA(), free_loadings = TRUE, calibrate = "EA"))
  t0 <- Sys.time(); cv <- lab_cv(d, fitters, reps = 5); saveRDS(cv[c("DA", "EA")], paste0("multi_", nm, ".rds"))
  cat("\n=====", nm, "| target for 'target_only':", target, "| time", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
  cat("full-sample convergence / epochs:\n"); print(sapply(cv$full[-1], function(f) c(conv = f$converged, epochs = f$epochs)))
  for (tq in c("DA", "EA")) { x <- cv[[tq]]
    cat("\n--", tq, ": indicator RMSE (all endogenous indicators)\n"); print(round(rbind(in_sample = x$rmse_in, out_of_sample = x$rmse_out, overfit_pct = 100 * (x$rmse_out / x$rmse_in - 1), p_vs_PLS = c(NA, x$p_items_vs_first)), 4))
    cat("--", tq, ": out-of-sample R2 of each outcome's scale score\n"); print(round(x$r2_out, 3))
    cat("--", tq, ": p-value vs PLS per outcome\n"); print(round(x$p_vs_first, 3)) } }
