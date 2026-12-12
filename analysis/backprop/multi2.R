# Regularised multi-outcome losses and a cross-validated loss weight, on the two real data sets
options(width=230); source("harness.R"); source("losses2.R")
gsca <- loss_sum(list(loss_structural(), loss_measurement()))
for (nm in c("mobi", "corp")) { d <- if (nm == "mobi") mobi else corp_rep; mm <- if (nm == "mobi") mobi_mms[[1]] else corp_rep_mms[[1]]; sm <- if (nm == "mobi") mobi_sm else corp_rep_sm
  options(lam_log = paste0("lam_chosen_", nm, ".txt")); unlink(getOption("lam_log"))
  fitters <- list(PLS = fit_pls(mm, sm), BP_gsca = fit_bp(mm, sm, gsca),
                  BP_tuned = fit_bp_tuned(mm, sm),
                  gsca_EA = fit_bp2(mm, sm, loss_gsca_EA(1, 1)), gsca_EA_g4 = fit_bp2(mm, sm, loss_gsca_EA(1, 4)),
                  meas_EA = fit_bp2(mm, sm, loss_meas_EA(1)),
                  gsca_DA = fit_bp2(mm, sm, loss_gsca_DA(1, 1), pred = "DA"))
  t0 <- Sys.time(); cv <- lab_cv(d, fitters, reps = 5, cores = 2); saveRDS(cv[c("DA", "EA")], paste0("multi2_", nm, ".rds"))
  cat("\n=====", nm, "| time", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
  cat("full-sample convergence / epochs:\n"); print(sapply(cv$full[-1], function(f) c(conv = f$converged, epochs = f$epochs)))
  cat("full-sample lambda chosen:", cv$full$BP_tuned$lambda, "| chosen in CV fits:\n"); lc <- read.table(getOption("lam_log")); print(table(lc$V2[lc$V1 < nrow(d)]))
  cat("full-sample paths\n"); print(round(sapply(cv$full, function(f) f$B[f$net$sm_mask]), 3))
  for (tq in c("DA", "EA")) { x <- cv[[tq]]
    cat("\n--", tq, ": indicator RMSE (all endogenous indicators)\n"); print(round(rbind(in_sample = x$rmse_in, out_of_sample = x$rmse_out, overfit_pct = 100 * (x$rmse_out / x$rmse_in - 1), p_vs_PLS = c(NA, x$p_items_vs_first)), 4))
    cat("--", tq, ": out-of-sample R2 of each outcome's scale score\n"); print(round(x$r2_out, 3))
    cat("--", tq, ": p-value vs PLS per outcome\n"); print(round(x$p_vs_first, 3)) } }
