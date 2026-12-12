# Do graphs of empty constructs extract more information from the two data sets? (10-fold CV x 5)
options(width = 250); source("graph_losses.R"); gsca <- loss_sum(list(loss_structural(), loss_measurement()))
for (nm in c("corp", "mobi")) { d <- if (nm == "mobi") mobi else corp_rep; mm <- if (nm == "mobi") mobi_mms[[1]] else corp_rep_mms[[1]]; sm <- if (nm == "mobi") mobi_sm else corp_rep_sm
  fitters <- list(PLS = fit_pls(mm, sm), composite_backprop = fit_bp(mm, sm, gsca), linear_specified = fit_graph(mm, sm, 0),
                  hidden3_specified = fit_graph(mm, sm, 3), hidden8_specified = fit_graph(mm, sm, 8),
                  linear_upstream = fit_graph(mm, sm, 0, "upstream"), hidden3_upstream = fit_graph(mm, sm, 3, "upstream"),
                  items_linear = fit_item_graph(mm, sm, 0), items_hidden3 = fit_item_graph(mm, sm, 3), items_hidden3_upstream = fit_item_graph(mm, sm, 3, "upstream"))
  cv <- lab_cv(d, fitters, reps = 5, cores = 4); saveRDS(cv[c("DA", "EA")], paste0("results/graph_", nm, ".rds"))
  cat("\n=====", nm, "| gradient check of the hidden graph:", signif(max(sapply(cv$full$hidden3_specified$nets, `[[`, "grad_check")), 3), "\n")
  x <- cv$DA; cat("-- prediction from measured antecedents (DA): indicator RMSE\n"); print(round(rbind(in_sample = x$rmse_in, out_of_sample = x$rmse_out, overfit_pct = 100 * (x$rmse_out / x$rmse_in - 1), p_vs_PLS = c(NA, x$p_items_vs_first)), 4))
  cat("-- out-of-sample R2 of each outcome's scale score\n"); print(round(x$r2_out, 3)); cat("-- p-value vs PLS per outcome\n"); print(round(x$p_vs_first, 3))
  k <- 1:7; x <- cv$EA; cat("-- prediction from exogenous constructs only (EA), construct-level graphs: indicator RMSE\n"); print(round(rbind(in_sample = x$rmse_in[k], out_of_sample = x$rmse_out[k], p_vs_PLS = c(NA, x$p_items_vs_first)[k]), 4)) }
