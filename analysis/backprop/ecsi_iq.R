# ECSI with the path Image -> Quality added: the demo's full method comparison, original vs revised model
options(width = 230); source("graph_losses.R")
sm_rev <- relationships(
  paths(from = "Image",        to = c("Expectation", "Quality", "Satisfaction", "Loyalty")),
  paths(from = "Expectation",  to = c("Quality", "Value", "Satisfaction")),
  paths(from = "Quality",      to = c("Value", "Satisfaction")),
  paths(from = "Value",        to = c("Satisfaction")),
  paths(from = "Satisfaction", to = c("Complaints", "Loyalty")),
  paths(from = "Complaints",   to = "Loyalty"))
run <- function(sm) { fits <- estimate_all_methods(mobi, mobi_mms, sm); set.seed(123); chk <- check_backprop(fits); est <- compare_estimates(fits)
  set.seed(123); pred <- compare_predictions(mobi, fits, mobi_mms, sm); set.seed(123); boot <- bootstrap_methods(mobi, fits, mobi_mms, sm, nboot = 200)
  list(fits = fits, chk = chk, est = est, pred = pred, boot = boot) }
res <- list(original = run(mobi_sm), revised = run(sm_rev)); saveRDS(lapply(res, `[`, c("est", "pred", "boot")), "results/ecsi_iq.rds")
for (nm in names(res)) { r <- res[[nm]]; cat("\n\n################ ECSI,", nm, "model ################\n")
  cat("-- backprop checks\n"); print(r$chk)
  cat("-- paths\n"); print(round(r$est$paths, 3)); cat("-- R2\n"); print(round(r$est$r_squared, 3))
  if (!is.null(r$est$cbsem_fit)) { cat("-- CB-SEM fit\n"); print(round(r$est$cbsem_fit, 3)); fc <- r$est$cbsem_factor_correlations; cat("largest CB-SEM factor correlation:", round(max(abs(fc[upper.tri(fc)])), 3), "\n") }
  cat("-- prediction checks\n"); print(r$pred[c("predict_check", "backprop_always_converged", "share_unscored")])
  cat("-- DA\n"); print(round(r$pred$DA, 3)); cat("-- EA\n"); print(round(r$pred$EA, 3))
  cat("-- paired tests vs PLS Mode A: DA\n"); print(round(r$pred$loss_test_DA, 4)); cat("-- EA\n"); print(round(r$pred$loss_test_EA, 4))
  cat("-- scale-score R2 out of sample, DA\n"); print(round(r$pred$constructs_DA$scale_score_r2_out_of_sample, 3)); cat("-- overfit (in minus out), DA\n"); print(round(r$pred$constructs_DA$scale_score_r2_overfit, 3))
  cat("-- scale-score R2 out of sample, EA\n"); print(round(r$pred$constructs_EA$scale_score_r2_out_of_sample, 3))
  cat("-- bootstrap: share failed\n"); print(r$boot$share_failed); cat("-- path SE\n"); print(round(r$boot$path_se, 3)); cat("-- SE ratio vs PLS Mode A\n"); print(round(r$boot$path_se_ratio, 2)); cat("-- t\n"); print(round(r$boot$path_t, 2)) }
# Extras on the revised model: factor backprop, and is there still information in unspecified paths?
gsca <- loss_sum(list(loss_structural(), loss_measurement())); mm <- mobi_mms[[1]]
cv <- lab_cv(mobi, list(PLS = fit_pls(mm, sm_rev), composite_backprop = fit_bp(mm, sm_rev, gsca), factor_backprop = fit_factor(mm, sm_rev, "ULS"),
                        hidden3_specified = fit_graph(mm, sm_rev, 3), linear_upstream = fit_graph(mm, sm_rev, 0, "upstream")), reps = 5, cores = 4)
cat("\n\n################ revised model, further methods (10-fold x 5, all cases) ################\n")
for (tq in c("DA", "EA")) { x <- cv[[tq]]; cat("--", tq, "indicator RMSE\n"); print(round(rbind(in_sample = x$rmse_in, out_of_sample = x$rmse_out, overfit_pct = 100 * (x$rmse_out / x$rmse_in - 1), p_vs_PLS = c(NA, x$p_items_vs_first)), 4)); print(round(x$r2_out, 3)) }
fb <- cv$full$factor_backprop; cat("factor backprop: largest factor correlation", round(max(abs(fb$factor_cor[upper.tri(fb$factor_cor)])), 3), "| largest |std path|", round(max(abs(fb$B)), 2), "\n")
f <- cv$full$linear_upstream; net <- f$net; S <- net$sm_mask; add <- do.call(rbind, lapply(net$endogenous, function(k) { b <- f$nets[[k]]$beta[-1, 1]; inp <- topo_order(S)[seq_len(match(k, topo_order(S)) - 1)]; new <- !S[inp, k]; if (any(new)) data.frame(path = paste0(inp[new], " -> ", k), coefficient = round(b[new], 3)) }))
cat("remaining unspecified paths, largest first:\n"); print(head(add[order(-abs(add$coefficient)), ], 6), row.names = FALSE)
