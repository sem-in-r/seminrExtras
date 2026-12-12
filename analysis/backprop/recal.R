# Is the gain of the end-to-end (EA) loss just a recalibration of the prediction loadings?
# Take an ordinary PLS / GSCA fit and only re-estimate the loadings used for EA prediction by
# regressing each indicator on its construct's EA-propagated score (no retraining of weights or paths).
options(width=200); source("harness.R"); source("losses2.R")
recal_EA <- function(fitter) function(d) { f <- fitter(d); net <- f$net; H <- net$X %*% f$W
  P <- H %*% diag(as.numeric(!colnames(H) %in% net$endogenous)) %*% solve(diag(ncol(H)) - f$B); M <- endo_item_mask(net)
  f$Lp_EA <- sweep(t(net$X) %*% P, 2, pmax(colSums(P^2), 1e-12), "/") * M; f }
gsca <- loss_sum(list(loss_structural(), loss_measurement()))
for (nm in c("mobi", "corp")) { d <- if (nm == "mobi") mobi else corp_rep; mm <- if (nm == "mobi") mobi_mms[[1]] else corp_rep_mms[[1]]; sm <- if (nm == "mobi") mobi_sm else corp_rep_sm
  cv <- lab_cv(d, list(PLS = fit_pls(mm, sm), PLS_recal = recal_EA(fit_pls(mm, sm)), GSCA_recal = recal_EA(fit_bp(mm, sm, gsca))), reps = 5, cores = 1)
  cat("\n==", nm, "EA indicator RMSE\n"); print(round(rbind(in_sample = cv$EA$rmse_in, out = cv$EA$rmse_out, p_vs_PLS = c(NA, cv$EA$p_items_vs_first)), 4)); print(round(cv$EA$r2_out, 3)) }
