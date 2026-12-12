# Task 4: the EA recalibration gain as a function of omitted total effects
options(width = 200); source("harness.R"); source("losses2.R")
sm_rev <- relationships(paths(from = "Image", to = c("Expectation", "Quality", "Satisfaction", "Loyalty")), paths(from = "Expectation", to = c("Quality", "Value", "Satisfaction")),
  paths(from = "Quality", to = c("Value", "Satisfaction")), paths(from = "Value", to = c("Satisfaction")), paths(from = "Satisfaction", to = c("Complaints", "Loyalty")), paths(from = "Complaints", to = "Loyalty"))
mm <- mobi_mms[[1]]
ana <- function(sm) { p <- suppressMessages(estimate_pls(mobi, mm, sm)); net <- sem_network(p); X <- net$X; nn <- nrow(X) - 1; H <- X %*% p$outer_weights; B <- p$path_coef; J <- ncol(B); cs <- colnames(B)
  Tm <- solve(diag(J) - B); t <- Tm["Image", ]; r <- drop(cor(H[, "Image"], H)); names(r) <- cs
  cres <- sapply(cs, function(k) if (k %in% net$endogenous) cov(H[, "Image"], H[, k] - H %*% B[, k]) else 0)          # covariance of Image with each structural residual
  d_formula <- drop(cres %*% Tm); M <- endo_item_mask(net); items <- rownames(M)[rowSums(M) > 0]; blk <- colnames(M)[apply(M[items, ], 1, which)]
  l <- sapply(seq_along(items), function(i) p$outer_loadings[items[i], blk[i]]); rx <- drop(cor(X[, items], H[, "Image"])); sdv <- net$sdData[items]; tk <- t[blk]
  mse_pls <- 1 - 2 * l * tk * rx + l^2 * tk^2; mse_rec <- 1 - rx^2; gain <- (rx - l * tk)^2; f <- (nn / (nn + 1))
  # direct numerical in-sample check through lab_predict
  fit <- list(W = p$outer_weights, B = B, Lp = p$outer_loadings, net = net); E <- as.matrix(mobi[, items]) - lab_predict(fit, mobi, "EA")[, items]
  list(tab = round(rbind(total_effect_model = t, cor_with_Image = r, omitted = r - t, omitted_by_formula = d_formula, cov_Image_resid = cres)[, net$endogenous], 3),
       rmse_pls_direct = sqrt(mean(E^2)), rmse_pls_formula = sqrt(mean(mse_pls * sdv^2 * f)), rmse_recal_formula = sqrt(mean(mse_rec * sdv^2 * f)),
       gain_by_block = tapply(gain * sdv^2 * f, blk, sum)[net$endogenous] / length(items), gain_total = mean(gain * sdv^2 * f),
       gain_construct_part = mean((l * (r - t)[blk])^2 * sdv^2 * f), r2_scale = NULL) }
a0 <- ana(mobi_sm); a1 <- ana(sm_rev)
for (nm in c("original", "revised")) { a <- if (nm == "original") a0 else a1; cat("\n=====", nm, "model\n"); print(a$tab)
  cat("in-sample EA RMSE of PLS: direct", round(a$rmse_pls_direct, 4), "| formula", round(a$rmse_pls_formula, 4), "| recalibrated (formula: regression of each item on the Image score)", round(a$rmse_recal_formula, 4), "\n")
  cat("MSE gain of recalibration:", round(a$gain_total, 4), "| part due to omitted construct-level total effects (l_x d_k)^2:", round(a$gain_construct_part, 4), "\n by block:"); print(round(a$gain_by_block, 4)) }
cat("\npredicted share of the in-sample recalibration gain (MSE) removed by adding Image -> Quality:", round(1 - a1$gain_total / a0$gain_total, 3), "\n")
cat("  of which Quality block:", round((a0$gain_by_block - a1$gain_by_block)["Quality"] / a0$gain_total, 3), "\n")
recal_EA <- function(fitter) function(d) { f <- fitter(d); net <- f$net; H <- net$X %*% f$W
  P <- H %*% diag(as.numeric(!colnames(H) %in% net$endogenous)) %*% solve(diag(ncol(H)) - f$B); M <- endo_item_mask(net)
  f$Lp_EA <- sweep(t(net$X) %*% P, 2, pmax(colSums(P^2), 1e-12), "/") * M; f }
cv <- lab_cv(mobi, list(PLS_orig = fit_pls(mm, mobi_sm), PLS_orig_recal = recal_EA(fit_pls(mm, mobi_sm)), PLS_rev = fit_pls(mm, sm_rev), PLS_rev_recal = recal_EA(fit_pls(mm, sm_rev))), reps = 5, cores = 1)
cat("\n10-fold x 5 CV (seed 123, as recal.R), EA indicator RMSE\n"); print(round(rbind(in_sample = cv$EA$rmse_in, out = cv$EA$rmse_out), 4))
o <- cv$EA$rmse_out^2; cat("out-of-sample share of the recalibration gain (MSE) removed by the added path:", round((o[1] - o[3]) / (o[1] - o[2]), 3), "| max |pred difference| recal orig vs recal revised (in-sample):",
  signif(max(abs(lab_predict(cv$full[[2]], mobi, "EA") - lab_predict(cv$full[[4]], mobi, "EA"))[, rowSums(endo_item_mask(cv$full[[2]]$net)) > 0]), 3), "\n")
