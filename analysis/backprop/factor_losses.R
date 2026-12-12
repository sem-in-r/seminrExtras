# "Factor philosophy" versions of the backprop GSCA method: the objective is the variance
# explained in the indicators. Three readings, from composite to true common factor.
source("harness.R"); source("losses2.R"); source("cbsem_losses.R")
refit_ols <- function(fitter) function(d) { f <- fitter(d); net <- f$net; H <- net$X %*% f$W
  for (k in net$endogenous) { a <- which(net$sm_mask[, k]); f$B[, k] <- 0; f$B[a, k] <- solve(crossprod(H[, a, drop = FALSE]), crossprod(H[, a, drop = FALSE], H[, k])) }
  f$Lp <- cor_loadings(net, f$W); f }
# (A) Own indicators only: each construct maximises the variance it explains in its own block
#     (the measurement half of the GSCA loss). Paths are then regressions among the scores.
fit_own <- function(mm, sm) refit_ols(fit_bp(mm, sm, loss_measurement(), free_loadings = TRUE))
# (B) Reflective network: indicators are explained by their own construct AND, for outcome
#     constructs, by the score predicted from the antecedents, with one set of loadings:
#     ||X - H L'||^2 + ||X_endo - (H B) L'||^2
loss_reflective <- function() loss_sum(list(loss_measurement(), loss_item_DA()))
fit_reflective <- function(mm, sm) function(d) { f <- fit_bp(mm, sm, loss_reflective(), free_loadings = TRUE)(d)
  net <- f$net; fl <- train(net, loss_reflective(), start = start_pred(net)); f$Lp <- fl$L; f }
# (C) True common factor model with unique variances, least squares (ULS) or likelihood (ML)
fit_factor <- function(mm, sm, type) function(d) cb_fit(suppressMessages(estimate_pls(d, mm, sm)), type)
