# Audit follow-up: losses that leave some paths unidentified (log-det, target-only) are refitted with
# per-equation OLS paths on their own scores before direct-antecedent (DA) prediction, so the DA
# comparison tests the composites these losses produce rather than arbitrary path values.
options(width=230); source("harness.R"); source("losses2.R")
refit_ols <- function(fitter) function(d) { f <- fitter(d); net <- f$net; X <- net$X; H <- X %*% f$W
  for (k in net$endogenous) { a <- which(net$sm_mask[, k]); f$B[, k] <- 0; f$B[a, k] <- solve(crossprod(H[, a, drop = FALSE]), crossprod(H[, a, drop = FALSE], H[, k])) }
  f$Lp <- cor_loadings(net, f$W); f }
for (nm in c("mobi", "corp")) { d <- if (nm == "mobi") mobi else corp_rep; mm <- if (nm == "mobi") mobi_mms[[1]] else corp_rep_mms[[1]]; sm <- if (nm == "mobi") mobi_sm else corp_rep_sm
  net <- sem_network(suppressMessages(estimate_pls(d, mm, sm))); target <- tail(net$endogenous, 1)
  omega <- setNames(as.numeric(net$endogenous == target), net$endogenous)
  fitters <- list(PLS = fit_pls(mm, sm), sum_R2 = fit_bp(mm, sm, loss_structural()),
                  logdet_ols = refit_ols(fit_bp(mm, sm, loss_logdet())),
                  target_only_ols = refit_ols(fit_bp(mm, sm, loss_structural(omega))))
  # start-dependence check of the scores (weights) under each loss
  set.seed(1); for (l in list(logdet = loss_logdet(), target_only = loss_structural(omega))) { ws <- sapply(1:4, function(i) { s <- list(W = net$mm_mask * runif(length(net$mm_mask), .3, 1.5), B = net$sm_mask * runif(length(net$sm_mask), -.3, .5), L = net$mm_mask * 0); f <- train(net, l, start = s); c(f$loss, abs(cor(f$H, net$X %*% net$mm_mask)[cbind(1:ncol(f$H), 1:ncol(f$H))])) })
    cat(nm, "loss and score correlations with equal-weight scores from 4 starts (rows should agree across columns if weights are identified):\n"); print(round(ws, 4)) }
  cv <- lab_cv(d, fitters, reps = 5, cores = 2); saveRDS(cv[c("DA", "EA")], paste0("multi3_", nm, ".rds"))
  cat("\n=====", nm, "| target:", target, "\n")
  for (tq in c("DA", "EA")) { x <- cv[[tq]]
    cat("\n--", tq, ": indicator RMSE\n"); print(round(rbind(in_sample = x$rmse_in, out_of_sample = x$rmse_out, overfit_pct = 100 * (x$rmse_out / x$rmse_in - 1), p_vs_PLS = c(NA, x$p_items_vs_first)), 4))
    cat("--", tq, ": out-of-sample R2 of scale scores\n"); print(round(x$r2_out, 3)); cat("-- p vs PLS\n"); print(round(x$p_vs_first, 3)) } }
