# Cross-validation harness for lab fits. A "fitter" is function(train_data) -> list(W, B, Lp, net)
# with W on the scale of train-standardized indicators and Lp the loadings used for prediction.
suppressMessages(library(seminr)); source("machinery.R"); source("specs.R"); source("losses.R")
cor_loadings <- function(net, W) (t(net$X) %*% (net$X %*% W) / n1(net)) * net$mm_mask
start_pred <- function(net) list(W = net$mm_mask * 1, B = net$sm_mask * 0.2, L = net$mm_mask * 0.5)
# fitter factories
fit_pls <- function(mm, sm) function(d) { p <- suppressMessages(estimate_pls(d, mm, sm)); net <- sem_network(p)
  list(W = p$outer_weights, B = p$path_coef, Lp = p$outer_loadings, net = net) }
fit_bp <- function(mm, sm, loss_fn, free_loadings = FALSE, calibrate = "none") function(d) {
  net <- sem_network(suppressMessages(estimate_pls(d, mm, sm)))
  f <- train(net, loss_fn, start = if (free_loadings) start_pred(net) else NULL)
  B <- f$B; L <- f$L
  # With free loadings only products of paths and loadings are identified. Put each predicted
  # score on the scale of the actual score so that either prediction technique can be applied.
  if (free_loadings && calibrate != "none") for (k in net$endogenous) {
    P <- if (calibrate == "DA") f$H %*% B else f$H %*% diag(as.numeric(!colnames(f$H) %in% net$endogenous)) %*% solve(diag(ncol(B)) - B)
    c_k <- sum(f$H[, k] * P[, k]) / sum(P[, k]^2)
    if (is.finite(c_k) && abs(c_k) > 1e-8) { B[, k] <- B[, k] * c_k; L[, k] <- L[, k] / c_k; if (calibrate == "EA") B[k, ] <- B[k, ] / c_k }
  }
  list(W = f$W, B = B, Lp = if (free_loadings) L * endo_item_mask(net) else cor_loadings(net, f$W), net = net,
       converged = f$converged, epochs = f$epochs, loss = f$loss) }
lab_predict <- function(fit, newdata, technique) { net <- fit$net; items <- rownames(net$mm_mask)
  X <- sweep(sweep(as.matrix(newdata[, items]), 2, net$meanData[items]), 2, net$sdData[items], "/")
  H <- X %*% fit$W
  P <- if (technique == "DA") H %*% fit$B else { S <- diag(as.numeric(!colnames(H) %in% net$endogenous)); H %*% S %*% solve(diag(ncol(H)) - fit$B) }
  Xh <- P %*% t(fit$Lp); colnames(Xh) <- items
  sweep(sweep(Xh, 2, net$sdData[items], "*"), 2, net$meanData[items], "+") }
lab_cv <- function(data, fitters, folds = 10, reps = 3, seed = 123, cores = 4) {
  ref <- fitters[[1]](data); net <- ref$net; outcomes <- net$endogenous
  items <- rownames(net$mm_mask)[rowSums(net$mm_mask[, outcomes, drop = FALSE]) > 0]
  block <- colnames(net$mm_mask)[apply(net$mm_mask[items, ], 1, which)]
  to_scale <- function(E) sapply(outcomes, function(o) rowMeans(E[, block == o, drop = FALSE]))
  evaluate <- function(fits, train, test) { out <- list(naive = sweep(as.matrix(test[, items]), 2, colMeans(train[, items])))
    for (m in names(fits)) for (tq in c("DA", "EA")) out[[paste(m, tq)]] <- as.matrix(test[, items]) - lab_predict(fits[[m]], test, tq)[, items]
    out }
  full <- lapply(fitters, function(f) f(data)); ins <- evaluate(full, data, data)
  set.seed(seed); jobs <- list()
  for (r in seq_len(reps)) { fo <- sample(rep(seq_len(folds), length.out = nrow(data))); for (k in seq_len(folds)) jobs[[length(jobs) + 1]] <- which(fo == k) }
  res <- parallel::mclapply(jobs, function(test) { fits <- lapply(fitters, function(f) f(data[-test, ])); evaluate(fits, data[-test, ], data[test, ]) }, mc.cores = cores)
  pooled <- lapply(names(res[[1]]), function(k) do.call(rbind, lapply(res, `[[`, k))); names(pooled) <- names(res[[1]])
  case <- unlist(jobs)
  stat <- function(tq) { keys <- paste(names(fitters), tq)
    r2 <- function(lst) sapply(keys, function(k) 1 - colSums(to_scale(lst[[k]])^2) / colSums(to_scale(lst$naive)^2))
    rm <- function(lst) sapply(keys, function(k) sqrt(mean(lst[[k]]^2)))
    out <- list(r2_in = r2(ins), r2_out = r2(pooled), rmse_in = rm(ins), rmse_out = rm(pooled))
    for (i in 1:2) colnames(out[[i]]) <- names(fitters); for (i in 3:4) names(out[[i]]) <- names(fitters)
    # paired test vs first fitter on per-case loss (scale score, per outcome; and all indicators)
    loss_case <- function(k) apply(to_scale(pooled[[k]])^2, 2, function(v) tapply(v, case, mean))
    l1 <- loss_case(keys[1]); out$p_vs_first <- sapply(keys[-1], function(k) { lk <- loss_case(k); sapply(outcomes, function(o) t.test(lk[, o] - l1[, o])$p.value) }); colnames(out$p_vs_first) <- names(fitters)[-1]
    item_case <- function(k) tapply(rowMeans(pooled[[k]]^2), case, mean)
    out$p_items_vs_first <- sapply(keys[-1], function(k) t.test(item_case(k) - item_case(keys[1]))$p.value); names(out$p_items_vs_first) <- names(fitters)[-1]
    out }
  list(DA = stat("DA"), EA = stat("EA"), full = full)
}
