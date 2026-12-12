# Extension of the trainer: a second set of loadings, L2, used only for
# prediction. This lets a model keep "explanatory" loadings L (for the GSCA
# measurement loss) and separate "prediction" loadings L2 (for an indicator
# prediction loss), with shared weights W and paths B.
# A loss here is function(H, B, L, net, L2) returning list(loss, dH, dB, dL, dL2).
lift <- function(f) function(H, B, L, net, L2) { o <- f(H, B, L, net); o$dL2 <- L2 * 0; o }
use_L2 <- function(f) function(H, B, L, net, L2) { o <- f(H, B, L2, net); o$dL2 <- o$dL; o$dL <- L * 0; o }
loss_sum2 <- function(losses, weights = rep(1, length(losses))) function(H, B, L, net, L2) {
  parts <- lapply(losses, function(f) f(H, B, L, net, L2))
  out <- list(loss = 0, dH = H * 0, dB = B * 0, dL = L * 0, dL2 = L2 * 0)
  for (i in seq_along(parts)) for (k in names(out)) out[[k]] <- out[[k]] + weights[i] * parts[[i]][[k]]
  out
}
loss_and_gradient2 <- function(par, net, loss_fn) {
  n <- nrow(net$X); s <- scores_of(par$W, net)
  out <- loss_fn(s$H, par$B, par$L, net, par$L2)
  proj <- colSums(s$H * out$dH) / (n - 1)
  d_raw <- (out$dH - s$H * rep(proj, each = n)) / rep(s$sds, each = n)
  list(loss = out$loss, grad = list(W = (t(net$X) %*% d_raw) * net$mm_mask, B = out$dB * net$sm_mask,
                                    L = out$dL * net$mm_mask, L2 = out$dL2 * endo_item_mask(net)))
}
start2 <- function(net) list(W = net$mm_mask * 1, B = net$sm_mask * 0.2, L = net$mm_mask * 0.5,
                             L2 = endo_item_mask(net) * 0.5)
train2 <- function(net, loss_fn, start = start2(net), learning_rate = 0.05, momentum = 0.9,
                   max_epochs = 30000, tolerance = 1e-7) {
  repeat {
    par <- start; vel <- lapply(par, function(x) x * 0); trace <- numeric(0); ok <- TRUE
    for (epoch in seq_len(max_epochs)) {
      lg <- tryCatch(loss_and_gradient2(par, net, loss_fn), error = function(e) list(loss = Inf))  # singular (I - B): step too large
      trace[epoch] <- lg$loss
      if (!is.finite(lg$loss) || (epoch > 50 && lg$loss > 10 * abs(trace[1]) + 10)) { ok <- FALSE; break }
      gmax <- max(abs(unlist(lg$grad)))
      if (gmax < tolerance) break
      for (p in names(par)) { vel[[p]] <- momentum * vel[[p]] - learning_rate * lg$grad[[p]]; par[[p]] <- par[[p]] + vel[[p]] }
      par$W <- par$W / rep(scores_of(par$W, net)$sds, each = nrow(par$W))
    }
    if (ok) break
    learning_rate <- learning_rate / 2
    if (learning_rate < 1e-4) stop("diverged")
  }
  s <- scores_of(par$W, net)
  c(par, list(H = s$H, loss = lg$loss, epochs = epoch, converged = epoch < max_epochs, max_gradient = gmax, net = net))
}
numeric_gradient_error2 <- function(net, loss_fn, h = 1e-6, seed = 1) {
  set.seed(seed); em <- endo_item_mask(net)
  par <- list(W = net$mm_mask * runif(length(net$mm_mask), 0.1, 1), B = net$sm_mask * runif(length(net$sm_mask), -0.5, 0.5),
              L = net$mm_mask * runif(length(net$mm_mask), 0.2, 0.9), L2 = em * runif(length(em), 0.2, 0.9))
  masks <- list(W = net$mm_mask, B = net$sm_mask, L = net$mm_mask, L2 = em)
  an <- loss_and_gradient2(par, net, loss_fn)$grad
  sapply(names(par), function(p) max(abs(sapply(which(masks[[p]]), function(i) {
    up <- down <- par; up[[p]][i] <- up[[p]][i] + h; down[[p]][i] <- down[[p]][i] - h
    (loss_and_gradient2(up, net, loss_fn)$loss - loss_and_gradient2(down, net, loss_fn)$loss) / (2 * h)
  }) - an[[p]][masks[[p]]])))
}
# The two regularised multi-outcome losses
loss_gsca_EA <- function(lambda = 1, gamma = 1) loss_sum2(list(lift(loss_structural()), lift(loss_measurement()), use_L2(loss_item_EA())), c(1, lambda, gamma))
loss_meas_EA <- function(lambda = 1) loss_sum2(list(lift(loss_measurement()), use_L2(loss_item_EA())), c(lambda, 1))
loss_gsca_DA <- function(lambda = 1, gamma = 1) loss_sum2(list(lift(loss_structural()), lift(loss_measurement()), use_L2(loss_item_DA())), c(1, lambda, gamma))
# Fitter: DA predictions use the correlation loadings (as PLSpredict), EA predictions the trained L2
# (or, for pred = "DA", the reverse).
fit_bp2 <- function(mm, sm, loss_fn, pred = "EA") function(d) {
  net <- sem_network(suppressMessages(estimate_pls(d, mm, sm)))
  f <- train2(net, loss_fn); Lc <- cor_loadings(net, f$W)
  out <- list(W = f$W, B = f$B, Lp = Lc, net = net, converged = f$converged, epochs = f$epochs, loss = f$loss)
  out[[paste0("Lp_", pred)]] <- f$L2 * endo_item_mask(net); out }
# Tuned lambda: choose the measurement weight by inner cross-validation of DA indicator RMSE
fit_bp_tuned <- function(mm, sm, lambdas = c(0, 0.25, 1, 4), inner_folds = 5) function(d) {
  mk <- function(l) fit_bp(mm, sm, loss_sum(list(loss_structural(), loss_measurement()), c(1, l)))
  fo <- sample(rep(seq_len(inner_folds), length.out = nrow(d)))
  err <- sapply(lambdas, function(l) { fl <- mk(l); sqrt(mean(unlist(lapply(seq_len(inner_folds), function(k) { f <- fl(d[fo != k, ])
    items <- rownames(f$net$mm_mask)[rowSums(endo_item_mask(f$net)) > 0]
    (as.matrix(d[fo == k, items]) - lab_predict(f, d[fo == k, ], "DA")[, items])^2 })))) })
  out <- mk(lambdas[which.min(err)])(d); out$lambda <- lambdas[which.min(err)]
  if (!is.null(getOption("lam_log"))) cat(nrow(d), out$lambda, "\n", file = getOption("lam_log"), append = TRUE)
  out }
lab_predict <- function(fit, newdata, technique) { net <- fit$net; items <- rownames(net$mm_mask)
  X <- sweep(sweep(as.matrix(newdata[, items]), 2, net$meanData[items]), 2, net$sdData[items], "/")
  if (is.function(fit$predict_fn)) { Xh <- fit$predict_fn(X, technique); colnames(Xh) <- items; return(sweep(sweep(Xh, 2, net$sdData[items], "*"), 2, net$meanData[items], "+")) }
  if (!is.null(fit$Sig)) { Xh <- cb_predict(fit, X, technique); return(sweep(sweep(Xh, 2, net$sdData[items], "*"), 2, net$meanData[items], "+")) }
  H <- X %*% fit$W
  P <- if (technique == "DA") H %*% fit$B else { S <- diag(as.numeric(!colnames(H) %in% net$endogenous)); H %*% S %*% solve(diag(ncol(H)) - fit$B) }
  Lp <- fit[[paste0("Lp_", technique)]]; if (is.null(Lp)) Lp <- fit$Lp
  Xh <- P %*% t(Lp); colnames(Xh) <- items
  sweep(sweep(Xh, 2, net$sdData[items], "*"), 2, net$meanData[items], "+") }
