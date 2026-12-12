# General backprop trainer with pluggable losses.
# A loss is a function(H, B, L, net) returning list(loss, dH, dB, dL), where H
# are the standardized construct scores. The trainer backpropagates dH through
# the standardization and the outer weights.

n1 <- function(net) nrow(net$X) - 1

# --- loss modules ------------------------------------------------------------
# Structural: sum_k omega_k * ||eta_k - sum_i b_ik eta_i||^2 / (n-1)
loss_structural <- function(omega = NULL) function(H, B, L, net) {
  endo <- net$endogenous
  w <- if (is.null(omega)) rep(1, length(endo)) else omega[endo]
  E <- (H - H %*% B)[, endo, drop = FALSE]
  dE <- 2 * sweep(E, 2, w, "*") / n1(net)
  dP <- H * 0; dP[, endo] <- -dE
  list(loss = sum(colSums(E^2) * w) / n1(net),
       dH = -dP + dP %*% t(B), dB = t(H) %*% dP, dL = L * 0)
}
# Measurement: ||X - H L'||^2 / (n-1)
loss_measurement <- function() function(H, B, L, net) {
  R <- net$X - H %*% t(L)
  list(loss = sum(R^2) / n1(net), dH = -2 * R %*% L / n1(net),
       dB = B * 0, dL = -2 * t(R) %*% H / n1(net))
}
# Dependent outcomes: log det of the residual covariance matrix of the
# endogenous constructs (Gaussian likelihood with correlated residuals)
loss_logdet <- function() function(H, B, L, net) {
  endo <- net$endogenous
  E <- (H - H %*% B)[, endo, drop = FALSE]
  S <- crossprod(E) / n1(net)
  dE <- 2 * E %*% solve(S) / n1(net)
  dP <- H * 0; dP[, endo] <- -dE
  list(loss = as.numeric(determinant(S)$modulus),
       dH = -dP + dP %*% t(B), dB = t(H) %*% dP, dL = L * 0)
}
endo_item_mask <- function(net) {
  m <- net$mm_mask; m[, setdiff(colnames(m), net$endogenous)] <- FALSE; m
}
# Indicator prediction, direct antecedents, free loadings:
# ||X_endo - (H B) L'||^2 / (n-1)   (a reduced-rank regression network)
loss_item_DA <- function() function(H, B, L, net) {
  M <- endo_item_mask(net); items <- rowSums(M) > 0
  Lm <- L * M
  P <- H %*% B
  R <- (net$X - P %*% t(Lm))[, items, drop = FALSE]
  dP <- -2 * R %*% Lm[items, , drop = FALSE] / n1(net)
  dL <- L * 0; dL[items, ] <- -2 * t(R) %*% P / n1(net)
  list(loss = sum(R^2) / n1(net), dH = dP %*% t(B), dB = t(H) %*% dP, dL = dL * M)
}
# Indicator prediction, earliest antecedents, free loadings: scores are
# propagated from the exogenous constructs through all paths, P = H S (I-B)^-1
loss_item_EA <- function() function(H, B, L, net) {
  M <- endo_item_mask(net); items <- rowSums(M) > 0
  Lm <- L * M
  J <- ncol(H); S <- diag(as.numeric(!colnames(H) %in% net$endogenous))
  Tm <- solve(diag(J) - B)
  HS <- H %*% S
  P <- HS %*% Tm
  R <- (net$X - P %*% t(Lm))[, items, drop = FALSE]
  dP <- -2 * R %*% Lm[items, , drop = FALSE] / n1(net)
  dL <- L * 0; dL[items, ] <- -2 * t(R) %*% P / n1(net)
  dT <- t(HS) %*% dP
  list(loss = sum(R^2) / n1(net), dH = dP %*% t(Tm) %*% S,
       dB = t(Tm) %*% dT %*% t(Tm), dL = dL * M)
}
# Indicator prediction exactly as PLSpredict computes it (DA): the loadings
# are not free but the correlations of the indicators with their own construct
loss_plspredict_DA <- function() function(H, B, L, net) {
  M <- endo_item_mask(net); items <- rowSums(M) > 0
  Lc <- (t(net$X) %*% H / n1(net)) * M
  P <- H %*% B
  R <- (net$X - P %*% t(Lc))[, items, drop = FALSE]
  dP <- -2 * R %*% Lc[items, , drop = FALSE] / n1(net)
  dLc <- L * 0; dLc[items, ] <- -2 * t(R) %*% P / n1(net)
  dLc <- dLc * M
  list(loss = sum(R^2) / n1(net),
       dH = dP %*% t(B) + net$X %*% dLc / n1(net), dB = t(H) %*% dP, dL = L * 0)
}
# Weighted sum of losses
loss_sum <- function(losses, weights = rep(1, length(losses))) function(H, B, L, net) {
  parts <- lapply(losses, function(f) f(H, B, L, net))
  out <- list(loss = 0, dH = H * 0, dB = B * 0, dL = L * 0)
  for (i in seq_along(parts)) for (k in names(out)) out[[k]] <- out[[k]] + weights[i] * parts[[i]][[k]]
  out
}

# --- trainer -----------------------------------------------------------------
scores_of <- function(W, net) {
  raw <- net$X %*% W; sds <- sqrt(colSums(raw^2) / n1(net))
  list(H = raw / rep(sds, each = nrow(raw)), sds = sds)
}
loss_and_gradient <- function(par, net, loss_fn) {
  n <- nrow(net$X); s <- scores_of(par$W, net)
  out <- loss_fn(s$H, par$B, par$L, net)
  proj <- colSums(s$H * out$dH) / (n - 1)
  d_raw <- (out$dH - s$H * rep(proj, each = n)) / rep(s$sds, each = n)
  list(loss = out$loss, grad = list(W = (t(net$X) %*% d_raw) * net$mm_mask,
                                    B = out$dB * net$sm_mask, L = out$dL * net$mm_mask))
}
train <- function(net, loss_fn, start = NULL, learning_rate = 0.05, momentum = 0.9,
                  max_epochs = 30000, tolerance = 1e-7) {
  repeat {
    par <- if (is.null(start)) list(W = net$mm_mask * 1, B = net$sm_mask * 0, L = net$mm_mask * 0) else start
    vel <- lapply(par, function(x) x * 0); trace <- numeric(0); ok <- TRUE
    for (epoch in seq_len(max_epochs)) {
      lg <- loss_and_gradient(par, net, loss_fn)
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
  par$W <- par$W / rep(s$sds, each = nrow(par$W))
  list(W = par$W, B = par$B, L = par$L, H = s$H, loss = lg$loss, epochs = epoch,
       converged = epoch < max_epochs, max_gradient = gmax, learning_rate = learning_rate,
       trace = trace, net = net)
}
numeric_gradient_error <- function(net, loss_fn, h = 1e-6, seed = 1) {
  set.seed(seed)
  par <- list(W = net$mm_mask * runif(length(net$mm_mask), 0.1, 1),
              B = net$sm_mask * runif(length(net$sm_mask), -0.5, 0.5),
              L = net$mm_mask * runif(length(net$mm_mask), 0.2, 0.9))
  masks <- list(W = net$mm_mask, B = net$sm_mask, L = net$mm_mask)
  an <- loss_and_gradient(par, net, loss_fn)$grad
  sapply(names(par), function(p) max(abs(sapply(which(masks[[p]]), function(i) {
    up <- down <- par; up[[p]][i] <- up[[p]][i] + h; down[[p]][i] <- down[[p]][i] - h
    (loss_and_gradient(up, net, loss_fn)$loss - loss_and_gradient(down, net, loss_fn)$loss) / (2 * h)
  }) - an[[p]][masks[[p]]])))
}
