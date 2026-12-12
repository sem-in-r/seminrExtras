# Graphs of "empty" constructs: hidden units with no indicators placed between the measured parts of
# the model, trained by backpropagated gradients. Each outcome gets
#   prediction = linear part + sum over hidden units of  c * tanh(a' inputs)      (activation optional)
# With a linear activation the hidden units add nothing beyond the linear part, so any gain must come
# from (i) nonlinearity or (ii) inputs the structural model does not connect to the outcome.
source("factor_losses.R")
hidden_net <- function(Z, Y, m, decay = 0.02, seed = 1) { Z1 <- cbind(1, Z); Y <- as.matrix(Y); p <- ncol(Z1); q <- ncol(Y); n <- nrow(Z1)
  beta <- solve(crossprod(Z1) + diag(1e-8, p), crossprod(Z1, Y)); if (m == 0) return(list(beta = beta, m = 0))
  set.seed(seed); v0 <- c(beta, rnorm(p * m, 0, 0.3), rnorm(m * q, 0, 0.05)); iA <- p * q + seq_len(p * m); iC <- p * q + p * m + seq_len(m * q)
  un <- function(v) list(beta = matrix(v[seq_len(p * q)], p), A = matrix(v[iA], p), C = matrix(v[iC], m))
  f <- function(v) { u <- un(v); sum((Y - Z1 %*% u$beta - tanh(Z1 %*% u$A) %*% u$C)^2) / n + decay * (sum(u$A[-1, ]^2) + sum(u$C^2)) }
  g <- function(v) { u <- un(v); Hd <- tanh(Z1 %*% u$A); E <- -2 * (Y - Z1 %*% u$beta - Hd %*% u$C) / n
    dA <- crossprod(Z1, (E %*% t(u$C)) * (1 - Hd^2)); dA[-1, ] <- dA[-1, ] + 2 * decay * u$A[-1, ]
    c(crossprod(Z1, E), dA, crossprod(Hd, E) + 2 * decay * u$C) }
  o <- optim(v0, f, g, method = "BFGS", control = list(maxit = 2000, reltol = 1e-10))
  c(un(o$par), list(m = m, loss = o$value, grad_check = max(abs(g(v0) - sapply(seq_along(v0), function(i) { e <- v0 * 0; e[i] <- 1e-6; (f(v0 + e) - f(v0 - e)) / 2e-6 }))))) }
hidden_predict <- function(hn, Z) { Z1 <- cbind(1, Z); out <- Z1 %*% hn$beta; if (hn$m > 0) out <- out + tanh(Z1 %*% hn$A) %*% hn$C; out }
topo_order <- function(S) { done <- character(0); while (length(done) < ncol(S)) done <- c(done, setdiff(colnames(S)[colSums(S[setdiff(rownames(S), done), , drop = FALSE]) == 0], done)); done }
# Construct-level graph: composite backprop scores, then a hidden graph from input constructs to each outcome score.
# inputs = "specified" (the model's direct antecedents) or "upstream" (every construct earlier in the causal order)
fit_graph <- function(mm, sm, m = 0, inputs = "specified", decay = 0.02) function(d) {
  f <- fit_bp(mm, sm, loss_sum(list(loss_structural(), loss_measurement())))(d); net <- f$net; S <- net$sm_mask; H <- net$X %*% f$W; ord <- topo_order(S); Lc <- cor_loadings(net, f$W)
  ins <- lapply(setNames(net$endogenous, net$endogenous), function(k) if (inputs == "specified") rownames(S)[S[, k]] else ord[seq_len(match(k, ord) - 1)])
  nets <- lapply(net$endogenous, function(k) hidden_net(H[, ins[[k]], drop = FALSE], H[, k], m, decay)); names(nets) <- net$endogenous
  f$predict_fn <- function(X, technique) { Hn <- X %*% f$W; P <- Hn * 0; cur <- Hn
    for (k in intersect(ord, net$endogenous)) { P[, k] <- hidden_predict(nets[[k]], cur[, ins[[k]], drop = FALSE]); if (technique == "EA") cur[, k] <- P[, k] }
    P %*% t(Lc * endo_item_mask(net)) }
  f$nets <- nets; f }
# Indicator-level graph: hidden units fed directly by the indicators of the input constructs, predicting the
# outcome's indicators (m = 0 is the linear-regression benchmark)
fit_item_graph <- function(mm, sm, m = 0, inputs = "specified", decay = 0.02) function(d) {
  net <- sem_network(suppressMessages(estimate_pls(d, mm, sm))); S <- net$sm_mask; M <- net$mm_mask; ord <- topo_order(S)
  items_of <- function(cs) rownames(M)[rowSums(M[, cs, drop = FALSE]) > 0]
  ins <- lapply(setNames(net$endogenous, net$endogenous), function(k) items_of(if (inputs == "specified") rownames(S)[S[, k]] else ord[seq_len(match(k, ord) - 1)]))
  nets <- lapply(net$endogenous, function(k) hidden_net(net$X[, ins[[k]], drop = FALSE], net$X[, items_of(k), drop = FALSE], m, decay)); names(nets) <- net$endogenous
  list(net = net, nets = nets, predict_fn = function(X, technique) { Xh <- X * 0; for (k in net$endogenous) Xh[, items_of(k)] <- hidden_predict(nets[[k]], X[, ins[[k]], drop = FALSE]); Xh }) }
