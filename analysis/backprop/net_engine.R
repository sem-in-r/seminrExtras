# A composite network whose weights are always free, estimated cheaply.
#
# The network has
#   * one measured composite per block of indicators (weights w_j),
#   * optional extra nodes with no indicators of their own ("empty constructs"):
#       linear   a weighted sum of other nodes                          (parameters: input weights)
#       items    a second weighted sum of the indicators of one block   (parameters: weights)
#       product  the product of two nodes (interaction or square)       (no parameters)
#       tanh     tanh(bias + weighted sum of other nodes)               (parameters: bias, input weights)
#   * one equation per endogenous measured construct: the construct regressed on a list of nodes.
#
# Loss (the composite-backprop / GSCA criterion):
#   sum over equations of (1 - R2)  +  sum over blocks of lambda_j * sum over its items of (1 - loading^2)
#
# The cheap part: path coefficients and loadings are least-squares solutions, so they are solved in
# closed form inside the loss. The optimiser (BFGS with the analytic gradient from one backward pass)
# only moves the weights. By the envelope theorem the gradient with respect to the weights is the
# ordinary backward pass evaluated at those closed-form paths and loadings.
#
# Every node is centred and scaled to unit mean square, so all equations are on the correlation scale.

new_arch <- function(items, pred, lambda = 1, extra = list(), tied = list()) {
  list(items = items, pred = pred, lambda = setNames(rep_len(lambda, length(items)), names(items)),
       extra = extra, tied = tied)
}
# The theory model as an architecture, from a sem_network() object
arch_from_net <- function(net, lambda = 1) {
  M <- net$mm_mask; S <- net$sm_mask
  items <- lapply(setNames(colnames(M), colnames(M)), function(k) rownames(M)[M[, k]])
  pred  <- lapply(setNames(net$endogenous, net$endogenous), function(k) rownames(S)[S[, k]])
  new_arch(items, pred, lambda)
}
extra_names <- function(arch) vapply(arch$extra, function(e) e$name, "")
n_par_extra <- function(e, K) switch(e$type, linear = length(e$src), items = K[[e$block]], product = 0L, tanh = length(e$src) + 1L)

# Indicators standardized once (mean 0, mean square 1); every architecture fitted to the same data reuses it
net_data <- function(data, items) { if (inherits(data, "net_data")) return(data)
  X <- as.matrix(data[, items, drop = FALSE]); n <- nrow(X); mu <- colMeans(X); X <- X - rep(mu, each = n); s <- sqrt(colMeans(X^2))
  structure(list(X = X / rep(s, each = n), scaling = list(mu = mu, sd = s), items = items), class = "net_data") }
# Binds an architecture to data and builds the index maps
net_prepare <- function(arch, data, decay = 0.001) {
  blocks <- names(arch$items); it <- unlist(arch$items, use.names = FALSE); nd <- net_data(data, it); stopifnot(identical(nd$items, it))
  X <- nd$X; n <- nrow(X); scaling <- nd$scaling
  J <- length(blocks); K <- lengths(arch$items); p <- length(it); blk <- rep(seq_len(J), K)
  nodes <- c(blocks, extra_names(arch)); stopifnot(!anyDuplicated(nodes))
  idx <- list(); pos <- 0L
  for (j in seq_len(J)) { idx[[blocks[j]]] <- pos + seq_len(K[j]); pos <- pos + K[j] }
  for (e in arch$extra) { ne <- n_par_extra(e, K); idx[[e$name]] <- pos + seq_len(ne); pos <- pos + ne }
  src_ix  <- lapply(arch$extra, function(e) if (e$type == "items") integer(0) else match(e$src, nodes))
  item_ix <- lapply(arch$extra, function(e) if (e$type == "items") which(blk == match(e$block, blocks)) else integer(0))
  for (k in seq_along(arch$extra)) stopifnot(!anyNA(src_ix[[k]]), all(src_ix[[k]] < J + k))   # inputs come earlier
  pred_ix <- lapply(arch$pred, match, nodes); stopifnot(!anyNA(unlist(pred_ix)))
  list(arch = arch, X = X, n = n, J = J, K = K, p = p, blk = blk, blocks = blocks, items = it, nodes = nodes, idx = idx, npar = pos,
       scaling = scaling, wpos = cbind(seq_len(p), blk), endo = names(arch$pred), endo_ix = match(names(arch$pred), nodes),
       pred_ix = pred_ix, src_ix = src_ix, item_ix = item_ix, lam_item = unname(arch$lambda[blocks][blk]), decay = decay)
}

# Values of the extra nodes. const = NULL: centre and scale on these data (training);
# otherwise use the stored centring and scaling constants (prediction and simulation).
eval_extras <- function(P, v, Zall, X, const = NULL) {
  J <- P$J; ex <- vector("list", length(P$arch$extra))
  for (k in seq_along(P$arch$extra)) { e <- P$arch$extra[[k]]; pv <- v[P$idx[[e$name]]]; src <- P$src_ix[[k]]
    h <- switch(e$type,
      linear  = drop(Zall[, src, drop = FALSE] %*% pv),
      items   = drop(X[, P$item_ix[[k]], drop = FALSE] %*% pv),
      product = Zall[, src[1]] * Zall[, src[2]],
      tanh    = tanh(pv[1] + drop(Zall[, src, drop = FALSE] %*% pv[-1])))
    m <- if (!is.null(const)) const[[k]]$m else if (e$type %in% c("product", "tanh")) mean(h) else 0
    s <- if (!is.null(const)) const[[k]]$s else sqrt(mean((h - m)^2))
    z <- (h - m) / s; Zall[, J + k] <- z; ex[[k]] <- list(h = h, m = m, s = s, z = z) }
  list(Zall = Zall, ex = ex)
}

# Loss and gradient (one forward and one backward pass)
net_lossgrad <- function(v, P, want_grad = TRUE, keep = FALSE) {
  n <- P$n; J <- P$J; X <- P$X; A <- P$arch; nE <- length(A$extra); jj <- seq_len(J)
  W <- matrix(0, P$p, J); W[P$wpos] <- v[seq_len(P$p)]
  H <- X %*% W; s <- sqrt(colSums(H * H) / n); Z <- H / rep(s, each = n)
  Zall <- matrix(0, n, J + nE); Zall[, jj] <- Z
  fe <- eval_extras(P, v, Zall, X); Zall <- fe$Zall; ex <- fe$ex
  # every equation is solved from the correlation matrix of the nodes; Cm holds, per equation, +1 for the outcome
  # and minus the coefficients for its predictors, so that the residuals are Zall %*% Cm
  nq <- length(P$endo); rss <- numeric(nq); beta <- vector("list", nq); Rn <- crossprod(Zall) / n; Cm <- matrix(0, J + nE, nq)
  for (t in seq_len(nq)) { ti <- P$endo_ix[t]; pi <- P$pred_ix[[t]]; Rp <- Rn[pi, pi, drop = FALSE]; gv <- Rn[pi, ti]
    b <- drop(solve(Rp + diag(1e-9, length(pi)), gv)); rss[t] <- Rn[ti, ti] - 2 * sum(b * gv) + sum(b * drop(Rp %*% b)); beta[[t]] <- b; Cm[ti, t] <- 1; Cm[pi, t] <- -b }
  delta <- if (want_grad) (2 / n) * (Zall %*% tcrossprod(Cm))
  R <- if (keep) { r <- Zall %*% Cm; colnames(r) <- P$endo; r }
  Lx <- colSums(X * Z[, P$blk, drop = FALSE]) / n                         # loading of every item on its own composite
  pen <- 0; for (k in seq_len(nE)) if (A$extra[[k]]$type == "tanh") pen <- pen + P$decay * sum(v[P$idx[[A$extra[[k]]$name]]][-1]^2)
  loss <- sum(rss) + sum(P$lam_item * (1 - Lx^2)) + pen
  if (keep) return(list(loss = loss, rss = setNames(rss, P$endo), beta = setNames(beta, P$endo), load = setNames(Lx, P$items), W = W, s = s, Zall = Zall, ex = ex, resid = R, pen = pen))
  if (!want_grad) return(loss)
  LM <- matrix(0, P$p, J); LM[P$wpos] <- P$lam_item * Lx
  delta[, jj] <- delta[, jj] - (2 / n) * (X %*% LM)
  g <- numeric(P$npar)
  for (k in rev(seq_len(nE))) { e <- A$extra[[k]]; r <- ex[[k]]; ip <- P$idx[[e$name]]; src <- P$src_ix[[k]]; d <- delta[, J + k]
    gh <- (d - r$z * (sum(r$z * d) / n)) / r$s                           # back through the scaling
    if (e$type %in% c("product", "tanh")) gh <- gh - mean(gh)            # and through the centring
    if (e$type == "linear") { g[ip] <- crossprod(Zall[, src, drop = FALSE], gh); delta[, src] <- delta[, src] + tcrossprod(gh, v[ip]) }
    if (e$type == "items")    g[ip] <- crossprod(X[, P$item_ix[[k]], drop = FALSE], gh)
    if (e$type == "product") { a1 <- gh * Zall[, src[2]]; a2 <- gh * Zall[, src[1]]; delta[, src[1]] <- delta[, src[1]] + a1; delta[, src[2]] <- delta[, src[2]] + a2 }
    if (e$type == "tanh") { gu <- gh * (1 - r$h^2); g[ip] <- c(sum(gu), crossprod(Zall[, src, drop = FALSE], gu) + 2 * P$decay * v[ip][-1]); delta[, src] <- delta[, src] + tcrossprod(gu, v[ip][-1]) } }
  dZ <- delta[, jj, drop = FALSE]
  Gh <- (dZ - Z * rep(colSums(Z * dZ) / n, each = n)) / rep(s, each = n)   # back through the standardization of the composites
  g[seq_len(P$p)] <- crossprod(X, Gh)[P$wpos]
  list(loss = loss, grad = g)
}
grad_check <- function(v, P, h = 1e-6) { an <- net_lossgrad(v, P)$grad
  nu <- vapply(seq_along(v), function(i) { e <- v * 0; e[i] <- h; (net_lossgrad(v + e, P, FALSE) - net_lossgrad(v - e, P, FALSE)) / (2 * h) }, 0)
  max(abs(an - nu)) }

# Starting values: a named list of parameter vectors (a previous fit's $par, new nodes added by name).
# Anything missing starts at equal weights.
net_start <- function(P, start = NULL) { v <- numeric(P$npar)
  for (nm in names(P$idx)) { ip <- P$idx[[nm]]; if (!length(ip)) next
    v[ip] <- if (!is.null(start[[nm]]) && length(start[[nm]]) == length(ip)) start[[nm]] else rep(1, length(ip)) }
  v }
# When the network has no product or tanh node, the loss depends on the data only through the covariance matrix of
# the indicators. The optimiser then works on a p x p matrix with the same covariance instead of the n cases
# (identical loss and gradient, far fewer operations). The fitted network is always finished on the real cases.
# (From a QR decomposition, which also works when indicators are linearly dependent.)
net_compress <- function(P) { Pc <- P; q <- qr(P$X); Pc$X <- qr.R(q)[, order(q$pivot), drop = FALSE] * sqrt(P$p / P$n); Pc$n <- P$p; Pc }
net_count <- new.env(); net_count$n <- 0L                                  # number of fits that stopped at the iteration limit instead of converging
net_fit <- function(arch, data, start = NULL, maxit = 3000, reltol = 1e-10, decay = 0.001, compress = TRUE, light = FALSE) {
  P <- net_prepare(arch, data, decay); v0 <- net_start(P, start); cache <- new.env(); cache$v <- NULL
  linear <- !any(vapply(arch$extra, function(e) e$type %in% c("product", "tanh"), TRUE))
  Po <- if (compress && linear && P$n > P$p) net_compress(P) else P
  both <- function(v) { if (is.null(cache$v) || !identical(v, cache$v)) { cache$out <- net_lossgrad(v, Po); cache$v <- v }; cache$out }
  o <- optim(v0, function(v) both(v)$loss, function(v) both(v)$grad, method = "BFGS", control = list(maxit = maxit, reltol = reltol))
  if (o$convergence != 0) net_count$n <- net_count$n + 1L
  if (light) { pen <- 0; for (e in arch$extra) if (e$type == "tanh") pen <- pen + decay * sum(o$par[P$idx[[e$name]]][-1]^2)     # only the fitted criterion is needed
    return(list(loss = o$value, crit = o$value - pen, converged = o$convergence == 0)) }
  net_finish(P, o$par, o)
}
# Best of several starting points (for nodes whose loss has saddles or local optima)
net_fit_best <- function(arch, data, starts, ...) { fits <- lapply(starts, function(s) tryCatch(net_fit(arch, data, s, ...), error = function(e) NULL))
  fits <- fits[!vapply(fits, is.null, TRUE)]; fits[[which.min(vapply(fits, function(f) f$loss, 0))]] }
net_finish <- function(P, v, o = NULL) {
  k <- net_lossgrad(v, P, keep = TRUE); A <- P$arch; J <- P$J
  # rescale weights so that each weighted sum already has unit mean square (the fitted function is unchanged)
  for (j in seq_len(J)) v[P$idx[[P$blocks[j]]]] <- v[P$idx[[P$blocks[j]]]] / k$s[j]
  for (i in seq_along(A$extra)) if (A$extra[[i]]$type %in% c("linear", "items")) v[P$idx[[A$extra[[i]]$name]]] <- v[P$idx[[A$extra[[i]]$name]]] / k$ex[[i]]$s
  k <- net_lossgrad(v, P, keep = TRUE)
  par <- lapply(P$idx, function(ip) v[ip]); Zall <- k$Zall; colnames(Zall) <- P$nodes
  beta <- Map(function(b, ix) setNames(b, P$nodes[ix]), k$beta, P$pred_ix)
  list(arch = A, P = P, v = v, par = par, loss = k$loss, crit = k$loss - k$pen, rss = k$rss, R2 = 1 - k$rss, beta = beta, load = k$load,
       W = k$W, Z = Zall, resid = k$resid, const = lapply(k$ex, function(e) e[c("m", "s")]),
       E = P$X - Zall[, P$blk, drop = FALSE] * rep(k$load, each = P$n),          # measurement residuals
       n = P$n, converged = is.null(o) || o$convergence == 0, counts = if (!is.null(o)) o$counts,
       max_grad = max(abs(net_lossgrad(v, P)$grad)))
}

# ---- Using a fitted network on other data -------------------------------------------------------
# All nodes for standardized indicators Xs, with the fitted weights and the stored constants
net_nodes <- function(fit, Xs) { P <- fit$P; Zall <- matrix(0, nrow(Xs), length(P$nodes)); Zall[, seq_len(P$J)] <- Xs %*% fit$W
  eval_extras(P, fit$v, Zall, Xs, fit$const)$Zall }
# Order in which endogenous constructs are generated or predicted (every predictor is earlier)
endo_order <- function(arch) { dep <- lapply(arch$pred, function(pr) { out <- pr; ex <- arch$extra; names(ex) <- extra_names(arch)
    repeat { e <- intersect(out, names(ex)); if (!length(e)) break
      out <- unique(c(setdiff(out, e), unlist(lapply(ex[e], function(x) if (x$type == "items") x$block else x$src)))) }
    intersect(out, names(arch$pred)) })
  done <- character(0); while (length(done) < length(dep)) { ok <- names(dep)[vapply(dep, function(d) all(d %in% done), TRUE)]; new <- setdiff(ok, done); stopifnot(length(new) > 0); done <- c(done, new) }
  done }
# Recursive pass in causal order. technique "EA": every endogenous construct and its indicators are replaced by
# their predictions. generate = TRUE: they are replaced by prediction + own residual with a random sign,
# which gives data in which the fitted network is exactly true (a wild bootstrap of the whole network).
net_recursive <- function(fit, Xs, generate = FALSE) { P <- fit$P; n <- nrow(Xs); Xc <- Xs
  tie <- seq_along(P$endo); names(tie) <- P$endo; for (pr in fit$arch$tied) tie[tie == tie[[pr[2]]]] <- tie[[pr[1]]]   # tied outcomes share their signs, also along chains of pairs
  sg <- if (generate) matrix(sample(c(-1, 1), n * length(P$endo), TRUE), n)
  for (t in endo_order(fit$arch)) { Zall <- net_nodes(fit, Xc); ti <- match(t, P$endo); it <- which(P$blk == match(t, P$blocks))
    zt <- drop(Zall[, P$pred_ix[[ti]], drop = FALSE] %*% fit$beta[[ti]])
    if (generate) { q <- length(P$pred_ix[[ti]]); zt <- zt + fit$resid[, ti] * sg[, tie[[t]]] * sqrt(n / (n - q))
      Xc[, it] <- tcrossprod(zt, fit$load[it]) + fit$E[, it, drop = FALSE] * sample(c(-1, 1), n, TRUE)
    } else Xc[, it] <- tcrossprod(zt, fit$load[it]) }
  Xc }
# New indicator data under the fitted network, for the bootstrap (already standardized for the engine)
net_generate <- function(fit) { Xs <- net_recursive(fit, fit$P$X, generate = TRUE); sc <- fit$P$scaling; n <- nrow(Xs)
  mu <- colMeans(Xs); Xs <- Xs - rep(mu, each = n); s <- sqrt(colMeans(Xs^2))
  structure(list(X = Xs / rep(s, each = n), scaling = list(mu = sc$mu + mu * sc$sd, sd = sc$sd * s), items = fit$P$items), class = "net_data") }
# Predicted standardized indicators of the endogenous constructs.
# DA: every equation uses the observed values of its predictors. EA: only exogenous indicators are used.
net_predict_std <- function(fit, Xs, technique = "DA") { P <- fit$P; Xh <- Xs * 0
  if (technique == "DA") { Zall <- net_nodes(fit, Xs)
    for (ti in seq_along(P$endo)) { it <- which(P$blk == match(P$endo[ti], P$blocks)); Xh[, it] <- tcrossprod(drop(Zall[, P$pred_ix[[ti]], drop = FALSE] %*% fit$beta[[ti]]), fit$load[it]) }
  } else { Xc <- net_recursive(fit, Xs); it <- which(P$blk %in% match(P$endo, P$blocks)); Xh[, it] <- Xc[, it] }
  Xh }
