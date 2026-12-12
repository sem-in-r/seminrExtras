# Task 1 (large lambda): profile loss over W by BFGS (B = OLS, L = S_jj w_j by the envelope theorem)
options(width = 200); source("harness.R")
cosv <- function(a, b) abs(sum(a * b)) / sqrt(sum(a^2) * sum(b^2))
prof_fit <- function(net, lam, W0) { m <- net$mm_mask; lf <- loss_sum(list(loss_structural(), loss_measurement()), c(1, lam))
  full <- function(v) { W <- m * 0; W[m] <- v; W <- W / rep(scores_of(W, net)$sds, each = nrow(W)); H <- net$X %*% W; B <- net$sm_mask * 0
    for (k in net$endogenous) { a <- which(net$sm_mask[, k]); B[a, k] <- solve(crossprod(H[, a, drop = FALSE]), crossprod(H[, a, drop = FALSE], H[, k])) }
    list(W = W, B = B, L = cor_loadings(net, W)) }
  o <- optim(W0[m], function(v) loss_and_gradient(full(v), net, lf)$loss, function(v) { p <- full(v); sc <- scores_of({W <- m * 0; W[m] <- v; W}, net)$sds
    (loss_and_gradient(p, net, lf)$grad$W / rep(sc, each = nrow(m)))[m] }, method = "BFGS", control = list(maxit = 5000, reltol = 1e-15))
  c(full(o$par), list(loss = o$value)) }
d <- mobi; mm <- mobi_mms[[1]]; sm <- mobi_sm; pA <- suppressMessages(estimate_pls(d, mm, sm)); net <- sem_network(pA); X <- net$X; nn <- nrow(X) - 1
res <- NULL; W0 <- pA$outer_weights
for (lam in c(1, 4, 25, 100, 400, 1600)) { f <- prof_fit(net, lam, W0); W0 <- f$W; H <- X %*% f$W; B <- f$B; cs <- colnames(H); r <- NULL
  for (j in cs) { it <- which(net$mm_mask[, j]); if (length(it) < 2) next
    S <- crossprod(X[, it]) / nn; w <- f$W[it, j]; zt <- H[, j] * 0; if (j %in% net$endogenous) zt <- zt + H %*% B[, j]
    for (k in cs[net$sm_mask[j, ]]) zt <- zt + B[j, k] * (H[, k] - H[, setdiff(cs, j)] %*% B[setdiff(cs, j), k])
    g <- crossprod(X[, it], zt) / nn; th <- sum(w * g) + lam * sum((S %*% w)^2); e <- eigen(S); u1 <- e$vectors[, 1] * sign(sum(e$vectors[, 1] * w)); dd <- e$values
    w1 <- u1 / sqrt(dd[1]); corr <- e$vectors[, -1, drop = FALSE] %*% (drop(t(e$vectors[, -1, drop = FALSE]) %*% g) / (dd[-1] * (dd[1] - dd[-1]))) / lam   # first-order expansion
    r <- rbind(r, c(resid = max(abs((th * S - lam * S %*% S) %*% w - g)) / lam, one_minus_cos_PC1 = 1 - cosv(w, u1), err_order0 = max(abs(w - w1)), err_order1 = max(abs(w - w1 - corr)), th_over_lam_minus_d1 = th / lam - dd[1])) }
  sg <- sign(colSums(cor_loadings(net, f$W))); res <- rbind(res, c(lambda = lam, apply(r, 2, max), maxdiff_paths_ModeA = max(abs(f$B * outer(sg, sg) - pA$path_coef)[net$sm_mask]))) }
print(signif(res, 4))
# PCA composites: paths
Wp <- net$mm_mask * 0; for (j in colnames(Wp)) { it <- which(net$mm_mask[, j]); Wp[it, j] <- if (length(it) > 1) eigen(crossprod(X[, it]))$vectors[, 1] else 1 }
Hp <- scale(X %*% Wp); Hp <- Hp * rep(sign(colSums(cor(X, Hp) * net$mm_mask)), each = nrow(Hp)); Bp <- net$sm_mask * 0
for (k in net$endogenous) { a <- which(net$sm_mask[, k]); Bp[a, k] <- solve(crossprod(Hp[, a, drop = FALSE]), crossprod(Hp[, a, drop = FALSE], Hp[, k])) }
cat("PC1 composites: max |path - PLS Mode A| =", round(max(abs(Bp - pA$path_coef)[net$sm_mask]), 4), "\n")
