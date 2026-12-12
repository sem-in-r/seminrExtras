# (a) Is "PLS unbiased under common method variance" an identity or a coincidence?  (b) Is the method-factor model identified when there is no method variance?
options(width = 200); source("factor_losses.R"); source("sim_population.R")
Rc <- diag(J); for (k in 2:J) for (i in 1:(k - 1)) Rc[i, k] <- Rc[k, i] <- sum(Bmodel[1:(k - 1), k] * Rc[1:(k - 1), i])
lamv <- rep(lam, J); Lam <- matrix(0, J * K, J); for (a in 1:J) Lam[blk == a, a] <- lam
popS <- function(gam) { S <- Lam %*% Rc %*% t(Lam) + tcrossprod(gam); diag(S) <- 1; dimnames(S) <- list(it, it); S }
# (a) population paths of equal-weight composites (regressions of the model among sum scores), by path, over a grid of method loadings
Wsum <- matrix(0, J * K, J); for (a in 1:J) Wsum[blk == a, a] <- 1
paths_of <- function(S, W) { R <- cov2cor(t(W) %*% S %*% W); b <- Bmodel * 0; for (k in 2:J) { a <- which(Bmodel[, k] != 0); b[a, k] <- solve(R[a, a], R[a, k]) }; b[pidx] }
g <- c(0, .2, .3, .34, .4, .5); tab <- t(sapply(g, function(x) paths_of(popS(rep(x, J * K)), Wsum) / Bmodel[pidx]))
dimnames(tab) <- list(paste0("gamma=", g), c("C1>C2(.5)", "C1>C3(.3)", "C2>C3(.4)", "C2>C4(.2)", "C3>C4(.5)")); cat("(a) population ratio estimate/true, equal-weight composites\n"); print(round(cbind(tab, mean = rowMeans(tab)), 3))
# same with real PLS Mode A on one big sample, gamma = 0.4
set.seed(1); n <- 30000; draw_cmb <- function(n, gam) { eta <- matrix(rnorm(n * J), n) %*% chol(Rc); m <- rnorm(n)
  X <- eta[, blk] * rep(lamv, each = n) + outer(m, gam) + matrix(rnorm(n * J * K), n) * rep(sqrt(1 - lamv^2 - gam^2), each = n); setNames(as.data.frame(X), it) }
for (x in c(0, .4)) { p <- suppressMessages(estimate_pls(draw_cmb(n, rep(x, J * K)), mmA, sm)); cat("PLS Mode A, n=30000, gamma =", x, ": ratio by path", round(p$path_coef[pidx] / Bmodel[pidx], 3), "| mean", round(mean(p$path_coef[pidx] / Bmodel[pidx]), 3), "\n") }
# vary the size of the true paths instead (all paths scaled by s), gamma fixed at 0.4: the 'cancellation' moves
cat("ratio (mean over paths) at gamma=0.4 when every true path is multiplied by s:\n")
for (s in c(.5, .75, 1, 1.25)) { B2 <- Bmodel * s; R2 <- diag(J); for (k in 2:J) for (i in 1:(k - 1)) R2[i, k] <- R2[k, i] <- sum(B2[1:(k - 1), k] * R2[1:(k - 1), i])
  S <- Lam %*% R2 %*% t(Lam) + .16; diag(S) <- 1; R <- cov2cor(t(Wsum) %*% S %*% Wsum); b <- sapply(2:J, function(k) { a <- which(Bmodel[, k] != 0); solve(R[a, a], R[a, k]) }); cat("  s =", s, ":", round(mean(unlist(b) / B2[pidx]), 3), "\n") }
# (b) identification of factor + method factor on the exact population covariance matrix
pls <- suppressMessages(estimate_pls(draw_cmb(500, rep(0, J * K)), mmA, sm)); s0 <- cb_setup(pls)
s1 <- s0; s1$M <- cbind(s0$M, METHOD = TRUE); s1$S <- rbind(cbind(s0$S, METHOD = FALSE), METHOD = FALSE); s1$J <- J + 1; s1$idx$lam <- sum(s1$M)
bfgs <- function(v, s) optim(v, cb_loss, cb_grad, s = s, type = "ULS", method = "BFGS", control = list(maxit = 10000, reltol = 1e-16))
stdp <- function(o, s) { f <- cb_forward(o$par, s); sdl <- sqrt(diag(f$Phi)); B <- f$p$B * outer(sdl, 1 / sdl); k <- 1:J; sg <- sign(colSums(f$p$Lam[, k])); (B[k, k] * outer(sg, sg))[s0$S] }
for (x in c(0, .4)) { s1$Sm <- popS(rep(x, J * K)); cat("\n(b) population covariance, true method loading", x, "- factor+method model from different starting method loadings:\n")
  out <- sapply(c(0.01, 0.15, 0.3, 0.45), function(st) { v1 <- cb_start(s1); v1[sum(s0$M) + seq_len(J * K)] <- st; o <- bfgs(v1, s1); f <- cb_forward(o$par, s1)
    c(start = st, loss = o$value, est_method_loading = mean(abs(f$p$Lam[, J + 1] / sqrt(diag(f$Sig)))), mean_ratio = mean(stdp(o, s1) / Bmodel[pidx]), ratio = stdp(o, s1) / Bmodel[pidx]) }); print(signif(out, 3)) }
