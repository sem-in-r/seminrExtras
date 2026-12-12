# (b) does the Mode A / Mode B crossover move with block size K? composite population, same structural model, PLS only
suppressMessages(library(seminr)); source("harness.R")
J <- 4; cn <- paste0("C", 1:J); Bm <- matrix(0, J, J, dimnames = list(cn, cn)); Bm["C1","C2"] <- .5; Bm["C1","C3"] <- .3; Bm["C2","C3"] <- .4; Bm["C2","C4"] <- .2; Bm["C3","C4"] <- .5
R <- diag(J); for (k in 2:J) for (i in 1:(k - 1)) R[i, k] <- R[k, i] <- sum(Bm[1:(k - 1), k] * R[1:(k - 1), i])
smx <- relationships(paths("C1", c("C2", "C3")), paths("C2", c("C3", "C4")), paths("C3", "C4"))
args <- commandArgs(TRUE); REPS <- as.integer(args[1]); set.seed(7)
for (K in c(2, 4, 8)) { it <- paste0("x", rep(1:J, each = K), "_", rep(1:K, J)); blk <- rep(1:J, each = K); w0 <- rep(c(.6, .4, .25, .1), length.out = K)
  Sjj <- matrix(.2, K, K); for (j in seq(1, K - 1, 2)) Sjj[j, j + 1] <- Sjj[j + 1, j] <- if (j %% 4 == 1) .6 else .5; diag(Sjj) <- 1; wt <- w0 / sqrt(drop(t(w0) %*% Sjj %*% w0))
  Sig <- matrix(0, J * K, J * K); for (a in 1:J) for (b in 1:J) Sig[blk == a, blk == b] <- if (a == b) Sjj else R[a, b] * (Sjj %*% wt) %*% t(Sjj %*% wt); dimnames(Sig) <- list(it, it); ch <- chol(Sig)
  dr <- function(n) setNames(as.data.frame(matrix(rnorm(n * J * K), n) %*% ch), it); endo <- it[blk > 1]
  mk <- function(wm) do.call(constructs, lapply(1:J, function(a) composite(cn[a], it[blk == a], weights = wm))); fA <- fit_pls(mk(mode_A), smx); fB <- fit_pls(mk(mode_B), smx)
  res <- sapply(c(100, 300, 1000), function(n) rowMeans(replicate(REPS, { d <- dr(n); te <- dr(2000)
    opt <- sqrt(mean(unlist(lapply(2:J, function(k) { xx <- it[blk %in% which(Bm[, k] != 0)]; y <- it[blk == k]; (as.matrix(te[, y]) - as.matrix(te[, xx]) %*% solve(Sig[xx, xx], Sig[xx, y]))^2 }))))
    rm <- function(f) sqrt(mean((as.matrix(te[, endo]) - lab_predict(f(d), te, "DA")[, endo])^2)); 100 * (c(A = rm(fA), B = rm(fB)) / opt - 1) })))
  n <- c(100, 300, 1000); cA <- coef(lm(res["A", ] ~ I(1 / n))); cB <- coef(lm(res["B", ] ~ I(1 / n)))
  cat(sprintf("K=%d items/block | DA excess %% at n=100/300/1000: Mode A %.2f %.2f %.2f | Mode B %.2f %.2f %.2f | fit a+b/n: A a=%.3f b=%.0f, B a=%.3f b=%.0f | crossover n* = %.0f\n",
              K, res[1, 1], res[1, 2], res[1, 3], res[2, 1], res[2, 2], res[2, 3], cA[1], cA[2], cB[1], cB[2], (cB[2] - cA[2]) / (cA[1] - cB[1]))) }
