# Does Mode B's extra out-of-sample error concentrate on the first endogenous layer (construct whose antecedents are all exogenous)?
suppressMessages(library(seminr)); source("harness.R"); source("sim_population.R")
mkpop <- function(b12) { Bp <- Bmodel; Bp["C1", "C2"] <- b12; R <- diag(J); for (k in 2:J) for (i in 1:(k - 1)) R[i, k] <- R[k, i] <- sum(Bp[1:(k - 1), k] * R[1:(k - 1), i])
  Sjj <- matrix(.2, K, K); Sjj[1, 2] <- Sjj[2, 1] <- .6; Sjj[3, 4] <- Sjj[4, 3] <- .5; diag(Sjj) <- 1; wt <- w0 / sqrt(drop(t(w0) %*% Sjj %*% w0)); Sig <- matrix(0, J * K, J * K)
  for (a in 1:J) for (b in 1:J) Sig[blk == a, blk == b] <- if (a == b) Sjj else R[a, b] * (Sjj %*% wt) %*% t(Sjj %*% wt); dimnames(Sig) <- list(it, it)
  list(Sig = Sig, heavy = FALSE, R2 = sapply(2:J, function(k) sum(Bp[, k] * R[, k]))) }
fA <- fit_pls(mmA, sm); fB <- fit_pls(mmB, sm); args <- commandArgs(TRUE); REPS <- as.integer(args[1]); set.seed(3)
for (b12 in c(.5, .75)) { pop <- mkpop(b12); r <- replicate(REPS, { d <- draw(pop, 100); te <- draw(pop, 2000)
    mse <- function(f) { E <- (as.matrix(te[, it]) - lab_predict(f(d), te, "DA")[, it])^2; sapply(2:J, function(k) mean(E[, blk == k])) }
    opt <- sapply(2:J, function(k) { x <- it[blk %in% which(Bmodel[, k] != 0)]; y <- it[blk == k]; mean((as.matrix(te[, y]) - as.matrix(te[, x]) %*% solve(pop$Sig[x, x], pop$Sig[x, y]))^2) })
    c(100 * (mse(fA) / opt - 1), 100 * (mse(fB) / opt - 1)) })
  m <- matrix(rowMeans(r), 2, byrow = TRUE, dimnames = list(c("Mode A", "Mode B"), c("C2 (layer 1)", "C3", "C4"))); cat("\nC1->C2 =", b12, "| population R2 of C2, C3, C4:", round(pop$R2, 2), "| n = 100 | excess MSE % over optimal, by outcome block\n"); print(round(rbind(m, `B minus A` = m[2, ] - m[1, ]), 2)) }
