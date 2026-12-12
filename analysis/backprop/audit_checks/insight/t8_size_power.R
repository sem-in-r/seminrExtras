# Size and power of two ways to test one unspecified path (C1 -> C4): in-sample t-test on construct scores vs
# cross-validated paired loss test (specified antecedents vs all upstream constructs), PLS Mode A refitted in every fold.
suppressMessages(library(seminr)); source("sim_population.R")
pop_b <- function(b) { Bpop <- Bmodel; Bpop["C1", "C4"] <- b; R <- diag(J); for (k in 2:J) for (i in 1:(k - 1)) R[i, k] <- R[k, i] <- sum(Bpop[1:(k - 1), k] * R[1:(k - 1), i])
  Sjj <- matrix(.2, K, K); Sjj[1, 2] <- Sjj[2, 1] <- .6; Sjj[3, 4] <- Sjj[4, 3] <- .5; diag(Sjj) <- 1; wt <- w0 / sqrt(drop(t(w0) %*% Sjj %*% w0)); Sig <- matrix(0, J * K, J * K)
  for (a in 1:J) for (b2 in 1:J) Sig[blk == a, blk == b2] <- if (a == b2) Sjj else R[a, b2] * (Sjj %*% wt) %*% t(Sjj %*% wt); list(Sig = Sig, heavy = FALSE) }
one <- function(pop, n, folds = 5) { d <- draw(pop, n); p <- suppressMessages(estimate_pls(d, mmA, sm)); H <- as.data.frame(p$construct_scores)
  t_in <- summary(lm(C4 ~ C2 + C3 + C1, H))$coefficients["C1", 4]
  fo <- sample(rep(1:folds, length.out = n)); dl <- numeric(n)
  for (k in 1:folds) { tr <- d[fo != k, ]; te <- d[fo == k, ]; pk <- suppressMessages(estimate_pls(tr, mmA, sm)); Htr <- as.data.frame(pk$construct_scores)
    Hte <- as.data.frame(scale(as.matrix(te[, rownames(pk$outer_weights)]), pk$meanData[rownames(pk$outer_weights)], pk$sdData[rownames(pk$outer_weights)]) %*% pk$outer_weights)
    e0 <- Hte$C4 - predict(lm(C4 ~ C2 + C3, Htr), Hte); e1 <- Hte$C4 - predict(lm(C4 ~ C2 + C3 + C1, Htr), Hte); dl[fo == k] <- e1^2 - e0^2 }
  c(p_t = t_in, p_cv = t.test(dl, alternative = "less")$p.value, cv_gain = -mean(dl)) }
args <- commandArgs(TRUE); REPS <- as.integer(args[1]); set.seed(99); t0 <- Sys.time()
for (n in c(100, 300)) for (b in c(0, .1, .2)) { r <- t(replicate(REPS, one(pop_b(b), n)))
  cat(sprintf("n=%4d  true C1->C4 = %.1f | reject at 5%%: in-sample t %.3f | CV paired (one-sided) %.3f | CV gain > 0 in %.3f of samples | mean CV gain %.4f\n", n, b, mean(r[, 1] < .05), mean(r[, 2] < .05), mean(r[, 3] > 0), mean(r[, 3]))) }
cat("seconds:", round(difftime(Sys.time(), t0, units = "secs")), "\n")
