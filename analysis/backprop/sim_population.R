# Populations, data generation and model specifications shared by the simulations
J <- 4; K <- 4; cn <- paste0("C", 1:J); it <- paste0("x", rep(1:J, each = K), rep(1:K, J)); blk <- rep(1:J, each = K)
Bmodel <- matrix(0, J, J, dimnames = list(cn, cn)); Bmodel["C1","C2"] <- .5; Bmodel["C1","C3"] <- .3; Bmodel["C2","C3"] <- .4; Bmodel["C2","C4"] <- .2; Bmodel["C3","C4"] <- .5
pidx <- which(Bmodel != 0); endo_items <- it[blk > 1]
w0 <- c(.6, .4, .25, .1); lam <- c(.8, .7, .6, .5)
population <- function(scenario, type) {
  Bpop <- Bmodel; if (scenario == "omitted_path") Bpop["C1", "C4"] <- .3     # the data have a path the model leaves out
  R <- diag(J); dimnames(R) <- list(cn, cn)
  for (k in 2:J) for (i in 1:(k - 1)) R[i, k] <- R[k, i] <- sum(Bpop[1:(k - 1), k] * R[1:(k - 1), i])
  stopifnot(all(sapply(2:J, function(k) sum(Bpop[, k] * R[, k])) < 1))
  Sjj <- matrix(.2, K, K); Sjj[1, 2] <- Sjj[2, 1] <- .6; Sjj[3, 4] <- Sjj[4, 3] <- .5
  if (scenario == "collinear") Sjj[] <- .8
  diag(Sjj) <- 1; wtrue <- w0 / sqrt(drop(t(w0) %*% Sjj %*% w0))
  if (type == "composite") { Sig <- matrix(0, J * K, J * K)
    for (a in 1:J) for (b in 1:J) Sig[blk == a, blk == b] <- if (a == b) Sjj else R[a, b] * (Sjj %*% wtrue) %*% t(Sjj %*% wtrue)
  } else { Lam <- matrix(0, J * K, J); for (a in 1:J) Lam[blk == a, a] <- lam; Sig <- Lam %*% R %*% t(Lam); diag(Sig) <- 1 }
  dimnames(Sig) <- list(it, it); stopifnot(min(eigen(Sig)$values) > 0)
  # reference values for the model's paths: population regression of each construct on the model's antecedents
  ref <- Bmodel * 0; for (k in 2:J) { a <- which(Bmodel[, k] != 0); ref[a, k] <- solve(R[a, a], R[a, k]) }
  bound <- function(xblocks) sqrt(mean(unlist(lapply(2:J, function(k) { x <- it[blk %in% xblocks(k)]; y <- it[blk == k]; diag(Sig[y, y] - Sig[y, x] %*% solve(Sig[x, x], Sig[x, y])) }))))
  list(Sig = Sig, truth = ref[pidx], wtrue = wtrue, heavy = scenario == "heavy_tails",
       bound_DA = bound(function(k) which(Bmodel[, k] != 0)), bound_EA = bound(function(k) 1)) }
draw <- function(pop, n) { Z <- matrix(rnorm(n * J * K), n) %*% chol(pop$Sig)
  if (pop$heavy) Z <- Z * sqrt(3 / rchisq(n, 5))                              # multivariate t, 5 df, same covariance
  setNames(as.data.frame(Z), it) }
mk <- function(f, ...) do.call(constructs, lapply(1:J, function(a) f(cn[a], it[blk == a], ...)))
mmA <- mk(composite, weights = mode_A); mmB <- mk(composite, weights = mode_B); mmR <- mk(reflective)
sm <- relationships(paths("C1", c("C2", "C3")), paths("C2", c("C3", "C4")), paths("C3", "C4"))
rmse <- function(P, test) sqrt(mean((as.matrix(test[, endo_items]) - as.matrix(P[, endo_items]))^2))
