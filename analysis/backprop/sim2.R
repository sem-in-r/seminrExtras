# Extended simulation: robustness of the method comparison to heavy tails, an omitted
# structural path, and collinear formative blocks. Args: REPS OUT CORES
options(width=220); source("harness.R"); source("losses2.R")
args <- commandArgs(TRUE); REPS <- as.integer(args[1]); OUT <- args[2]; CORES <- as.integer(args[3])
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
gs <- function(l) loss_sum(list(loss_structural(), loss_measurement()), c(1, l))
fitters <- list(PLS_modeA = fit_pls(mmA, sm), PLS_modeB = fit_pls(mmB, sm), BP_structural = fit_bp(mmA, sm, gs(0)),
                BP_lam0.25 = fit_bp(mmA, sm, gs(.25)), BP_gsca = fit_bp(mmA, sm, gs(1)), BP_lam4 = fit_bp(mmA, sm, gs(4)),
                BP_gsca_EA = fit_bp2(mmA, sm, loss_gsca_EA(1, 1)))
rmse <- function(P, test) sqrt(mean((as.matrix(test[, endo_items]) - as.matrix(P[, endo_items]))^2))
one <- function(pop, n) { d <- draw(pop, n); test <- draw(pop, 3000); out <- list()   # a fresh test set for every replication
  for (m in names(fitters)) { f <- tryCatch(fitters[[m]](d), error = function(e) NULL)
    out[[m]] <- if (is.null(f)) NULL else { sg <- sign(colSums(cor_loadings(f$net, f$W))); W <- sweep(f$W, 2, sg, "*")
      c(paths = (f$B * outer(sg, sg))[pidx], wcos = mean(sapply(1:J, function(a) sum(W[blk == a, a] * pop$wtrue) / sqrt(sum(W[blk == a, a]^2) * sum(pop$wtrue^2)))),
        rmse_DA = rmse(lab_predict(f, test, "DA"), test), rmse_EA = rmse(lab_predict(f, test, "EA"), test), conv = as.numeric(!isFALSE(f$converged))) } }
  for (m in c("PLSc", "CBSEM")) out[[m]] <- tryCatch({
    f <- if (m == "PLSc") suppressWarnings(suppressMessages(estimate_pls(d, mmR, sm))) else suppressMessages(estimate_cbsem(d, mmR, sm, estimator = "ML", se = "none", test = "none"))
    pr <- function(tq) tryCatch(rmse(suppressWarnings(predict(f, test, tq))$predicted_items, test), error = function(e) NA)
    c(paths = f$path_coef[cbind(cn[row(Bmodel)[pidx]], cn[col(Bmodel)[pidx]])], wcos = NA, rmse_DA = pr(predict_DA), rmse_EA = pr(predict_EA), conv = 1) }, error = function(e) NULL)
  opt <- function(xblocks) sqrt(mean(unlist(lapply(2:J, function(k) { x <- it[blk %in% xblocks(k)]; y <- it[blk == k]
    (as.matrix(test[, y]) - as.matrix(test[, x]) %*% solve(pop$Sig[x, x], pop$Sig[x, y]))^2 }))))
  out$optimal <- c(rmse_DA = opt(function(k) which(Bmodel[, k] != 0)), rmse_EA = opt(function(k) 1))
  out }
cells <- rbind(expand.grid(scenario = c("base", "heavy_tails", "omitted_path"), pop = c("composite", "factor"), n = c(100, 300, 1000), stringsAsFactors = FALSE),
               data.frame(scenario = "collinear", pop = "composite", n = c(100, 300, 1000)))
set.seed(2027); res <- pops <- list()
for (i in seq_len(nrow(cells))) { pop <- population(cells$scenario[i], cells$pop[i])
  seeds <- sample.int(1e8, REPS); t0 <- Sys.time()
  res[[i]] <- parallel::mclapply(seeds, function(s) { set.seed(s); one(pop, cells$n[i]) }, mc.cores = CORES); pops[[i]] <- pop[-1]
  cat(cells$scenario[i], cells$pop[i], cells$n[i], "done in", round(difftime(Sys.time(), t0, units = "secs")), "s\n")
  saveRDS(list(cells = cells, res = res, pops = pops, path_names = paste0(cn[row(Bmodel)[pidx]], ">", cn[col(Bmodel)[pidx]])), OUT) }
