# Simulation with known population parameters.
# Two populations with the same structural model: (a) composite, (b) common factor.
options(width=220); source("harness.R")
args <- commandArgs(TRUE); REPS <- as.integer(args[1]); OUT <- args[2]
J <- 4; K <- 4; cn <- paste0("C", 1:J); it <- paste0("x", rep(1:J, each = K), rep(1:K, J))
Btrue <- matrix(0, J, J, dimnames = list(cn, cn)); Btrue["C1","C2"] <- .5; Btrue["C1","C3"] <- .3; Btrue["C2","C3"] <- .4; Btrue["C2","C4"] <- .2; Btrue["C3","C4"] <- .5
R <- diag(J); dimnames(R) <- list(cn, cn)                       # construct correlations implied by the paths
for (k in 2:J) for (i in 1:(k - 1)) R[i, k] <- R[k, i] <- sum(Btrue[1:(k - 1), k] * R[1:(k - 1), i])
stopifnot(all(sapply(2:J, function(k) sum(Btrue[, k] * R[, k])) < 1))
blk <- rep(1:J, each = K)
# (a) composite population
Sjj <- matrix(.2, K, K); Sjj[1, 2] <- Sjj[2, 1] <- .6; Sjj[3, 4] <- Sjj[4, 3] <- .5; diag(Sjj) <- 1
w0 <- c(.6, .4, .25, .1); wtrue <- w0 / sqrt(drop(t(w0) %*% Sjj %*% w0))
Sig_c <- matrix(0, J * K, J * K, dimnames = list(it, it))
for (a in 1:J) for (b in 1:J) Sig_c[blk == a, blk == b] <- if (a == b) Sjj else R[a, b] * (Sjj %*% wtrue) %*% t(Sjj %*% wtrue)
# (b) common factor population
lam <- c(.8, .7, .6, .5); Lam <- matrix(0, J * K, J); for (a in 1:J) Lam[blk == a, a] <- lam
Sig_f <- Lam %*% R %*% t(Lam); diag(Sig_f) <- 1; dimnames(Sig_f) <- list(it, it)
stopifnot(min(eigen(Sig_c)$values) > 0, min(eigen(Sig_f)$values) > 0)
draw <- function(Sig, n) as.data.frame(matrix(rnorm(n * nrow(Sig)), n) %*% chol(Sig), col.names = it) |> setNames(it)
mk <- function(f, ...) do.call(constructs, lapply(1:J, function(a) f(cn[a], it[blk == a], ...)))
mmA <- mk(composite, weights = mode_A); mmB <- mk(composite, weights = mode_B); mmR <- mk(reflective)
sm <- relationships(paths("C1", c("C2", "C3")), paths("C2", c("C3", "C4")), paths("C3", "C4"))
pidx <- which(Btrue != 0); endo_items <- it[blk > 1]
gs <- function(l) loss_sum(list(loss_structural(), loss_measurement()), c(1, l))
fitters <- list(PLS_modeA = fit_pls(mmA, sm), PLS_modeB = fit_pls(mmB, sm), BP_structural = fit_bp(mmA, sm, gs(0)),
                BP_lam0.25 = fit_bp(mmA, sm, gs(.25)), BP_gsca = fit_bp(mmA, sm, gs(1)), BP_lam4 = fit_bp(mmA, sm, gs(4)))
one <- function(Sig, n, test) { d <- draw(Sig, n); out <- list()
  for (m in names(fitters)) { f <- tryCatch(fitters[[m]](d), error = function(e) NULL)
    out[[m]] <- if (is.null(f)) NULL else { sg <- sign(colSums(f$Lp + cor_loadings(f$net, f$W))); W <- sweep(f$W, 2, sg, "*")
      c(paths = (f$B * outer(sg, sg))[pidx], wcos = mean(sapply(1:J, function(a) sum(W[blk == a, a] * wtrue) / sqrt(sum(W[blk == a, a]^2) * sum(wtrue^2)))),
        rmse = sqrt(mean((as.matrix(test[, endo_items]) - lab_predict(f, test, "DA")[, endo_items])^2)), conv = isFALSE(f$converged) * -1 + 1) } }
  for (m in c("PLSc", "CBSEM")) out[[m]] <- tryCatch({
    f <- if (m == "PLSc") suppressWarnings(suppressMessages(estimate_pls(d, mmR, sm))) else suppressMessages(estimate_cbsem(d, mmR, sm, estimator = "ML", se = "none", test = "none"))
    pr <- suppressWarnings(predict(f, test, predict_DA))
    c(paths = f$path_coef[cbind(cn[row(Btrue)[pidx]], cn[col(Btrue)[pidx]])], wcos = NA, rmse = sqrt(mean((as.matrix(test[, endo_items]) - as.matrix(pr$predicted_items[, endo_items]))^2)), conv = 1) }, error = function(e) NULL)
  out }
cells <- expand.grid(pop = c("composite", "factor"), n = c(100, 250, 1000), stringsAsFactors = FALSE)
set.seed(2026); res <- list()
for (i in seq_len(nrow(cells))) { Sig <- if (cells$pop[i] == "composite") Sig_c else Sig_f; test <- draw(Sig, 3000)
  seeds <- sample.int(1e8, REPS); t0 <- Sys.time()
  r <- parallel::mclapply(seeds, function(s) { set.seed(s); one(Sig, cells$n[i], test) }, mc.cores = 4)
  res[[i]] <- r; cat(cells$pop[i], cells$n[i], "done in", round(difftime(Sys.time(), t0, units = "secs")), "s\n") }
# Bayes-optimal DA prediction error in each population (lower bound for RMSE)
bayes <- sapply(list(composite = Sig_c, factor = Sig_f), function(Sig) sqrt(mean(unlist(lapply(2:J, function(k) { x <- it[blk %in% which(Btrue[, k] != 0)]; y <- it[blk == k]
  diag(Sig[y, y] - Sig[y, x] %*% solve(Sig[x, x], Sig[x, y])) })))))
saveRDS(list(cells = cells, res = res, truth = Btrue[pidx], path_names = paste0(cn[row(Btrue)[pidx]], ">", cn[col(Btrue)[pidx]]), bayes = bayes, wtrue = wtrue), OUT)
