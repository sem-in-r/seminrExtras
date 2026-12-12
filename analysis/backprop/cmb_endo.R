# Can an unmeasured construct handle (1) common method bias and (2) endogeneity?
# Two simulations with known true paths. Args: REPS CORES
options(width = 220); source("factor_losses.R"); source("sim_population.R")
args <- commandArgs(TRUE); REPS <- as.integer(args[1]); CORES <- as.integer(args[2])
bfgs <- function(v, s) optim(v, cb_loss, cb_grad, s = s, type = "ULS", method = "BFGS", control = list(maxit = 10000, reltol = 1e-14))
best_of <- function(s, v0, k = 3) Reduce(function(x, y) if (y$value < x$value) y else x, lapply(seq_len(k), function(i) bfgs(v0 * if (i == 1) 1 else runif(length(v0), 0.6, 1.4), s)))
std_paths <- function(o, s, S0) { f <- cb_forward(o$par, s); sdl <- sqrt(diag(f$Phi)); sg <- sign(colSums(f$p$Lam * (row(f$p$Lam) > 0))); B <- f$p$B * outer(sdl, 1 / sdl)
  k <- seq_len(ncol(S0)); sg <- sign(colSums((f$p$Lam * s$M)[, k, drop = FALSE] * S0mask[, k, drop = FALSE])); (B[k, k] * outer(sg, sg))[S0] }

# ---------- (1) Common method bias: a method factor that loads on every indicator --------------------
Rc <- diag(J); for (k in 2:J) for (i in 1:(k - 1)) Rc[i, k] <- Rc[k, i] <- sum(Bmodel[1:(k - 1), k] * Rc[1:(k - 1), i])
set.seed(11); gam_unequal <- sample(seq(0.20, 0.55, length.out = J * K))
draw_cmb <- function(n, gam) { eta <- matrix(rnorm(n * J), n) %*% chol(Rc); m <- rnorm(n); lamv <- rep(lam, J)
  X <- eta[, blk] * rep(lamv, each = n) + outer(m, gam) + matrix(rnorm(n * J * K), n) * rep(sqrt(1 - lamv^2 - gam^2), each = n); setNames(as.data.frame(X), it) }
one_cmb <- function(n, gam) { d <- draw_cmb(n, gam); pls <- suppressMessages(estimate_pls(d, mmA, sm)); s0 <- cb_setup(pls); S0mask <<- s0$M
  s1 <- s0; s1$M <- cbind(s0$M, METHOD = TRUE); s1$S <- rbind(cbind(s0$S, METHOD = FALSE), METHOD = FALSE); s1$J <- J + 1; s1$idx$lam <- sum(s1$M)   # method factor: loads on all items, uncorrelated
  o0 <- bfgs(cb_start(s0), s0); v1 <- cb_start(s1); v1[sum(s0$M) + seq_len(J * K)] <- 0.3; o1 <- best_of(s1, v1)
  f1 <- cb_forward(o1$par, s1)
  list(PLS_modeA = pls$path_coef[pidx], factor_backprop = std_paths(o0, s0, s0$S), factor_backprop_method = std_paths(o1, s1, s0$S),
       method_loading = mean(abs(f1$p$Lam[, J + 1] / sqrt(diag(f1$Sig))))) }
S0mask <- NULL
cells <- expand.grid(method = c("none", "equal 0.4", "unequal 0.20-0.55"), n = c(300, 1000), stringsAsFactors = FALSE)
set.seed(31); cat("===== (1) COMMON METHOD BIAS: median estimate / true path (1 = unbiased), and median absolute error\n")
tab <- t(sapply(seq_len(nrow(cells)), function(i) { gam <- switch(cells$method[i], none = rep(0, J * K), `equal 0.4` = rep(0.4, J * K), gam_unequal)
  r <- parallel::mclapply(sample.int(1e8, REPS), function(sd) { set.seed(sd); tryCatch(one_cmb(cells$n[i], gam), error = function(e) NULL) }, mc.cores = CORES); r <- r[sapply(r, is.list)]
  out <- unlist(lapply(c("PLS_modeA", "factor_backprop", "factor_backprop_method"), function(m) { P <- do.call(rbind, lapply(r, `[[`, m)); c(mean(apply(P, 2, median) / Bmodel[pidx]), median(abs(sweep(P, 2, Bmodel[pidx])))) }))
  c(out, mean(sapply(r, `[[`, "method_loading")), mean(gam), length(r)) }))
colnames(tab) <- c("PLS_ratio", "PLS_abs_err", "factor_ratio", "factor_abs_err", "factor+method_ratio", "factor+method_abs_err", "est_method_loading", "true_method_loading", "reps"); print(cbind(cells, round(tab, 3)))

# ---------- (2) Endogeneity: an unobserved cause U of both X and Y; Z is an instrument for X ----------
cn3 <- c("Z", "X", "Y"); it3 <- paste0(rep(tolower(cn3), each = K), 1:K)
mm3 <- constructs(composite("Z", it3[1:4]), composite("X", it3[5:8]), composite("Y", it3[9:12])); sm3 <- relationships(paths("Z", "X"), paths("X", "Y"))
draw_endo <- function(n, zx) { Z <- rnorm(n); U <- rnorm(n); X <- zx * Z + 0.5 * U + sqrt(1 - zx^2 - 0.25) * rnorm(n); Y <- 0.3 * X + 0.4 * U + sqrt(0.63) * rnorm(n)   # true effect of X on Y is 0.3
  eta <- cbind(Z, X, Y); setNames(as.data.frame(eta[, rep(1:3, each = K)] * rep(rep(lam, 3), each = n) + matrix(rnorm(n * 3 * K), n) * rep(sqrt(1 - rep(lam, 3)^2), each = n)), it3) }
with_confounder <- function(s0) { s <- s0; s$psi_pairs <- matrix(c(2, 3), 1, dimnames = list(NULL, c("row", "col"))); s$idx$psi <- 1; s }   # unmeasured common cause of X and Y = correlated disturbances
one_endo <- function(n, zx) { d <- draw_endo(n, zx); pls <- suppressMessages(estimate_pls(d, mm3, sm3)); s0 <- cb_setup(pls); S0mask <<- s0$M; s1 <- with_confounder(s0)
  o0 <- bfgs(cb_start(s0), s0); o1 <- best_of(s1, cb_start(s1)); xy <- function(o, s) { f <- cb_forward(o$par, s); sdl <- sqrt(diag(f$Phi)); f$p$B[2, 3] * sdl[2] / sdl[3] * sign(sum(f$p$Lam[, 2])) * sign(sum(f$p$Lam[, 3])) }
  c(PLS_modeA = pls$path_coef["X", "Y"], factor_backprop = xy(o0, s0), factor_backprop_confounder = xy(o1, s1)) }
cells2 <- expand.grid(instrument = c("strong (Z->X 0.5)", "weak (Z->X 0.15)"), n = c(300, 1000), stringsAsFactors = FALSE)
set.seed(32); cat("\n===== (2) ENDOGENEITY: estimate of X -> Y (truth 0.30; the confounded association is about 0.50)\n")
tab2 <- t(sapply(seq_len(nrow(cells2)), function(i) { zx <- if (grepl("strong", cells2$instrument[i])) 0.5 else 0.15
  r <- parallel::mclapply(sample.int(1e8, REPS), function(sd) { set.seed(sd); tryCatch(one_endo(cells2$n[i], zx), error = function(e) NULL) }, mc.cores = CORES); r <- do.call(rbind, r[sapply(r, is.numeric)])
  c(median = apply(r, 2, median), iqr = apply(r, 2, IQR), reps = nrow(r)) })); print(cbind(cells2, round(tab2, 3)))
# Without an instrument the confounder is not identified: same loss, different paths
set.seed(5); d <- draw_endo(1000, 0.5); mm2 <- constructs(composite("X", it3[5:8]), composite("Y", it3[9:12])); pls <- suppressMessages(estimate_pls(d, mm2, relationships(paths("X", "Y")))); s <- cb_setup(pls)
s$psi_pairs <- matrix(c(1, 2), 1, dimnames = list(NULL, c("row", "col"))); s$idx$psi <- 1
ms <- sapply(1:8, function(i) { o <- bfgs(cb_start(s) * runif(length(cb_start(s)), 0.3, 1.7), s); f <- cb_forward(o$par, s); sdl <- sqrt(diag(f$Phi)); c(loss = o$value, X_to_Y = unname(f$p$B[1, 2] * sdl[1] / sdl[2]), confounding = f$p$Psi[1, 2]) })
cat("\nNo instrument (X -> Y plus an unmeasured common cause), 8 starts on one sample of 1000:\n"); print(round(ms, 4))
