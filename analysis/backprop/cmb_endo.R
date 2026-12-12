# Can an unmeasured construct handle (1) common method bias and (2) endogeneity?
# Two simulations with known true paths. Args: REPS CORES
options(width = 220); source("factor_losses.R"); source("sim_population.R")
args <- commandArgs(TRUE); REPS <- as.integer(args[1]); CORES <- as.integer(args[2])
bfgs <- function(v, s) optim(v, cb_loss, cb_grad, s = s, type = "ULS", method = "BFGS", control = list(maxit = 10000, reltol = 1e-14))
multi <- function(s, v0, k) lapply(seq_len(k), function(i) bfgs(v0 * if (i == 1) 1 else runif(length(v0), 0.5, 1.5), s))
best_of <- function(s, v0, k = 3) { o <- multi(s, v0, k); o[[which.min(sapply(o, `[[`, "value"))]] }
# standardized paths among the first J (trait) factors, signs aligned to positive trait loadings
trait_paths <- function(o, s, S0) { f <- cb_forward(o$par, s); k <- seq_len(ncol(S0)); sdl <- sqrt(diag(f$Phi))[k]; sg <- sign(colSums(f$p$Lam[, k, drop = FALSE])); sg[sg == 0] <- 1
  (f$p$B[k, k] * outer(sdl, 1 / sdl) * outer(sg, sg))[S0] }

# ---------- (1) Common method bias: a method factor that loads on every indicator --------------------
# Two versions of the unmeasured method construct:
#   blind  - loads on all 16 substantive indicators, nothing else identifies it
#   marker - four extra "marker" indicators measure only the method (e.g. a social-desirability scale),
#            which anchors the method factor
Rc <- diag(J); for (k in 2:J) for (i in 1:(k - 1)) Rc[i, k] <- Rc[k, i] <- sum(Bmodel[1:(k - 1), k] * Rc[1:(k - 1), i])
set.seed(11); gam_unequal <- sample(seq(0.20, 0.55, length.out = J * K)); mk <- paste0("mk", 1:4); STARTS <- 6
draw_cmb <- function(n, gam) { eta <- matrix(rnorm(n * J), n) %*% chol(Rc); m <- rnorm(n); lamv <- rep(lam, J)
  X <- eta[, blk] * rep(lamv, each = n) + outer(m, gam) + matrix(rnorm(n * J * K), n) * rep(sqrt(1 - lamv^2 - gam^2), each = n)
  setNames(as.data.frame(cbind(X, outer(m, rep(0.6, 4)) + matrix(rnorm(n * 4), n) * 0.8)), c(it, mk)) }     # markers always reflect the method
one_cmb <- function(n, gam) { d <- draw_cmb(n, gam); pls <- suppressMessages(estimate_pls(d[, it], mmA, sm)); s0 <- cb_setup(pls); S0 <- s0$S; p0 <- sum(s0$M)
  sb <- s0; sb$M <- cbind(s0$M, METHOD = TRUE); sb$S <- rbind(cbind(S0, METHOD = FALSE), METHOD = FALSE); sb$J <- J + 1; sb$idx$lam <- sum(sb$M)
  smk <- sb; smk$M <- rbind(sb$M, matrix(c(rep(FALSE, 4 * J), rep(TRUE, 4)), 4, J + 1, dimnames = list(mk, NULL))); smk$free_theta <- rep(TRUE, nrow(smk$M)); smk$idx$lam <- sum(smk$M); smk$idx$th <- nrow(smk$M)
  Z <- scale(d[, c(it, mk)]); smk$Sm <- cov(Z) * (n - 1) / n
  vb <- cb_start(sb); vb[p0 + seq_len(J * K)] <- 0.3; vm <- cb_start(smk); vm[p0 + seq_len(J * K)] <- 0.3; vm[p0 + J * K + 1:4] <- 0.5
  o0 <- bfgs(cb_start(s0), s0); ob <- multi(sb, vb, STARTS); om <- multi(smk, vm, STARTS)
  pick <- function(o, s) { val <- sapply(o, `[[`, "value"); P <- sapply(o, trait_paths, s = s, S0 = S0); b <- which.min(val); f <- cb_forward(o[[b]]$par, s)
    list(paths = P[, b], spread = max(apply(P[, val < min(val) + 1e-4, drop = FALSE], 1, function(z) diff(range(z)))),
         method_loading = mean(abs(f$p$Lam[seq_len(J * K), J + 1]) / sqrt(diag(f$Sig)[seq_len(J * K)])), boundary = any(abs(cov2cor(f$Phi)[upper.tri(f$Phi)]) > 0.97) || any(f$p$th < 1e-4)) }
  list(PLS = list(paths = pls$path_coef[pidx]), factor = list(paths = trait_paths(o0, s0, S0)), blind = pick(ob, sb), marker = pick(om, smk)) }
cells <- expand.grid(method = c("none", "equal 0.4", "unequal 0.20-0.55"), n = c(300, 1000), stringsAsFactors = FALSE)
set.seed(31); raw <- lapply(seq_len(nrow(cells)), function(i) { gam <- switch(cells$method[i], none = rep(0, J * K), `equal 0.4` = rep(0.4, J * K), gam_unequal)
  r <- parallel::mclapply(sample.int(1e8, REPS), function(sd) { set.seed(sd); tryCatch(one_cmb(cells$n[i], gam), error = function(e) NULL) }, mc.cores = CORES); r[sapply(r, is.list)] })
saveRDS(list(cells = cells, raw = raw, truth = Bmodel[pidx]), "results/cmb.rds"); tr <- Bmodel[pidx]; est <- c("PLS", "factor", "blind", "marker")
tabf <- function(f, who = est) cbind(cells, round(t(sapply(raw, function(r) sapply(who, function(m) f(do.call(rbind, lapply(r, function(z) z[[m]]$paths)), r, m)))), 3))
cat("===== (1) COMMON METHOD BIAS,", REPS, "replications,", STARTS, "starts per method-factor fit. factor = plain factor backprop; blind / marker = with unmeasured method factor\n")
cat("\nmedian estimate / true path, averaged over the 5 paths (1 = unbiased)\n"); print(tabf(function(P, r, m) mean(apply(P, 2, median) / tr)))
cat("\nmedian absolute error of a path estimate\n"); print(tabf(function(P, r, m) median(abs(sweep(P, 2, tr)))))
cat("\nstandard deviation of a path estimate over samples (average over paths)\n"); print(tabf(function(P, r, m) mean(apply(P, 2, sd))))
cat("\nshare of path estimates with the wrong sign\n"); print(tabf(function(P, r, m) mean(P < 0)))
cat("\nmethod-factor fits: median disagreement between equally good starts (largest path difference), share of samples at a boundary, mean |standardized method loading| (truth 0, 0.4, 0.375)\n")
print(cbind(cells, round(t(sapply(raw, function(r) unlist(lapply(c("blind", "marker"), function(m) c(setNames(median(sapply(r, function(z) z[[m]]$spread)), paste0(m, "_start_spread")), setNames(mean(sapply(r, function(z) z[[m]]$boundary)), paste0(m, "_boundary")), setNames(mean(sapply(r, function(z) z[[m]]$method_loading)), paste0(m, "_loading"))))))), 3)))

# ---------- (2) Endogeneity: an unobserved cause U of both X and Y; Z is an instrument for X ----------
cn3 <- c("Z", "X", "Y"); it3 <- paste0(rep(tolower(cn3), each = K), 1:K)
mm3 <- constructs(composite("Z", it3[1:4]), composite("X", it3[5:8]), composite("Y", it3[9:12])); sm3 <- relationships(paths("Z", "X"), paths("X", "Y"))
draw_endo <- function(n, zx) { Z <- rnorm(n); U <- rnorm(n); X <- zx * Z + 0.5 * U + sqrt(1 - zx^2 - 0.25) * rnorm(n); Y <- 0.3 * X + 0.4 * U + sqrt(0.63) * rnorm(n)   # true effect of X on Y is 0.3
  eta <- cbind(Z, X, Y); setNames(as.data.frame(eta[, rep(1:3, each = K)] * rep(rep(lam, 3), each = n) + matrix(rnorm(n * 3 * K), n) * rep(sqrt(1 - rep(lam, 3)^2), each = n)), it3) }
with_confounder <- function(s0) { s <- s0; s$psi_pairs <- matrix(c(2, 3), 1, dimnames = list(NULL, c("row", "col"))); s$idx$psi <- 1; s }   # unmeasured common cause of X and Y = correlated disturbances
one_endo <- function(n, zx) { d <- draw_endo(n, zx); pls <- suppressMessages(estimate_pls(d, mm3, sm3)); s0 <- cb_setup(pls); s1 <- with_confounder(s0)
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
