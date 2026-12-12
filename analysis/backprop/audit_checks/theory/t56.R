options(width = 200); suppressMessages(library(seminr)); source("graph_losses.R"); source("sim_population.R")
cat("===== Task 5: what tanh hidden units can represent\n")
set.seed(1); n <- 2000; Z <- matrix(rnorm(2 * n), n); r2 <- function(y, m, dec = 1e-5) max(sapply(1:3, function(s) { h <- hidden_net(Z, y, m, decay = dec, seed = s); 1 - sum((y - hidden_predict(h, Z))^2) / sum((y - mean(y))^2) }))
yi <- Z[, 1] * Z[, 2]; yq <- Z[, 1]^2
cat("in-sample R2 (linear part + m tanh units with bias; best of 3 starts)\n"); print(round(rbind(interaction_z1z2 = sapply(0:3, function(m) r2(yi, m)), quadratic_z1sq = sapply(0:3, function(m) r2(yq, m))), 3))
# linear hidden units: Z b + Z A C  ==  Z (b + A C)
y2 <- cbind(Z %*% c(.5, .3) + rnorm(n), Z %*% c(.2, -.4) + rnorm(n)); ols <- sum(resid(lm(y2 ~ Z))^2) / n
fl <- function(v) { Z1 <- cbind(1, Z); sum((y2 - Z1 %*% matrix(v[1:6], 3) - (Z1 %*% v[7:9]) %*% t(v[10:11]))^2) / n }
cat("linear hidden unit added to the linear paths: loss", format(optim(rnorm(11, 0, .3), fl, method = "BFGS", control = list(reltol = 1e-14))$value, digits = 9), "| OLS loss", format(ols, digits = 9), "\n")

cat("\n===== Task 6a: common-factor population, composite paths relative to the truth\n")
paths_from <- function(R) { out <- Bmodel * 0; for (k in 2:J) { a <- which(Bmodel[, k] != 0); out[a, k] <- solve(R[a, a], R[a, k]) }; out[pidx] }
pf <- population("base", "factor"); Rc <- diag(J); for (k in 2:J) for (i in 1:(k - 1)) Rc[i, k] <- Rc[k, i] <- sum(Bmodel[1:(k - 1), k] * Rc[1:(k - 1), i])
S <- pf$Sig[1:4, 1:4]; rel <- function(w) sum(w * lam)^2 / drop(t(w) %*% S %*% w)
W <- list(ModeA_w_prop_lambda = lam, PCA_first_eigenvector = eigen(S)$vectors[, 1], ModeB_regression = solve(S, lam), sum_score = rep(1, 4))
tab <- t(sapply(W, function(w) { rho <- rel(w); Rs <- rho * Rc; diag(Rs) <- 1; c(reliability = rho, paths_from(Rs) / pf$truth, mean_ratio = mean(paths_from(Rs) / pf$truth)) }))
colnames(tab)[2:6] <- c("C1>C2", "C1>C3", "C2>C3", "C2>C4", "C3>C4"); print(round(tab, 4))
cat("closed form, Mode A: rho = (l'l)^2 / ((l'l)^2 + sum l^2 (1 - l^2)) =", round(sum(lam^2)^2 / (sum(lam^2)^2 + sum(lam^2 * (1 - lam^2))), 4), "| Mode B: t/(1+t), t = sum l^2/(1-l^2):", round({t <- sum(lam^2 / (1 - lam^2)); t / (1 + t)}, 4), "\n")

cat("\n===== Task 6b: composite population, factor-type paths relative to the truth\n")
pc <- population("base", "composite"); S <- pc$Sig[1:4, 1:4]; w <- pc$wtrue; v <- drop(S %*% w)
q2 <- function(ww) drop(t(ww) %*% v)^2 / drop(t(ww) %*% S %*% ww)                 # squared correlation of a composite with the true composite
rat <- function(c) { Rs <- c * Rc; diag(Rs) <- 1; if (min(eigen(Rs)$values) <= 0) return(rep(NA, 6)); p <- paths_from(Rs) / pc$truth; c(p, mean(p)) }
wA <- v / sqrt(drop(t(v) %*% S %*% v)); off <- function(M) M - diag(diag(M))
rhoA <- sum(wA^2)^2 * drop(t(wA) %*% off(S) %*% wA) / drop(t(wA) %*% off(wA %o% wA) %*% wA)       # Dijkstra-Henseler rho_A at the population Mode A weights
kap2 <- sum(off(S) * off(v %o% v)) / sum(off(v %o% v)^2)                                        # ULS fit of kappa^2 v v' to the within-block off-diagonals
kap2_ML <- NA
tb <- rbind(ModeA_composite = c(q2(wA), rat(q2(wA))), PCA_composite = { u <- eigen(S)$vectors[, 1]; c(q2(u), rat(q2(u))) }, PLSc_formula = c(q2(wA) / rhoA, rat(q2(wA) / rhoA)), factor_ULS_approx = c(1 / kap2, rat(1 / kap2)))
colnames(tb) <- c("corr_multiplier", "C1>C2", "C1>C3", "C2>C3", "C2>C4", "C3>C4", "mean_ratio"); print(round(tb, 4)); cat("rho_A (population) =", round(rhoA, 4), "| kappa^2 =", round(kap2, 4), "| implied loadings kappa*v:", round(sqrt(kap2) * v, 3), "\n")
suppressMessages(library(lavaan)); mod <- paste(c(sapply(1:J, function(a) paste0(cn[a], " =~ ", paste(it[blk == a], collapse = " + "))), "C2 ~ C1", "C3 ~ C1 + C2", "C4 ~ C2 + C3"), collapse = "\n")
for (est in c("ULS", "ML")) { f <- suppressWarnings(sem(mod, sample.cov = pc$Sig, sample.nobs = 100000, estimator = est, std.lv = TRUE, se = "none", test = "none")); s <- standardizedSolution(f, se = FALSE)
  b <- setNames(s$est.std[s$op == "~"], paste0(s$rhs[s$op == "~"], ">", s$lhs[s$op == "~"])); b <- b[c("C1>C2", "C1>C3", "C2>C3", "C2>C4", "C3>C4")]; ld <- s$est.std[s$op == "=~"][1:4]
  cat("lavaan", est, "fitted to the population covariance: ratios", round(b / pc$truth, 4), "| mean", round(mean(b / pc$truth), 4), "| block-1 loadings", round(ld, 3), "| converged", lavInspect(f, "converged"), "\n") }
cat("truth:", round(pc$truth, 3), "\n")
