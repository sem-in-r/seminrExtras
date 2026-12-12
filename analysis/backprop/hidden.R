# An unmeasured construct learned by backprop.
# A construct with no indicators is placed between a set of antecedents ("from") and a set of
# outcomes ("to"). It receives its value only from the structural model: its score is a learned
# combination of the antecedent scores, and every from -> to effect must pass through it.
# Algebraically the block of paths B[from, to] becomes a * b' (rank one), where a are the paths
# into the hidden construct and b the paths out of it.
options(width = 220); source("factor_losses.R")
hidden_fit <- function(net, loss_fn, from, to, start_jitter = 0) {
  mW <- net$mm_mask; mL <- net$mm_mask; mB <- net$sm_mask; block <- mB & FALSE; block[from, to] <- TRUE
  stopifnot(all(mB[from, to])); mB <- mB & !block
  n <- c(W = sum(mW), B = sum(mB), L = sum(mL), a = length(from), b = length(to))
  unpack <- function(v) { p <- split(v, factor(rep(names(n), n), levels = names(n))); W <- mW * 0; W[mW] <- p$W; B <- mB * 0; B[mB] <- p$B; L <- mL * 0; L[mL] <- p$L
    list(W = W, B = B, L = L, a = p$a, b = p$b) }
  full <- function(p) { B <- p$B; B[from, to] <- outer(p$a, p$b); list(W = p$W, B = B, L = p$L) }
  f <- function(v) loss_and_gradient(full(unpack(v)), net, loss_fn)$loss
  g <- function(v) { p <- unpack(v); G <- loss_and_gradient(full(p), net, loss_fn)$grad; Gb <- G$B[from, to, drop = FALSE]
    unlist(list(W = G$W[mW], B = G$B[mB], L = G$L[mL], a = unname(drop(Gb %*% p$b)), b = unname(drop(t(Gb) %*% p$a)))[names(n)], use.names = FALSE) }   # same group order as the parameter vector
  v0 <- c(rep(1, n["W"]), rep(0.2, n["B"]), rep(0.5, n["L"]), rep(0.4, n["a"]), rep(0.4, n["b"])); names(v0) <- rep(names(n), n)
  n <- n[sort(names(n), method = "radix")]; v0 <- v0[order(match(names(v0), names(n)))]   # split() orders groups by sort(); fix that order explicitly (locale-independent)
  if (start_jitter > 0) v0 <- v0 * runif(length(v0), 1 - start_jitter, 1 + start_jitter)
  o <- optim(v0, f, g, method = "BFGS", control = list(maxit = 20000, reltol = 1e-15))
  p <- unpack(o$par); W <- p$W / rep(scores_of(p$W, net)$sds, each = nrow(p$W)); H <- net$X %*% W
  z <- H[, from, drop = FALSE] %*% p$a; s <- sd(z) * sign(sum(p$b))                      # hidden construct standardized, positive out-paths
  list(W = W, B = full(p)$B, Lp = cor_loadings(net, W), net = net, hidden = drop(z / s), paths_in = setNames(p$a / s, from), paths_out = setNames(p$b * s, to),
       loss = o$value, converged = o$convergence == 0, grad_check = max(abs(g(v0) - sapply(seq_along(v0), function(i) { e <- v0 * 0; e[i] <- 1e-6; (f(v0 + e) - f(v0 - e)) / 2e-6 }))) ) }
fit_hidden <- function(mm, sm, loss_fn, from, to) function(d) hidden_fit(sem_network(suppressMessages(estimate_pls(d, mm, sm))), loss_fn, from, to)

gsca <- loss_sum(list(loss_structural(), loss_measurement()))
mm <- corp_rep_mms[[1]]; sm <- corp_rep_sm; d <- corp_rep; from <- c("QUAL", "PERF", "CSOR", "ATTR"); to <- c("COMP", "LIKE")
net <- sem_network(suppressMessages(estimate_pls(d, mm, sm)))
cat("===== COMPOSITE BACKPROP with an unmeasured construct 'Reputation': drivers -> Reputation -> COMP, LIKE\n")
h <- hidden_fit(net, gsca, from, to); full <- train(net, gsca)
cat("gradient check:", signif(h$grad_check, 3), "| converged:", h$converged, "\n")
set.seed(1); ms <- sapply(1:8, function(i) { x <- hidden_fit(net, gsca, from, to, start_jitter = 0.8); c(loss = x$loss, cor_with_first = cor(x$hidden, h$hidden), x$paths_in, x$paths_out) })
cat("8 random starts: loss range", format(range(ms["loss", ]), digits = 10), "| min correlation of learned hidden scores with the first solution:", round(min(ms["cor_with_first", ]), 6), "\n")
cat("paths into Reputation:\n"); print(round(h$paths_in, 3)); cat("paths out of Reputation:\n"); print(round(h$paths_out, 3))
H <- net$X %*% h$W; Hf <- full$H
r2 <- function(Hm, B) sapply(net$endogenous, function(k) 1 - sum((Hm[, k] - Hm %*% B[, k])^2) / sum(Hm[, k]^2))
cat("R2 of each outcome construct: full model (8 direct paths) vs hidden construct (4 in + 2 out)\n"); print(round(rbind(full = r2(Hf, full$B), hidden = r2(H, h$B)), 3))
cat("loss: full", round(full$loss, 4), "| hidden", round(h$loss, 4), "\n")
cat("the 8 driver paths: free estimates vs the values implied through Reputation\n"); print(round(rbind(free = c(full$B[from, to]), via_hidden = c(h$B[from, to])), 3))
cat("correlation of the learned Reputation score with the measured constructs:\n"); print(round(cor(h$hidden, H), 3))
cat("first learned values (standardized), cases 1-8:", round(h$hidden[1:8], 2), "\n")
# one outcome only: the hidden construct is then just the regression prediction (no restriction, nothing new learned)
h1 <- hidden_fit(net, gsca, from, "COMP"); cat("with a single outcome (COMP): loss", round(h1$loss, 4), "equals full-model loss", round(full$loss, 4), "-> the hidden construct is only a relabelled regression\n")
cv <- lab_cv(d, list(PLS = fit_pls(mm, sm), composite_backprop = fit_bp(mm, sm, gsca), with_hidden = fit_hidden(mm, sm, gsca, from, to)), reps = 5)
saveRDS(cv[c("DA", "EA")], "results/hidden_corp.rds")
for (tq in c("DA", "EA")) { x <- cv[[tq]]; cat("\n--", tq, ": indicator RMSE\n"); print(round(rbind(in_sample = x$rmse_in, out_of_sample = x$rmse_out, overfit_pct = 100 * (x$rmse_out / x$rmse_in - 1), p_vs_PLS = c(NA, x$p_items_vs_first)), 4)); print(round(x$r2_out, 3)) }

cat("\n===== FACTOR BACKPROP with the same unmeasured construct (a latent variable with no indicators)\n")
s0 <- cb_setup(suppressMessages(estimate_pls(d, mm, sm))); s <- s0
s$M <- cbind(s0$M, REP = FALSE); S <- rbind(cbind(s0$S, REP = FALSE), REP = FALSE); S[from, to] <- FALSE; S[from, "REP"] <- TRUE; S["REP", to] <- TRUE; s$S <- S; s$J <- ncol(s$M)
s$psi_pairs <- s0$psi_pairs; s$idx <- list(lam = sum(s$M), b = sum(s$S), th = sum(s$free_theta), psi = nrow(s$psi_pairs))
fitc <- function(s, jit = 0) optim(cb_start(s, jit), cb_loss, cb_grad, s = s, type = "ULS", method = "BFGS", control = list(maxit = 10000, reltol = 1e-15))
stdB <- function(o, s) { f <- cb_forward(o$par, s); sdl <- sqrt(diag(f$Phi)); sg <- sign(colSums(f$p$Lam)); sg[sg == 0] <- 1; B <- f$p$B * outer(sdl, 1 / sdl) * outer(sg, sg); dimnames(B) <- dimnames(s$S); B }
# paths start at zero is a saddle point for a construct with no indicators, so start from jittered values and keep the best
o0 <- fitc(s0); set.seed(1); o1 <- Reduce(function(x, y) if (y$value < x$value) y else x, lapply(1:8, function(i) fitc(s, 0.3))); B1 <- stdB(o1, s); B1 <- B1 * ifelse(sum(B1["REP", to]) < 0, -1, 1)^(outer(rownames(B1) == "REP", colnames(B1) == "REP", "+") %% 2 == 1)
set.seed(2); ms <- sapply(1:8, function(i) { o <- fitc(s, 0.3); c(o$value, abs(stdB(o, s)[s$S])) })
cat("least-squares loss: full factor model", round(o0$value, 5), "(", length(o0$par), "parameters ) | with unmeasured construct", round(o1$value, 5), "(", length(o1$par), "parameters )\n")
cat("8 random starts: loss range", format(range(ms[1, ]), digits = 8), "| at best loss:", sum(ms[1, ] < min(ms[1, ]) + 1e-7), "| max spread of |std paths| among them:", round(max(apply(ms[-1, ms[1, ] < min(ms[1, ]) + 1e-7, drop = FALSE], 1, function(z) diff(range(z)))), 4), "\n")
cat("standardized paths into and out of the unmeasured factor:\n"); print(round(c(B1[from, "REP"], B1["REP", to]), 3))
f1 <- cb_forward(o1$par, s); cat("share of the unmeasured factor's variance explained by the drivers:", format(1 - 1 / diag(f1$Phi)[s$J], digits = 6), "\n")
