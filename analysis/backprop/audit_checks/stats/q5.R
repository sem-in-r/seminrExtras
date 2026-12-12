options(width=200); source("factor_losses.R"); source("sim_population.R")
src <- readLines("cmb_endo.R"); eval(parse(text = src[c(5:8, 11:14, 21, 31:35)]))
# as cmb_endo.R:15-20 but returning extra diagnostics
one_cmb <- function(n, gam) { d <- draw_cmb(n, gam); pls <- suppressMessages(estimate_pls(d, mmA, sm)); s0 <- cb_setup(pls); S0mask <<- s0$M
  s1 <- s0; s1$M <- cbind(s0$M, METHOD = TRUE); s1$S <- rbind(cbind(s0$S, METHOD = FALSE), METHOD = FALSE); s1$J <- J + 1; s1$idx$lam <- sum(s1$M)
  o0 <- bfgs(cb_start(s0), s0); v1 <- cb_start(s1); v1[sum(s0$M) + seq_len(J * K)] <- 0.3
  os <- lapply(1:3, function(i) bfgs(v1 * if (i == 1) 1 else runif(length(v1), 0.6, 1.4), s1)); vals <- sapply(os, `[[`, "value"); o1 <- os[[which.min(vals)]]
  f1 <- cb_forward(o1$par, s1); ml <- f1$p$Lam[, J + 1] / sqrt(diag(f1$Sig)); p1 <- std_paths(o1, s1, s0$S)
  sp <- sapply(os, function(o) std_paths(o, s1, s0$S))
  c(pls = pls$path_coef[pidx], f0 = std_paths(o0, s0, s0$S), f1 = p1, mload_meanabs = mean(abs(ml)), mload_min = min(ml), mload_max = max(ml), n_neg = sum(ml * sign(sum(ml)) < 0),
    min_theta_rel = min(f1$p$th / diag(f1$Sig)), loss0 = o0$value, loss1 = o1$value, start_loss_spread = diff(range(vals)) / min(vals), start_path_spread = max(apply(sp, 1, function(v) diff(range(v)))),
    max_trait_cor = max(abs(cov2cor(f1$Phi)[1:J, 1:J][upper.tri(diag(J))])), conv = o1$convergence) }
one_endo <- function(n, zx) { d <- draw_endo(n, zx); pls <- suppressMessages(estimate_pls(d, mm3, sm3)); s0 <- cb_setup(pls); S0mask <<- s0$M; s1 <- with_confounder(s0)
  o1 <- best_of(s1, cb_start(s1)); f <- cb_forward(o1$par, s1); sdl <- sqrt(diag(f$Phi))
  c(xy = f$p$B[2, 3] * sdl[2] / sdl[3] * sign(sum(f$p$Lam[, 2])) * sign(sum(f$p$Lam[, 3])), psi = f$p$Psi[2, 3], zx = f$p$B[1, 2] * sdl[1] / sdl[2] * sign(sum(f$p$Lam[, 1])) * sign(sum(f$p$Lam[, 2]))) }
args <- commandArgs(TRUE); what <- args[1]; set.seed(101); t0 <- Sys.time()
if (what == "cmb") { for (cfg in list(list("none", 300, rep(0, J * K)), list("none", 1000, rep(0, J * K)), list("equal", 1000, rep(.4, J * K)))) {
  r <- t(sapply(1:as.integer(args[2]), function(i) tryCatch(one_cmb(cfg[[2]], cfg[[3]]), error = function(e) rep(NA, 26)))); saveRDS(r, paste0("/tmp/claude-0/s/041289869811/scratchpad/agents/stats/cmb_", cfg[[1]], cfg[[2]], ".rds"))
  cat("\n==", cfg[[1]], cfg[[2]], "reps", nrow(r), "failed", sum(is.na(r[, 1])), "time", round(difftime(Sys.time(), t0, units = "secs")), "s\n"); tr <- Bmodel[pidx]
  cat("truth:", tr, "\n"); for (m in c("pls", "f0", "f1")) { P <- r[, paste0(m, 1:5)]; cat(sprintf("%-4s median %s | ratio per path %s | sd %s | min %.2f max %.2f | share wrong sign %.2f\n", m, paste(sprintf("%.3f", apply(P, 2, median, na.rm = TRUE)), collapse = " "),
     paste(sprintf("%.2f", apply(P, 2, median, na.rm = TRUE) / tr), collapse = " "), paste(sprintf("%.2f", apply(P, 2, sd, na.rm = TRUE)), collapse = " "), min(P, na.rm = TRUE), max(P, na.rm = TRUE), mean(P < 0, na.rm = TRUE))) }
  print(round(apply(r[, 16:26], 2, quantile, c(0, .1, .25, .5, .75, .9, 1), na.rm = TRUE), 3))
  q <- r[, "f11"] / tr[1]; cat("f1 path C1>C2 ratio deciles:", round(quantile(q, seq(0, 1, .1), na.rm = TRUE), 2), "\n") } }
if (what == "endo") for (cfg in list(c(.15, 300), c(.15, 1000), c(.5, 300))) { r <- t(sapply(1:as.integer(args[2]), function(i) tryCatch(one_endo(cfg[2], cfg[1]), error = function(e) rep(NA, 3))))
  saveRDS(r, paste0("/tmp/claude-0/s/041289869811/scratchpad/agents/stats/endo_", cfg[1], "_", cfg[2], ".rds"))
  cat("\n== endo zx", cfg[1], "n", cfg[2], "reps", nrow(r), "failed", sum(is.na(r[, 1])), "time", round(difftime(Sys.time(), t0, units = "secs")), "s\n")
  cat("X->Y deciles:", round(quantile(r[, 1], seq(0, 1, .1), na.rm = TRUE), 2), "\n psi deciles:", round(quantile(r[, 2], seq(0, 1, .1), na.rm = TRUE), 2), "\n est Z->X deciles:", round(quantile(r[, 3], seq(0, 1, .1), na.rm = TRUE), 2), "\n")
  cat("share |est|>1:", mean(abs(r[, 1]) > 1, na.rm = TRUE), " share est<0:", mean(r[, 1] < 0, na.rm = TRUE), " share est > naive .5:", mean(r[, 1] > .5, na.rm = TRUE), " mean", round(mean(r[, 1], na.rm = TRUE), 3), "sd", round(sd(r[, 1], na.rm = TRUE), 3), " cor(est, estZX)", round(cor(r[, 1], r[, 3], use = "c"), 2), "\n") }
