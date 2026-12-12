options(width=200); source("factor_losses.R"); source("sim_population.R")
src <- readLines("cmb_endo.R"); eval(parse(text = src[c(5:8, 11:14, 31:35)]))
# endogeneity: admissibility of Psi[2,3]
set.seed(2); adm <- t(sapply(1:25, function(i) { d <- draw_endo(300, 0.15); pls <- suppressMessages(estimate_pls(d, mm3, sm3)); s1 <- with_confounder(cb_setup(pls)); o <- best_of(s1, cb_start(s1)); f <- cb_forward(o$par, s1); sdl <- sqrt(diag(f$Phi))
  c(psi = f$p$Psi[2,3], xy = unname(f$p$B[2,3]*sdl[2]/sdl[3]*sign(sum(f$p$Lam[,2]))*sign(sum(f$p$Lam[,3]))), conv = o$convergence, minEigPhi = min(eigen(f$Phi)$values)) }))
cat("weak instrument n=300, 25 reps: share |psi|>=1:", mean(abs(adm[, "psi"]) >= 1), " share nonconv:", mean(adm[, "conv"] != 0), " share |xy|>1:", mean(abs(adm[,"xy"])>1), "\n"); print(round(summary(adm[, "xy"]), 3)); print(round(adm[abs(adm[,"psi"])>=1,,drop=FALSE],3))
