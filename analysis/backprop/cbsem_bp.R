# CB-SEM (maximum likelihood) computed by backpropagation, compared with lavaan
options(width=200); suppressMessages(library(seminr)); source("machinery.R"); source("specs.R")
cb_setup <- function(pls) { net <- sem_network(pls); M <- net$mm_mask; S <- net$sm_mask; J <- ncol(M)
  exo <- !colnames(M) %in% net$endogenous; single <- colSums(M) == 1
  free_theta <- !(rownames(M) %in% rownames(M)[rowSums(M[, single, drop = FALSE]) > 0])
  psi_pairs <- which(outer(exo, exo) & upper.tri(diag(J)), arr.ind = TRUE)
  n <- nrow(net$X); Sm <- cov(net$X) * (n - 1) / n
  list(M = M, S = S, J = J, free_theta = free_theta, psi_pairs = psi_pairs, Sm = Sm, n = n,
       idx = list(lam = sum(M), b = sum(S), th = sum(free_theta), psi = nrow(psi_pairs))) }
cb_unpack <- function(v, s) { i <- 0; take <- function(k) { r <- v[i + seq_len(k)]; i <<- i + k; r }
  Lam <- s$M * 0; Lam[s$M] <- take(s$idx$lam); B <- s$S * 0; B[s$S] <- take(s$idx$b)
  th <- rep(0, nrow(s$M)); th[s$free_theta] <- exp(take(s$idx$th))
  Psi <- diag(s$J); p <- take(s$idx$psi); if (length(p)) { Psi[s$psi_pairs] <- p; Psi[s$psi_pairs[, 2:1, drop = FALSE]] <- p }
  list(Lam = Lam, B = B, th = th, Psi = Psi) }
cb_forward <- function(v, s) { p <- cb_unpack(v, s); Tm <- solve(diag(s$J) - p$B); Phi <- t(Tm) %*% p$Psi %*% Tm
  Sig <- p$Lam %*% Phi %*% t(p$Lam) + diag(p$th); list(p = p, Tm = Tm, Phi = Phi, Sig = Sig) }
cb_loss <- function(v, s) tryCatch({ f <- cb_forward(v, s); ld <- determinant(f$Sig); if (ld$sign <= 0 || rcond(f$Sig) < 1e-12) return(1e10)
  as.numeric(ld$modulus) + sum(diag(solve(f$Sig, s$Sm))) - as.numeric(determinant(s$Sm)$modulus) - nrow(s$M) }, error = function(e) 1e10)
cb_grad <- function(v, s) { f <- cb_forward(v, s); p <- f$p; Si <- solve(f$Sig)
  G <- Si - Si %*% s$Sm %*% Si                       # dF/dSigma
  dLam <- 2 * G %*% p$Lam %*% f$Phi                  # Sigma = Lam Phi Lam' + Theta
  dPhi <- t(p$Lam) %*% G %*% p$Lam
  dPsi <- f$Tm %*% dPhi %*% t(f$Tm)                  # Phi = T' Psi T
  dT   <- 2 * p$Psi %*% f$Tm %*% dPhi
  dB   <- t(f$Tm) %*% dT %*% t(f$Tm)                 # T = (I - B)^-1
  c(dLam[s$M], dB[s$S], (diag(G) * p$th)[s$free_theta], if (nrow(s$psi_pairs)) 2 * dPsi[s$psi_pairs])
}
cb_start <- function(s, jitter = 0) c(rep(0.7, s$idx$lam), rep(0, s$idx$b), rep(log(0.5), s$idx$th), rep(0.3, s$idx$psi)) + jitter * rnorm(sum(unlist(s$idx)))
cb_std_paths <- function(v, s) { f <- cb_forward(v, s); sdl <- sqrt(diag(f$Phi)); (f$p$B * outer(sdl, 1 / sdl))[s$S] }
adam <- function(v, s, steps = 30000, lr = 0.01) { m <- vv <- v * 0
  for (t in 1:steps) { g <- cb_grad(v, s); m <- 0.9 * m + 0.1 * g; vv <- 0.999 * vv + 0.001 * g^2
    v <- v - lr * (m / (1 - 0.9^t)) / (sqrt(vv / (1 - 0.999^t)) + 1e-8) }; v }
for (nm in c("corp", "mobi")) { d <- if (nm == "mobi") mobi else corp_rep; mm <- if (nm == "mobi") mobi_mms[[1]] else corp_rep_mms[[1]]; sm <- if (nm == "mobi") mobi_sm else corp_rep_sm
  pls <- suppressMessages(estimate_pls(d, mm, sm)); s <- cb_setup(pls); set.seed(3)
  v0 <- cb_start(s, 0.1); h <- 1e-6
  ng <- sapply(seq_along(v0), function(i) { e <- v0 * 0; e[i] <- h; (cb_loss(v0 + e, s) - cb_loss(v0 - e, s)) / (2 * h) })
  cat("\n=====", nm, "| parameters:", length(v0), "| max gradient error vs numeric:", signif(max(abs(ng - cb_grad(v0, s))), 3), "\n")
  lav <- suppressMessages(estimate_cbsem(as.data.frame(scale(d[, rownames(s$M)])), as.reflective(mm), sm, estimator = "ML"))$lavaan_output
  Flav <- 2 * lavaan::fitMeasures(lav, "fmin"); ss <- lavaan::standardizedSolution(lav, se = FALSE); ss <- ss[ss$op == "~", ]
  sm_names <- cbind(rownames(s$S)[row(s$S)[s$S]], colnames(s$S)[col(s$S)[s$S]]); lav_paths <- ss$est.std[match(paste(sm_names[, 2], sm_names[, 1]), paste(ss$lhs, ss$rhs))]
  t1 <- system.time(o <- optim(cb_start(s), cb_loss, cb_grad, s = s, method = "BFGS", control = list(maxit = 5000, reltol = 1e-14)))[3]
  cat(sprintf("lavaan F = %.8f (npar %d) | backprop+BFGS F = %.8f (%.1fs, %d gradient calls) | max |std path diff| = %.4f\n", Flav, lavaan::fitMeasures(lav, "npar"), o$value, t1, o$counts[2], max(abs(cb_std_paths(o$par, s) - lav_paths))))
  t2 <- system.time(va <- adam(cb_start(s), s))[3]
  cat(sprintf("backprop+Adam (30000 steps, %.0fs) F = %.8f | max |std path diff| vs lavaan = %.4f\n", t2, cb_loss(va, s), max(abs(cb_std_paths(va, s) - lav_paths))))
  ms <- t(sapply(1:20, function(i) { o2 <- tryCatch(optim(cb_start(s, 0.3), cb_loss, cb_grad, s = s, method = "BFGS", control = list(maxit = 5000, reltol = 1e-14)), error = function(e) NULL); if (is.null(o2)) rep(NA, 1 + sum(s$S)) else c(F = o2$value, cb_std_paths(o2$par, s)) }))
  ms <- ms[!is.na(ms[, 1]), , drop = FALSE]
  cat("20 random starts: F range", sprintf("%.6f", range(ms[, 1])), "| starts within 1e-4 of best F:", sum(ms[, 1] < min(ms[, 1]) + 1e-4), "\n")
  good <- ms[ms[, 1] < min(ms[, 1]) + 1e-4, -1, drop = FALSE]
  tab <- rbind(lavaan = lav_paths, backprop = cb_std_paths(o$par, s), min_over_good_starts = apply(good, 2, min), max_over_good_starts = apply(good, 2, max)); colnames(tab) <- paste0(substr(sm_names[, 1], 1, 4), ">", substr(sm_names[, 2], 1, 4)); print(round(tab, 3)) }
