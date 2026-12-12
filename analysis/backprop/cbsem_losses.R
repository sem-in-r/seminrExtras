# Common-factor SEM (CB-SEM) losses with backpropagated gradients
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
# Discrepancy functions. ML: normal-theory likelihood. ULS: half the sum of squared residual
# covariances (least squares on the indicator covariances; with free unique variances this is the
# minimum-residual factor criterion, i.e. it maximises the covariance explained by the factors).
cb_loss <- function(v, s, type = "ML") tryCatch({ f <- cb_forward(v, s)
  if (type == "ULS") return(sum((s$Sm - f$Sig)^2) / 2)
  ld <- determinant(f$Sig); if (ld$sign <= 0 || rcond(f$Sig) < 1e-10) return(1e10)
  Fml <- as.numeric(ld$modulus) + sum(diag(solve(f$Sig, s$Sm))) - as.numeric(determinant(s$Sm)$modulus) - nrow(s$M)
  if (!is.finite(Fml) || Fml < -1e-8) 1e10 else Fml }, error = function(e) 1e10)   # F >= 0 in exact arithmetic
cb_grad <- function(v, s, type = "ML") { f <- cb_forward(v, s); p <- f$p
  G <- if (type == "ULS") f$Sig - s$Sm else { Si <- solve(f$Sig); Si - Si %*% s$Sm %*% Si }   # dF/dSigma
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
# Fit a common-factor SEM by backprop gradients + BFGS; returns standardized estimates and the
# model-implied covariance matrix used for prediction.
cb_fit <- function(pls, type = "ML") { s <- cb_setup(pls); net <- sem_network(pls)
  o <- optim(cb_start(s), cb_loss, cb_grad, s = s, type = type, method = "BFGS", control = list(maxit = 5000, reltol = 1e-14))
  f <- cb_forward(o$par, s); sdl <- sqrt(diag(f$Phi)); sg <- sign(colSums(f$p$Lam)); sg[sg == 0] <- 1
  B <- f$p$B * outer(sdl, 1 / sdl) * outer(sg, sg); L <- sweep(f$p$Lam, 2, sdl * sg, "*") / sqrt(diag(f$Sig))
  dimnames(f$Sig) <- list(rownames(s$M), rownames(s$M))
  list(Sig = f$Sig, net = net, B = B, L = L, communality = 1 - f$p$th / diag(f$Sig), factor_cor = cov2cor(f$Phi),
       loss = o$value, converged = o$convergence == 0, epochs = o$counts[2]) }
# Prediction from a factor model: conditional expectation of the outcome indicators given the
# indicators of the predicting constructs, from the model-implied covariance matrix
cb_predict <- function(fit, X, technique) { net <- fit$net; M <- net$mm_mask; Xh <- X * 0
  exo <- setdiff(colnames(M), net$endogenous)
  for (k in net$endogenous) { from <- if (technique == "DA") rownames(net$sm_mask)[net$sm_mask[, k]] else exo
    x <- rownames(M)[rowSums(M[, from, drop = FALSE]) > 0]; y <- rownames(M)[M[, k]]
    Xh[, y] <- X[, x, drop = FALSE] %*% solve(fit$Sig[x, x], fit$Sig[x, y]) }
  Xh }
