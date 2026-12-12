options(width=200); source("factor_losses.R"); source("sim_population.R")
bfgs <- function(v, s) optim(v, cb_loss, cb_grad, s = s, type = "ULS", method = "BFGS", control = list(maxit = 10000, reltol = 1e-14))
# gradient check cb_grad on corp (psi pairs present), ULS + ML
pls <- suppressMessages(estimate_pls(corp_rep, corp_rep_mms[[1]], corp_rep_sm)); s <- cb_setup(pls); set.seed(1); v <- cb_start(s, 0.1)
for (ty in c("ULS","ML")) { num <- sapply(seq_along(v), function(i){e<-v*0;e[i]<-1e-6;(cb_loss(v+e,s,ty)-cb_loss(v-e,s,ty))/2e-6}); cat(ty,"grad err",max(abs(num-cb_grad(v,s,ty))),"\n") }
# CMB identification at the population level
Rc <- diag(J); for (k in 2:J) for (i in 1:(k - 1)) Rc[i, k] <- Rc[k, i] <- sum(Bmodel[1:(k - 1), k] * Rc[1:(k - 1), i])
set.seed(3); d <- draw(population("base","factor"), 200); pls <- suppressMessages(estimate_pls(d, mmA, sm)); s0 <- cb_setup(pls)
print(colnames(s0$M)); print(which(s0$S)); print(pidx)
s1 <- s0; s1$M <- cbind(s0$M, METHOD = TRUE); s1$S <- rbind(cbind(s0$S, METHOD = FALSE), METHOD = FALSE); s1$J <- J + 1; s1$idx$lam <- sum(s1$M)
stdp <- function(o, s) { f <- cb_forward(o$par, s); sdl <- sqrt(diag(f$Phi)); B <- f$p$B * outer(sdl, 1/sdl); k <- 1:J; sg <- sign(colSums((f$p$Lam*s$M)[,k]*s0$M)); (B[k,k]*outer(sg,sg))[s0$S] }
Lam <- matrix(0, J*K, J); for (a in 1:J) Lam[blk==a, a] <- lam
set.seed(11); gam_unequal <- sample(seq(0.20, 0.55, length.out = J * K))
for (nm in c("none","equal","unequal")) { gam <- switch(nm, none=rep(0,16), equal=rep(.4,16), gam_unequal)
  Sig <- Lam %*% Rc %*% t(Lam) + tcrossprod(gam); diag(Sig) <- 1; s0$Sm <- Sig; s1$Sm <- Sig
  cat("\n== population,", nm, "\n"); set.seed(7)
  for (st in c(0.3, 0.0001, 0.6, -1)) { v1 <- cb_start(s1); v1[sum(s0$M) + 1:16] <- if (st == -1) runif(16, .1, .6) else st; if (st==-1) v1 <- v1*runif(length(v1),.6,1.4)
    o <- bfgs(v1, s1); f <- cb_forward(o$par, s1)
    cat("start", st, "loss", signif(o$value,3), "conv", o$convergence, "ratio", round(mean(stdp(o,s1)/Bmodel[pidx]),3), "paths", round(stdp(o,s1),3), "mean|method load|", round(mean(abs(f$p$Lam[,J+1])/sqrt(diag(f$Sig))),3), "\n") } }
