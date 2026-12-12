# Selection effect for Image -> Quality: best of the 9 unspecified upstream paths under a null where the specified ECSI model is true.
suppressMessages(library(seminr)); source("specs.R"); options(width=180)
p <- suppressMessages(estimate_pls(mobi, mobi_mms[[1]], mobi_sm)); H <- p$construct_scores; cn <- colnames(H); n <- nrow(H)
ord <- c("Image","Expectation","Quality","Value","Satisfaction","Complaints","Loyalty"); S <- p$smMatrix
spec <- matrix(FALSE, 7, 7, dimnames=list(ord, ord)); for (i in seq_len(nrow(S))) spec[S[i,"source"], S[i,"target"]] <- TRUE
B <- p$path_coef[ord, ord]
cat("observed composite correlation Image-Quality:", round(cor(H[,"Image"],H[,"Quality"]),3), " implied by specified model:", round(B["Image","Expectation"]*B["Expectation","Quality"],3), "\n")
# statistic: for each endogenous construct, regress on all upstream; unspecified coefs; 10-fold CV R2 gain of upstream vs specified
cvr2 <- function(X, y, fo) { e <- numeric(length(y)); for (k in unique(fo)) { te <- fo==k; b <- lm.fit(cbind(1,X[!te,,drop=F]), y[!te])$coefficients; e[te] <- y[te]-cbind(1,X[te,,drop=F])%*%b }
  e0 <- y - ave(y, fo, FUN=function(v) NA); 1 - sum(e^2)/sum((y-mean(y))^2) }
stat <- function(Hs) { Hs <- scale(Hs); fo <- sample(rep(1:10, length.out=nrow(Hs))); out <- NULL
  for (k in ord[-1]) { up <- ord[seq_len(match(k, ord)-1)]; sp <- up[spec[up,k]]; f <- summary(lm(Hs[,k] ~ Hs[,up,drop=FALSE]))$coefficients[-1,,drop=FALSE]; new <- !spec[up,k]
    g <- cvr2(Hs[,up,drop=F], Hs[,k], fo) - cvr2(Hs[,sp,drop=F], Hs[,k], fo)
    if (any(new)) out <- rbind(out, data.frame(path=paste(up[new],"->",k), coef=f[new,1], t=f[new,3], gainR2_outcome=g)) }
  out }
set.seed(1); obs <- stat(H[,ord]); cat("\nOBSERVED (PLS Mode A scores, n=250): 9 unspecified upstream paths\n"); print(obs, digits=3, row.names=FALSE)
# (a) parametric null at indicator level: composite-model covariance implied by the fitted specified model
X <- scale(as.matrix(mobi[, rownames(p$outer_weights)])); Sx <- cor(X); W <- p$outer_weights[, ord]; blk <- apply(W != 0, 1, which)
R <- diag(7); dimnames(R) <- list(ord, ord); for (k in 2:7) for (i in 1:(k-1)) R[i,k] <- R[k,i] <- sum(B[ord[1:(k-1)], ord[k]] * R[1:(k-1), i])
Sig <- Sx; for (a in 1:7) for (b in 1:7) if (a != b) { ia <- blk==a; ib <- blk==b; wa <- W[ia,a]; wb <- W[ib,b]; wa <- wa/sqrt(drop(t(wa)%*%Sx[ia,ia]%*%wa)); wb <- wb/sqrt(drop(t(wb)%*%Sx[ib,ib]%*%wb))
  Sig[ia,ib] <- R[a,b] * (Sx[ia,ia]%*%wa) %*% t(Sx[ib,ib]%*%wb) }
cat("min eigen implied Sigma:", round(min(eigen(Sig)$values),4), "\n"); ch <- chol(Sig)
REPS <- 1000; t0 <- Sys.time()
nul <- t(sapply(seq_len(REPS), function(r) { d <- as.data.frame(matrix(rnorm(n*ncol(Sig)), n) %*% ch); names(d) <- colnames(Sig)
  s <- stat(suppressMessages(estimate_pls(d, mobi_mms[[1]], mobi_sm))$construct_scores[,ord]); c(maxabscoef=max(abs(s$coef)), maxabst=max(abs(s$t)), maxgain=max(s$gainR2_outcome)) }))
cat("time", round(difftime(Sys.time(), t0, units="secs")), "s\n")
cat("\nNULL (specified model true, composite population, n=250,", REPS, "reps): best of 9 paths\n"); print(round(apply(nul, 2, quantile, c(.5,.9,.95,.99,1)),3))
cat("observed: max|coef|", round(max(abs(obs$coef)),3), " max|t|", round(max(abs(obs$t)),2), " max CV R2 gain", round(max(obs$gainR2_outcome),3), "\n")
cat("null max|t| vs sqrt(qchisq) Sidak-9 two-sided .05 critical t:", round(qt(1-(1-(1-.05)^(1/9))/2, 240),2), "\n")
cat("observed paths exceeding the null 95th pct of max|t|:\n"); print(obs[abs(obs$t) > quantile(nul[,"maxabst"], .95), ], digits=3, row.names=FALSE)
# (b) HTMT Image-Quality etc
s <- summary(p); cat("\nHTMT:\n"); print(round(s$validity$htmt, 2))
