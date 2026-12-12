# Calibration of the lab_cv test: per-case mean loss over reps x folds, paired t across cases.
set.seed(7)
cvdiff <- function(X1, X2, y, folds=10, reps=5) { n <- length(y); L1 <- L2 <- matrix(NA, n, reps); fm <- matrix(NA, reps*folds, 1); j <- 0
  for (r in 1:reps) { fo <- sample(rep(1:folds, length.out=n)); for (k in 1:folds) { te <- fo==k
    b1 <- lm.fit(cbind(1,X1[!te,,drop=F]), y[!te])$coefficients; b2 <- lm.fit(cbind(1,X2[!te,,drop=F]), y[!te])$coefficients
    L1[te,r] <- (y[te]-cbind(1,X1[te,,drop=F])%*%b1)^2; L2[te,r] <- (y[te]-cbind(1,X2[te,,drop=F])%*%b2)^2; j <- j+1; fm[j] <- mean(L2[te,r]-L1[te,r]) } }
  d <- rowMeans(L2-L1); t1 <- mean(d)/(sd(d)/sqrt(n))
  # Nadeau-Bengio corrected resampled t on the reps*folds fold means
  J <- reps*folds; tnb <- mean(fm)/sqrt((1/J + 1/(folds-1))*var(fm))
  c(p_case = 2*pt(-abs(t1), n-1), p_nb = 2*pt(-abs(tnb), J-1), p_pool = { dd <- as.vector(L2-L1); 2*pt(-abs(mean(dd)/(sd(dd)/sqrt(length(dd)))), length(dd)-1) }, d = mean(d)) }
sim <- function(n, type, R=1500) t(replicate(R, { x <- matrix(rnorm(n*3), n); y <- drop(x %*% c(.4,.3,.2)) + rnorm(n); z <- matrix(rnorm(n*8), n)
  switch(type,
   exch  = cvdiff(cbind(x, z[,1]), cbind(x, z[,2]), y),            # exact null: exchangeable models
   exch4 = cvdiff(cbind(x, z[,1:4]), cbind(x, z[,5:8]), y),
   nested1 = cvdiff(x, cbind(x, z[,1]), y),                        # bigger model is useless: truth is (slightly) worse
   nested6 = cvdiff(x, cbind(x, z[,1:6]), y)) }))
for (n in c(250)) for (ty in c("exch","exch4","nested1","nested6")) { s <- sim(n, ty)
  cat(sprintf("n=%d %-8s reject@.05: per-case t %.3f | NB-corrected %.3f | pooled-all %.3f ; reject@.01 per-case %.3f ; share bigger model 'significantly better' (per-case, .05) %.3f ; mean diff %.4f\n",
     n, ty, mean(s[,1]<.05), mean(s[,2]<.05), mean(s[,3]<.05), mean(s[,1]<.01), mean(s[,1]<.05 & s[,4]<0), mean(s[,4]))) }
