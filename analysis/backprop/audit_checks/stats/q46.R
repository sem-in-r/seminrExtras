options(width=200); source("graph_losses.R")
src <- readLines("hidden.R"); eval(parse(text = src[grep("^hidden_fit <- ", src):(grep("^fit_hidden <- ", src))]))
set.seed(3)
## ---- Q6: hidden construct vs HOC
gsca <- loss_sum(list(loss_structural(), loss_measurement())); from <- c("QUAL","PERF","CSOR","ATTR"); to <- c("COMP","LIKE")
pl <- suppressMessages(estimate_pls(corp_rep, corp_rep_mms[[1]], corp_rep_sm)); net <- sem_network(pl)
h <- hidden_fit(net, gsca, from, to); hs <- hidden_fit(net, loss_structural(), from, to)
hoc <- function(w, d = corp_rep) { mm <- constructs(
    composite("QUAL", multi_items("qual_", 1:8), weights = mode_B), composite("PERF", multi_items("perf_", 1:5), weights = mode_B),
    composite("CSOR", multi_items("csor_", 1:5), weights = mode_B), composite("ATTR", multi_items("attr_", 1:3), weights = mode_B),
    higher_composite("REP", dimensions = from, method = two_stage, weights = w),
    composite("COMP", multi_items("comp_", 1:3)), composite("LIKE", multi_items("like_", 1:3)),
    composite("CUSA", single_item("cusa")), composite("CUSL", multi_items("cusl_", 1:3)))
  suppressMessages(estimate_pls(d, mm, relationships(paths("REP", to), paths(to, c("CUSA", "CUSL")), paths("CUSA", "CUSL")))) }
mB <- hoc(mode_B); mA <- hoc(mode_A); D <- scale(net$X %*% h$W)[, from]
sc <- cbind(hid_gsca = h$hidden, hid_struct = hs$hidden, HOC_B = mB$construct_scores[, "REP"], HOC_A = mA$construct_scores[, "REP"], equal = rowSums(D))
cat("== Q6. correlations\n"); print(round(cor(sc), 4))
rs <- apply(sc[, 1:4], 2, function(v) resid(lm(v ~ sc[, "equal"]))); cat("partial correlations given the equal-weight sum (i.e. of the departures from equal weighting)\n"); print(round(cor(rs), 3))
# random positive-weight composites of the 4 drivers: how high do they correlate with the hidden score?
rw <- replicate(2000, { w <- rexp(4); cor(D %*% w, sc[, "hid_gsca"]) }); cat("random positive weights (Dirichlet(1,1,1,1)) vs hidden score: r quantiles\n"); print(round(quantile(rw, c(.01,.05,.25,.5,.75,.95)), 3)); cat("share of random-weight composites with r >= .987:", mean(rw >= .987), " r>=.991:", mean(rw>=.991), "\n")
cat("driver score correlations:\n"); print(round(cor(D), 2))
# rank-1 restriction test (Bartlett, 2nd canonical correlation) on PLS scores: drivers -> (COMP, LIKE)
Hp <- pl$construct_scores; cc <- cancor(Hp[, from], Hp[, to])$cor; n <- nrow(Hp); chi <- -(n - 1 - (4 + 2 + 1) / 2) * log(1 - cc[2]^2)
cat("canonical correlations drivers~(COMP,LIKE):", round(cc, 3), "| Bartlett chi2 for rank 1 (df 3):", round(chi, 2), "p =", signif(pchisq(chi, 3, lower.tail = FALSE), 3), "\n")
# does the hidden / HOC_B weighting predict better than equal weights? in-sample R2 of COMP, LIKE scores on each single composite
cat("R2 of COMP and LIKE (PLS scores) on one composite:\n"); print(round(sapply(colnames(sc), function(k) sapply(to, function(o) cor(sc[, k], Hp[, o])^2)), 3))
# bootstrap of normalized inflow weights: hidden (gsca) vs HOC_B, 40 resamples
t0 <- Sys.time(); bw <- t(sapply(1:40, function(b) { d <- corp_rep[sample(nrow(corp_rep), replace = TRUE), ]; r <- tryCatch({ nb <- sem_network(suppressMessages(estimate_pls(d, corp_rep_mms[[1]], corp_rep_sm)))
   a <- hidden_fit(nb, gsca, from, to)$paths_in; b2 <- hoc(mode_B, d)$outer_weights[from, "REP"]; c(a / sum(a), b2 / sum(b2)) }, error = function(e) rep(NA, 8)); r }))
cat("bootstrap (40) time", round(difftime(Sys.time(), t0, units = "secs")), "s; SD of normalized weights: hidden | HOC_B ; and SD of the difference; share of weights\n")
print(round(rbind(sd_hidden = apply(bw[, 1:4], 2, sd, na.rm = TRUE), sd_HOCB = apply(bw[, 5:8], 2, sd, na.rm = TRUE), mean_diff = colMeans(bw[, 1:4] - bw[, 5:8], na.rm = TRUE), sd_diff = apply(bw[, 1:4] - bw[, 5:8], 2, sd, na.rm = TRUE), mean_hidden = colMeans(bw[,1:4], na.rm=TRUE)), 3))

## ---- Q4: what nonlinear effect could the hidden graph have detected on mobi? plant b * (Quality x Value) into the Satisfaction score
pm <- suppressMessages(estimate_pls(mobi, mobi_mms[[1]], mobi_sm)); Hm <- scale(pm$construct_scores); n <- nrow(Hm)
ins <- c("Image", "Expectation", "Quality", "Value"); folds <- lapply(1:3, function(r) sample(rep(1:10, length.out = n)))
cv <- function(y, m, decay) { d <- sapply(folds, function(fo) { e <- numeric(n); for (k in 1:10) { te <- fo == k; hn <- hidden_net(Hm[!te, ins], y[!te], m, decay); e[te] <- y[te] - hidden_predict(hn, Hm[te, ins, drop = FALSE]) }; e^2 }); rowMeans(d) }
cat("\n== Q4. planted interaction b*(Quality x Value) -> Satisfaction score (mobi scores, 10-fold x 3): CV MSE linear vs hidden3; paired per-case t\n")
for (b in c(0, .1, .15, .2, .3)) { z <- Hm[, "Quality"] * Hm[, "Value"]; y <- drop(scale(Hm[, "Satisfaction"] + b * (z - mean(z)))); l0 <- cv(y, 0, .02)
  r <- sapply(c(.02, .002), function(dc) { l <- cv(y, 3, dc); c(100 * (sqrt(mean(l) / mean(l0)) - 1), t.test(l - l0)$p.value) })
  cat(sprintf("b=%.2f (true dR2 ~ %.3f): linear CV-R2 %.3f | hidden3 decay .02: RMSE %+.2f%% p=%.3f | decay .002: RMSE %+.2f%% p=%.3f\n", b, b^2 * var(z) / var(Hm[, "Satisfaction"] + b * z), 1 - mean(l0), r[1, 1], r[2, 1], r[1, 2], r[2, 2])) }
## ---- targeted single unspecified paths on mobi (score level, weights from full sample)
cvl <- function(y, X) { d <- sapply(folds, function(fo) { e <- numeric(n); for (k in 1:10) { te <- fo == k; b <- lm.fit(cbind(1, X[!te, , drop = FALSE]), y[!te])$coefficients; e[te] <- y[te] - cbind(1, X[te, , drop = FALSE]) %*% b }; e^2 }); rowMeans(d) }
cat("\n== targeted single added paths (score level, 10-fold x 3)\n")
for (z in list(c("Loyalty", "Value"), c("Complaints", "Quality"), c("Quality", "Image"), c("Value", "Image"))) { k <- z[1]; sp <- pm$smMatrix[pm$smMatrix[, "target"] == k, "source"]; l0 <- cvl(Hm[, k], Hm[, sp, drop = FALSE]); l1 <- cvl(Hm[, k], Hm[, c(sp, z[2]), drop = FALSE])
  cat(sprintf("%s -> %s: CV R2 %.3f -> %.3f, paired p = %.4f\n", z[2], k, 1 - mean(l0), 1 - mean(l1), t.test(l1 - l0)$p.value)) }
