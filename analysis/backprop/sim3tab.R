# Per-path view of the composite-vs-factor simulation (signed averages over paths hide opposite errors)
options(width = 200); x <- readRDS("results/sim3.rds"); meth <- c("PLS_modeA", "composite_backprop", "A_own", "B_reflective", "factor_backprop", "factor_backprop_ML", "PLSc")
pn <- c("C1>C2", "C1>C3", "C2>C3", "C2>C4", "C3>C4")
for (i in which(x$cells$n == 1000)) { r <- x$res[[i]]; r <- r[sapply(r, is.list)]; tr <- x$pops[[i]]$truth
  med <- sapply(meth, function(m) apply(do.call(rbind, lapply(r, function(z) z[[m]]))[, 1:5], 2, median)); rownames(med) <- pn
  cat("\n====", x$cells$pop[i], "population, n = 1000: median path estimate (truth:", tr, ")\n"); print(round(med, 3))
  cat("ratio to truth, per path\n"); print(round(med / tr, 2))
  cat("mean |ratio - 1| over paths:\n"); print(round(colMeans(abs(med / tr - 1)), 3)) }
cat("\nfactor backprop: share of fits that hit the iteration limit, and SD of path estimates (average over paths)\n")
print(cbind(x$cells, t(sapply(x$res, function(r) { r <- r[sapply(r, is.list)]; c(sapply(c("factor_backprop", "factor_backprop_ML"), function(m) { M <- do.call(rbind, lapply(r, function(z) z[[m]])); c(not_converged = round(mean(M[, "conv"] == 0), 3), path_sd = round(mean(apply(M[, 1:5], 2, sd)), 3)) })) }))))
