# CB-SEM (maximum likelihood) computed by backpropagation, compared with lavaan
options(width=200); suppressMessages(library(seminr)); source("machinery.R"); source("specs.R")
source("cbsem_losses.R")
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
