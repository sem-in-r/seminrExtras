options(width=220); source("factor_losses.R"); gsca <- loss_sum(list(loss_structural(), loss_measurement()))
for (nm in c("corp", "mobi")) { d <- if (nm == "mobi") mobi else corp_rep; mm <- if (nm == "mobi") mobi_mms[[1]] else corp_rep_mms[[1]]; sm <- if (nm == "mobi") mobi_sm else corp_rep_sm
  pls <- suppressMessages(estimate_pls(d, mm, sm)); net <- sem_network(pls); s <- cb_setup(pls)
  cat("\n=====", nm, "\n(B) gradient error:", signif(numeric_gradient_error(net, loss_reflective()), 3), "\n")
  set.seed(1); v0 <- cb_start(s, 0.1); h <- 1e-6
  cat("(C) ULS gradient error:", signif(max(abs(sapply(seq_along(v0), function(i) { e <- v0 * 0; e[i] <- h; (cb_loss(v0 + e, s, "ULS") - cb_loss(v0 - e, s, "ULS")) / (2 * h) }) - cb_grad(v0, s, "ULS"))), 3), "\n")
  # (A) equals the first principal component of each block
  fa <- fit_own(mm, sm)(d); pc <- sapply(colnames(net$mm_mask), function(k) { x <- net$X[, net$mm_mask[, k], drop = FALSE]; abs(cor(x %*% eigen(cor(x))$vectors[, 1], net$X %*% fa$W[, k])) })
  cat("(A) correlation of each score with the first principal component of its block:", round(range(pc), 6), "\n")
  # (B) multi-start
  ls <- sapply(1:6, function(i) { st <- start_pred(net); st$W <- st$W * runif(length(st$W), .2, 1.5); st$B <- net$sm_mask * runif(length(st$B), -.3, .6); st$L <- st$L * runif(length(st$L), .4, 1.6); f <- train(net, loss_reflective(), start = st); c(f$loss, f$converged) })
  cat("(B) loss from 6 random starts:", format(ls[1, ], digits = 10), "| converged:", ls[2, ], "\n")
  # (C) ULS vs lavaan ULS, and multi-start
  fu <- cb_fit(pls, "ULS"); lav <- tryCatch(suppressMessages(estimate_cbsem(as.data.frame(scale(d[, rownames(s$M)])), as.reflective(mm), sm, estimator = "ULS", se = "none", test = "none"))$lavaan_output, error = function(e) { cat("lavaan ULS failed:", conditionMessage(e), "\n"); NULL })
  if (!is.null(lav)) { ss <- lavaan::standardizedSolution(lav, se = FALSE); ss <- ss[ss$op == "~", ]; nmS <- cbind(rownames(s$S)[row(s$S)[s$S]], colnames(s$S)[col(s$S)[s$S]])
    cat("(C) ULS: max |std path - lavaan ULS| =", round(max(abs(fu$B[s$S] - ss$est.std[match(paste(nmS[, 2], nmS[, 1]), paste(ss$lhs, ss$rhs))])), 4), "\n") }
  ms <- sapply(1:10, function(i) { o <- optim(cb_start(s, 0.3), cb_loss, cb_grad, s = s, type = "ULS", method = "BFGS", control = list(maxit = 5000, reltol = 1e-14)); c(o$value, cb_std_paths(o$par, s)) })
  good <- ms[1, ] < min(ms[1, ]) + 1e-6
  cat("(C) ULS 10 starts: loss range", format(range(ms[1, ]), digits = 8), "| at best loss:", sum(good), "| max spread of std paths among them:", round(max(apply(ms[-1, good, drop = FALSE], 1, function(z) diff(range(z)))), 4), "\n")
  cat("(C) largest factor correlation ULS:", round(max(abs(fu$factor_cor[upper.tri(fu$factor_cor)])), 3), "| max |std path|:", round(max(abs(fu$B)), 2), "\n") }
