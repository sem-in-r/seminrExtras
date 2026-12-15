# Checks of the free-weight engine (net_engine.R) before it is used for anything:
#   1. analytic gradient = numeric gradient for every node type
#   2. the profile loss has the same optimum as composite backprop trained by gradient descent (the demo's trainer)
#   3. cold start and warm start reach the same solution; time per fit
#   4. data generated from a fitted network reproduce that network when it is refitted
#   5. the informed starting point of a second weighted sum reaches the best solution found from random starts
#   6. the heteroskedasticity factor of a candidate is the chance level of its gain
options(width = 200); source("harness.R"); source("net_search.R"); set.seed(1)
for (nm in c("mobi", "corp")) { d <- if (nm == "mobi") mobi else corp_rep; mm <- if (nm == "mobi") mobi_mms[[1]] else corp_rep_mms[[1]]; sm <- if (nm == "mobi") mobi_sm else corp_rep_sm
  net <- sem_network(suppressMessages(estimate_pls(d, mm, sm))); arch <- arch_from_net(net); bl <- names(arch$items); en <- names(arch$pred)
  cat("\n=====", nm, "\n")
  # 1. gradient checks on an architecture that contains every node type, at a random point
  a2 <- arch
  a2$extra <- list(list(name = "H1", type = "linear", src = bl[1:3]), list(name = "I2", type = "items", block = bl[1]),
                   list(name = "P12", type = "product", src = bl[1:2]), list(name = "P11", type = "product", src = bl[c(2, 2)]),
                   list(name = "PH", type = "product", src = c("H1", bl[2])), list(name = "N1", type = "tanh", src = c(bl[1:2], "I2")))
  last <- en[length(en)]; a2$pred[[last]] <- c(a2$pred[[last]], "H1", "I2", "P12", "P11", "PH", "N1")
  prev <- en[length(en) - 1]; a2$pred[[prev]] <- c(a2$pred[[prev]], "H1", "N1")
  P2 <- net_prepare(a2, d); v <- runif(P2$npar, 0.2, 1.2)
  cat("1. gradient check, all node types (max abs difference):", signif(grad_check(v, P2), 3), "\n")
  P <- net_prepare(arch, d); cat("   gradient check, theory model:", signif(grad_check(runif(P$npar, 0.2, 1.2), P), 3), "\n")
  # 2. same optimum as the demo's gradient-descent trainer
  t0 <- system.time(bp <- estimate_backprop(net, tolerance = 1e-9, max_epochs = 100000))[3]
  t1 <- system.time(f <- net_fit(arch, d))[3]
  n <- nrow(d); cat("2. loss: gradient descent", format(bp$loss, digits = 10), "| profile BFGS", format(f$loss, digits = 10), "\n")
  cat("   largest difference in standardized scores:", signif(max(abs(bp$construct_scores[, bl] * sqrt(n / (n - 1)) - f$Z[, bl])), 3),
      "| in paths:", signif(max(abs(unlist(lapply(en, function(k) bp$path_coef[names(f$beta[[k]]), k] - f$beta[[k]])))), 3),
      "| in R2:", signif(max(abs(bp$rSquared[en] - f$R2[en])), 3), "\n")
  cat("   time: gradient descent", round(t0, 2), "s (", bp$epochs, "epochs) | profile BFGS, cold start", round(t1, 3), "s (", f$counts[1], "loss calls) | max gradient", signif(f$max_grad, 2), "\n")
  # 3. warm start: add one path and refit from the previous solution
  pls <- suppressMessages(estimate_pls(d, mm, sm)); a3 <- arch; tgt <- if (nm == "mobi") "Quality" else "CUSA"; src <- if (nm == "mobi") "Image" else "QUAL"
  a3$pred[[tgt]] <- c(a3$pred[[tgt]], src)
  tw <- system.time(for (i in 1:20) fw <- net_fit(a3, d, f$par))[3] / 20; fc <- net_fit(a3, d)
  cat("3. add", src, "->", tgt, ": warm-start loss", format(fw$loss, digits = 10), "| cold-start loss", format(fc$loss, digits = 10), "| warm refit", round(1000 * tw, 1), "ms (", fw$counts[1], "loss calls)\n")
  cat("   R2 of", tgt, ":", round(f$R2[tgt], 4), "->", round(fw$R2[tgt], 4), "| smallest correlation between a construct's scores before and after:",
      round(min(diag(cor(f$Z[, bl], fw$Z[, bl]))), 5), "\n")
  # 4. the generator. In data generated from the fitted theory model the theory is exactly true, so the construct
  #    correlations are the model-implied ones, not the observed ones. To check the generator itself, take one generated
  #    data set d1 (theory true), fit it (f1), then generate from f1 and refit many times: the refits must centre on f1.
  d1 <- net_generate(f); f1 <- net_fit(arch, d1, f$par)
  g <- t(replicate(300, { fb <- net_fit(arch, net_generate(f1), f1$par); c(unlist(fb$beta), fb$R2) })); ref <- c(unlist(f1$beta), f1$R2)
  cat("4. 300 data sets generated from a network fitted to data in which the theory is true, each refitted:\n   largest |mean estimate - generating value| over paths and R2:",
      signif(max(abs(colMeans(g) - ref)), 3), "| mean absolute difference:", signif(mean(abs(colMeans(g) - ref)), 3), "\n")
  # 5. the informed starting point of a second weighted sum (stage B) against random starting points
  for (j in bl[lengths(arch$items) >= 2]) { succ <- en[vapply(arch$pred, function(p) j %in% p, TRUE)]; if (length(succ) < 2) next; bm <- block_models(arch, j, succ); o <- fit_block(bm, j, succ, d, f$par)
    rs <- vapply(1:6, function(i) net_fit(bm$a2, d, c(o$f1$par, setNames(list(rnorm(length(arch$items[[j]]))), bm$n2)))$crit, 0)
    cat("5. second weighted sum in", j, ": criterion from the informed start", format(o$f2$crit, digits = 9), "| best of 6 random starts", format(min(rs), digits = 9), "| worst", format(max(rs), digits = 9), "\n") }
  # 6. the heteroskedasticity factor. In data generated from the fitted theory model there is nothing to find, so the mean
  #    gain of a one-parameter candidate is its chance level. That must equal the candidate's mean factor, so that the
  #    robust gain (gain / factor) has mean 1 whatever the heteroskedasticity.
  S <- theory_setup(arch); cA <- Filter(function(cd) cd$k == 1, cands_A(arch, S)); h0 <- vapply(cA, het_cand, 0, fit = f)
  g <- replicate(400, { db <- net_generate(f); e <- eval_A(cA, net_fit(arch, db, f$par), db, FALSE); c(e$G, e$het) }); G <- g[seq_along(cA), ]; H <- g[length(cA) + seq_along(cA), ]
  cat("6. heteroskedasticity factor of the", length(cA), "one-parameter candidates between constructs: in the observed data", paste(round(range(h0), 2), collapse = " to "),
      "\n   400 generated data sets: mean gain per candidate", paste(round(range(rowMeans(G)), 2), collapse = " to "), "| mean factor", paste(round(range(rowMeans(H)), 2), collapse = " to "),
      "| mean robust gain per candidate", paste(round(range(rowMeans(G / H)), 2), collapse = " to "), "| over all candidates", round(mean(G / H), 3), "(should be 1)\n")
}
