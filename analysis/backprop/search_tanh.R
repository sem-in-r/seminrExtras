# How well is a tanh construct fitted? The loss of a network with a tanh construct has several local optima.
# The search fits every tanh candidate from two informed starting points (fit_C2 in net_search.R); run_search(...,
# tanh_starts = k) adds k random starting points. This script measures what the two informed starts miss.
#   1. Real data, final models of the searches (results/search_<name>.rds): for every tanh candidate the gain reached
#      from the two informed starts and from 30 random starts.
#   2. Simulated data with a planted saturating effect (scenario "saturation" of search_sim.R, n = 250, 30 data sets):
#      the gain of the right tanh construct from the two informed starts, with 10 more random starts, and from a
#      start at the truth.
# No arguments. About 3 minutes on one core.
options(width = 200); source("harness.R"); source("net_search.R"); set.seed(1)

cat("1. REAL DATA: gain of every tanh candidate of the final model, by starting point\n")
for (nm in c("ecsi", "corp", "corp_rev")) { res <- readRDS(sprintf("results/search_%s.rds", nm)); fit <- res$final; data <- if (grepl("ecsi", nm)) mobi else corp_rep
  cat(sprintf("\n   %s: the model that the search ended with (%s)\n", nm, if (length(res$added)) paste(vapply(res$added, function(a) a$label, ""), collapse = " + ") else "the theory model as given"))
  tab <- do.call(rbind, lapply(cands_C2(fit$arch), function(cd) { b <- fit$beta[[cd$to]][cd$src]; Z <- fit$Z[, cd$src, drop = FALSE]; r <- fit$resid[, cd$to]
    d1 <- b / sqrt(sum(b^2)); ev <- eigen(crossprod(Z * r, Z) / fit$n, symmetric = TRUE); d2 <- ev$vectors[, which.max(abs(ev$values))]      # the two informed directions of fit_C2
    from <- function(st) { f <- tryCatch(net_fit(apply_cand(fit$arch, cd), data, c(fit$par, setNames(list(st), cd$node))), error = function(e) NULL); if (is.null(f)) NA_real_ else gain(fit, f, cd$to) }
    g_inf <- c(from(c(1, 0.5 * d1)), from(c(1, 0.5 * d2))); g_rand <- vapply(1:30, function(i) from(c(rnorm(1), rnorm(length(cd$src), sd = 0.7))), 0); best <- max(g_rand, g_inf, na.rm = TRUE)
    data.frame(candidate = cd$label, informed_1 = round(g_inf[1], 2), informed_2 = round(g_inf[2], 2), best_of_30_random = round(max(g_rand, na.rm = TRUE), 2),
               random_starts_at_the_best = sprintf("%d of 30", sum(g_rand > best - 0.1, na.rm = TRUE)), informed_reach_the_best = if (max(g_inf, na.rm = TRUE) > best - 0.1) "yes" else "NO") }))
  print(tab, row.names = FALSE, right = FALSE) }
cat("\n   'at the best' = within 0.1 of the largest gain found from any start.\n   corp and corp_rev end with the same model (same criterion), reached by two routes; their informed starts differ because the two\n",
    "  weighted sums of the QUAL block are identified only up to a rotation.\n", sep = "")

# the population and the data generator of the search simulation: the part of search_sim.R before its run section
src <- readLines("search_sim.R"); eval(parse(text = src[seq_len(grep("^# One data set and one search", src)[1] - 1)]))
cat("\n\n2. SIMULATED DATA with a planted saturating effect, C5 = 0.67 tanh(2.5 C3) + error, n = 250: gain of 'tanh construct {C3} -> C5'\n")
set.seed(11); res <- t(sapply(1:30, function(i) { d <- gen(250, "saturation"); nd <- net_data(d, unlist(theory$items, use.names = FALSE)); f <- net_fit(theory, nd)
  cd <- Filter(function(x) x$to == "C5", cands_C2(f$arch))[[1]]
  c(two_informed_starts = gain(f, fit_C2(cd, f, nd), "C5"), with_10_random_starts = gain(f, fit_C2(cd, f, nd, extra = 10), "C5"),
    start_at_the_truth = gain(f, net_fit(apply_cand(f$arch, cd), nd, c(f$par, setNames(list(c(0, 2.5)), cd$node))), "C5")) }))
cat("   mean gain over 30 data sets:", paste(colnames(res), "=", round(colMeans(res), 2), collapse = " | "), "\n")
cat("   expected gain in the population at n = 250:", round(250 * sat_v / .75, 1), "\n")
cat("   data sets in which the two informed starts end more than 1 below the best:", sum(res[, 1] < pmax(res[, 2], res[, 3]) - 1), "of 30\n")
cat("   data sets in which the 10 random starts end more than 0.1 below the start at the truth:", sum(res[, 2] < res[, 3] - 0.1), "of 30\n")
