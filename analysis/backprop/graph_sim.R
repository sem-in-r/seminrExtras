# (1) Can the hidden graph find extra information when it is really there? Planted-effect simulation.
# (2) Sensitivity of the real-data result to the weight decay, and which unspecified paths carry the gain.
options(width = 230); source("graph_losses.R"); source("sim_population.R"); REPS <- as.integer(commandArgs(TRUE)[1])
y4 <- it[blk == 4]
make <- function(pop, n, plant) { d <- draw(pop, n); if (plant) { c2 <- as.matrix(d[, blk == 2]) %*% pop$wtrue; c3 <- as.matrix(d[, blk == 3]) %*% pop$wtrue
    d[, y4] <- d[, y4] + 0.4 * drop(c2 * c3 - mean(c2 * c3)) %o% rep(0.7, K) }; d }          # C2 x C3 interaction acting on C4
fitters <- list(linear_specified = fit_graph(mmA, sm, 0), hidden3_specified = fit_graph(mmA, sm, 3), hidden3_specified_lowdecay = fit_graph(mmA, sm, 3, decay = 0.002),
                linear_upstream = fit_graph(mmA, sm, 0, "upstream"), hidden3_upstream = fit_graph(mmA, sm, 3, "upstream"))
cells <- expand.grid(truth = c("linear, correctly specified", "planted interaction C2 x C3 -> C4", "planted omitted path C1 -> C4"), n = c(300, 1000), stringsAsFactors = FALSE)
set.seed(41); cat("===== (1) SIMULATION: out-of-sample RMSE of the indicators of C4 (3000 new cases), mean over", REPS, "replications\n")
tab <- t(sapply(seq_len(nrow(cells)), function(i) { pop <- population(if (grepl("omitted", cells$truth[i])) "omitted_path" else "base", "composite"); plant <- grepl("interaction", cells$truth[i])
  r <- do.call(rbind, parallel::mclapply(sample.int(1e8, REPS), function(s) { set.seed(s); d <- make(pop, cells$n[i], plant); test <- make(pop, 3000, plant)
    sapply(fitters, function(f) sqrt(mean((as.matrix(test[, y4]) - lab_predict(f(d), test, "DA")[, y4])^2))) }, mc.cores = 4))
  c(colMeans(r), share_reps_hidden3_beats_linear = mean(r[, "hidden3_specified"] < r[, "linear_specified"])) })); print(cbind(cells, round(tab, 4)))

gsca <- loss_sum(list(loss_structural(), loss_measurement()))
for (nm in c("corp", "mobi")) { d <- if (nm == "mobi") mobi else corp_rep; mm <- if (nm == "mobi") mobi_mms[[1]] else corp_rep_mms[[1]]; sm <- if (nm == "mobi") mobi_sm else corp_rep_sm
  cv <- lab_cv(d, list(linear_specified = fit_graph(mm, sm, 0), hidden3_lowdecay = fit_graph(mm, sm, 3, decay = 0.002), hidden3_nodecay = fit_graph(mm, sm, 3, decay = 0),
                       linear_upstream = fit_graph(mm, sm, 0, "upstream"), hidden3_upstream_lowdecay = fit_graph(mm, sm, 3, "upstream", decay = 0.002)), reps = 5, cores = 4)
  cat("\n===== (2)", nm, ": weight-decay sensitivity (DA indicator RMSE)\n"); x <- cv$DA; print(round(rbind(in_sample = x$rmse_in, out_of_sample = x$rmse_out, p_vs_linear_specified = c(NA, x$p_items_vs_first)), 4))
  f <- cv$full$linear_upstream; net <- f$net; S <- net$sm_mask; cat("unspecified paths in the full upstream graph (full sample; standardized coefficient), largest first:\n")
  add <- do.call(rbind, lapply(net$endogenous, function(k) { b <- f$nets[[k]]$beta[-1, 1]; inp <- topo_order(S)[seq_len(match(k, topo_order(S)) - 1)]; new <- !S[inp, k]; if (any(new)) data.frame(path = paste0(inp[new], " -> ", k), coefficient = round(b[new], 3)) }))
  print(head(add[order(-abs(add$coefficient)), ], 8), row.names = FALSE) }
