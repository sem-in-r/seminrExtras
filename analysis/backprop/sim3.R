# Simulation for the indicator-variance objectives: do they recover the true paths of a
# common-factor population, and what do they cost in a composite population? Args: REPS OUT CORES
options(width=220); source("factor_losses.R"); source("sim_population.R")
args <- commandArgs(TRUE); REPS <- as.integer(args[1]); OUT <- args[2]; CORES <- as.integer(args[3])
gsca <- loss_sum(list(loss_structural(), loss_measurement()))
fitters <- list(PLS_modeA = fit_pls(mmA, sm), composite_backprop = fit_bp(mmA, sm, gsca), A_own = fit_own(mmA, sm), B_reflective = fit_reflective(mmA, sm),
                factor_backprop = fit_factor(mmA, sm, "ULS"), factor_backprop_ML = fit_factor(mmA, sm, "ML"))
one <- function(pop, n) { d <- draw(pop, n); test <- draw(pop, 3000); out <- list()
  for (m in names(fitters)) { f <- tryCatch(fitters[[m]](d), error = function(e) NULL)
    out[[m]] <- if (is.null(f)) NULL else { sg <- if (is.null(f$Sig)) sign(colSums(cor_loadings(f$net, f$W))) else rep(1, J)
      c(paths = (f$B * outer(sg, sg))[pidx], loading = if (is.null(f$Sig)) mean(abs(cor_loadings(f$net, f$W)[f$net$mm_mask])) else mean(f$L[f$net$mm_mask]),
        rmse_DA = rmse(lab_predict(f, test, "DA"), test), rmse_EA = rmse(lab_predict(f, test, "EA"), test), conv = as.numeric(!isFALSE(f$converged))) } }
  out$PLSc <- tryCatch({ f <- suppressWarnings(suppressMessages(estimate_pls(d, mmR, sm)))
    pr <- function(tq) tryCatch(rmse(suppressWarnings(predict(f, test, tq))$predicted_items, test), error = function(e) NA)
    c(paths = f$path_coef[cbind(cn[row(Bmodel)[pidx]], cn[col(Bmodel)[pidx]])], loading = mean(f$outer_loadings[f$outer_loadings != 0]), rmse_DA = pr(predict_DA), rmse_EA = pr(predict_EA), conv = 1) }, error = function(e) NULL)
  opt <- function(xblocks) sqrt(mean(unlist(lapply(2:J, function(k) { x <- it[blk %in% xblocks(k)]; y <- it[blk == k]
    (as.matrix(test[, y]) - as.matrix(test[, x]) %*% solve(pop$Sig[x, x], pop$Sig[x, y]))^2 }))))
  out$optimal <- c(rmse_DA = opt(function(k) which(Bmodel[, k] != 0)), rmse_EA = opt(function(k) 1))
  out }
cells <- expand.grid(scenario = "base", pop = c("factor", "composite"), n = c(100, 300, 1000), stringsAsFactors = FALSE)
set.seed(2028); res <- pops <- list()
for (i in seq_len(nrow(cells))) { pop <- population(cells$scenario[i], cells$pop[i]); seeds <- sample.int(1e8, REPS); t0 <- Sys.time()
  res[[i]] <- parallel::mclapply(seeds, function(s) { set.seed(s); one(pop, cells$n[i]) }, mc.cores = CORES); pops[[i]] <- pop[-1]
  cat(cells$pop[i], cells$n[i], "done in", round(difftime(Sys.time(), t0, units = "secs")), "s\n")
  saveRDS(list(cells = cells, res = res, pops = pops), OUT) }
meth <- c(names(fitters), "PLSc")
stat <- function(f) cbind(cells, round(t(sapply(seq_along(res), function(i) { r <- res[[i]]; r <- r[sapply(r, is.list)]; tr <- pops[[i]]$truth; opt <- do.call(rbind, lapply(r, `[[`, "optimal"))
  sapply(meth, function(m) { ok <- !sapply(r, function(z) is.null(z[[m]])); M <- do.call(rbind, lapply(r[ok], function(z) z[[m]])); f(M, tr, opt[ok, , drop = FALSE], mean(ok)) }) })), 3))
cat("\nUSABLE share\n"); print(stat(function(M, tr, opt, u) u))
cat("\nBIAS: mean |median estimate - true path| over the 5 paths\n"); print(stat(function(M, tr, opt, u) mean(abs(apply(M[, 1:5], 2, median) - tr))))
cat("\nMEDIAN path estimates relative to truth (1 = unbiased; < 1 = attenuated), averaged over paths\n"); print(stat(function(M, tr, opt, u) mean(apply(M[, 1:5], 2, median) / tr)))
cat("\nACCURACY: median absolute error of a path estimate\n"); print(stat(function(M, tr, opt, u) median(abs(sweep(M[, 1:5], 2, tr)))))
cat("\nMean standardized loading (factor population truth: 0.65)\n"); print(stat(function(M, tr, opt, u) mean(M[, "loading"])))
cat("\nDA prediction: % excess RMSE over the population-optimal rule\n"); print(stat(function(M, tr, opt, u) 100 * mean(M[, "rmse_DA"] / opt[, "rmse_DA"] - 1, na.rm = TRUE)))
cat("\nEA prediction: % excess RMSE over the population-optimal rule\n"); print(stat(function(M, tr, opt, u) 100 * mean(M[, "rmse_EA"] / opt[, "rmse_EA"] - 1, na.rm = TRUE)))
