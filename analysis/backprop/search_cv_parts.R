# What is each addition of the search worth out of sample, one at a time?
#
# The additions that the search chose on ALL cases (results/search_<name>.rds) are put into the theory model one after
# the other, in the order in which the search added them. Every model of this chain is re-estimated with all weights
# free on every training fold of the saved cross-validation (results/search_cv_<name>.rds, the same folds) and scored
# on the test cases, exactly like the rungs of search_cv.R.
# Optimistic in the same way as the 'chosen' rung there: the test cases helped to choose the additions. The last model
# of the chain is that rung, which is used as a check.
# Args: [names ...]
a <- commandArgs(TRUE); src <- readLines("search_cv.R")
suppressWarnings(eval(parse(text = src[seq_len(grep("^# ---- one training", src)[1] - 1)])))     # packages, data and the helpers of search_cv.R (its own arguments are not used here)
options(width = 200); nms <- if (length(a)) a else c("ecsi", "corp")
for (nm in nms) { cs <- cases[[nm]]; d <- cs$data; n <- nrow(d); r <- readRDS(sprintf("results/search_cv_%s.rds", nm)); full <- readRDS(sprintf("results/search_%s.rds", nm))
  arch <- arch_from_net(sem_network(suppressMessages(estimate_pls(d, cs$mm, cs$sm)))); S <- theory_setup(arch); outs <- S$endo; y <- r$y
  chain <- function(train, test) { nd <- net_data(train, unlist(arch$items, use.names = FALSE)); fit <- net_fit(arch, nd); P <- list(theory = scale_pred(fit, test, outs))
    for (ad in full$added) { stopifnot(ad$type %in% c("path", "product", "second dimension"))
      fit <- if (ad$type == "second dimension") fit_block(block_models(fit$arch, ad$block, ad$to), ad$block, ad$to, nd, fit$par)$f2 else net_fit(apply_cand(fit$arch, ad), nd, fit$par)
      P[[paste0("+ ", ad$label)]] <- scale_pred(fit, test, outs) }
    stopifnot(identical(fit$arch$pred, full$final$arch$pred)); P }
  ok <- !vapply(r$cv, is.character, TRUE); jobs <- r$jobs[ok]; cv <- lapply(jobs, function(te) chain(d[-te, ], d[te, ])); ins <- chain(d, d)
  case <- unlist(jobs); Y <- y[case, , drop = FALSE]; E0 <- colSums((Y - do.call(rbind, lapply(r$cv[ok], `[[`, "naive")))^2); keys <- names(ins)
  out <- t(vapply(keys, function(k) 1 - colSums((Y - do.call(rbind, lapply(cv, `[[`, k)))^2) / E0, numeric(length(outs))))
  inn <- t(vapply(keys, function(k) 1 - colSums((y - ins[[k]])^2) / colSums((y - rep(colMeans(y), each = n))^2), numeric(length(outs)))); colnames(out) <- colnames(inn) <- outs
  step <- function(m) { s <- rbind(m[1, ], apply(m, 2, diff)); rownames(s) <- rownames(m); s[1, ] <- NA; s }
  cat("\n\n==========================================================================================\n", toupper(nm), ": the additions chosen on all cases, put in one at a time (same ", length(jobs), " folds as the saved cross-validation)\n", sep = "")
  cat("\nOUT-OF-SAMPLE R2 of each outcome's scale score\n"); print(round(cbind(out, MEAN = rowMeans(out)), 3))
  cat("   change against the row above\n"); print(round(cbind(step(out), MEAN = rowMeans(step(out))), 3)[-1, , drop = FALSE])
  cat("\nIN-SAMPLE R2 (fitted and scored on all cases)\n"); print(round(cbind(inn, MEAN = rowMeans(inn)), 3))
  cat("   change against the row above\n"); print(round(cbind(step(inn), MEAN = rowMeans(step(inn))), 3)[-1, , drop = FALSE])
  ch <- do.call(rbind, lapply(r$cv[ok], `[[`, "chosen")); last <- do.call(rbind, lapply(cv, `[[`, keys[length(keys)]))
  cat(sprintf("\ncheck: the last model of the chain against the 'chosen' rung of the saved cross-validation (other starting values): largest difference of a prediction %.1e, of an out-of-sample R2 %.1e\n",
              max(abs(ch - last)), max(abs((1 - colSums((Y - ch)^2) / E0) - out[nrow(out), ]))))
}
