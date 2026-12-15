# Tables for the structure-versus-data ledger (results/search_cv_<name>.rds, made by search_cv.R)
# Args: [names ...]
options(width = 220); args <- commandArgs(TRUE); nms <- if (length(args)) args else c("ecsi", "corp")
rungs <- c(pls = "PLS-SEM (Mode A), theory structure", theory = "composite network, theory structure, free weights", search = "theory + additions of the calibrated search (redone in every fold)",
           chosen = "theory + the additions chosen on all cases, kept fixed (optimistic: the test cases helped to choose them)",
           all_paths = "every upstream construct -> every outcome", all_paths_pw = "all paths + predictive weights for every block",
           items_ridge = "no constructs: ridge on all upstream indicators", items_forest = "no constructs, no linearity: random forest on upstream indicators")
for (nm in nms) { f <- sprintf("results/search_cv_%s.rds", nm); if (!file.exists(f)) next
  r <- readRDS(f); ok <- !vapply(r$cv, is.character, TRUE); cv <- r$cv[ok]; jobs <- r$jobs[ok]; y <- r$y; n <- nrow(y); outs <- colnames(y); case <- unlist(jobs)
  reps <- round(sum(lengths(r$jobs)) / n); folds <- length(r$jobs) / reps; rep_of <- rep(rep(seq_len(reps), each = folds)[ok], lengths(jobs))
  cat("\n\n==========================================================================================\n", toupper(nm), ": n = ", n, ", ", folds, "-fold cross-validation x ", reps, " (", sum(!ok), " failed splits), ", round(r$minutes, 1), " minutes\n", sep = "")
  pool <- function(k) do.call(rbind, lapply(cv, `[[`, k)); Y <- y[case, , drop = FALSE]; E0 <- (Y - pool("naive"))^2
  r2 <- function(k, idx = TRUE) { E <- (Y - pool(k))^2; 1 - colSums(E[idx, , drop = FALSE]) / colSums(E0[idx, , drop = FALSE]) }
  r2_in <- function(k) 1 - colSums((y - r$ins[[k]])^2) / colSums((y - rep(colMeans(y), each = n))^2)
  keys <- intersect(names(rungs), names(cv[[1]])); out <- t(vapply(keys, r2, numeric(length(outs)))); inn <- t(vapply(keys, r2_in, numeric(length(outs)))); colnames(out) <- colnames(inn) <- outs
  sdr <- t(vapply(keys, function(k) apply(vapply(seq_len(reps), function(i) r2(k, rep_of == i), numeric(length(outs))), 1, sd), numeric(length(outs))))
  cat("\n1. OUT-OF-SAMPLE R2 of each outcome's scale score (every rung predicts the outcome from observed upstream data)\n")
  print(round(cbind(out, MEAN = rowMeans(out)), 3))
  cat("   largest standard deviation of an entry across the", reps, "repetitions of the cross-validation:", round(max(sdr), 4), "\n")
  cat("\n   IN-SAMPLE R2 (fitted and scored on all cases)\n"); print(round(cbind(inn, MEAN = rowMeans(inn)), 3))
  cat("\n   OVERFIT = in-sample minus out-of-sample R2\n"); print(round(cbind(inn - out, MEAN = rowMeans(inn - out)), 3))
  # paired comparison with the theory rung: per-case squared error (averaged over repetitions), t test of the differences.
  # Approximate: the folds share training cases, so these p-values are a guide, not exact tests.
  loss <- function(k) apply((Y - pool(k))^2, 2, function(v) tapply(v, case, mean)); l0 <- loss("theory")
  pv <- t(vapply(setdiff(keys, "theory"), function(k) { lk <- loss(k); vapply(outs, function(o) t.test(lk[, o] - l0[, o])$p.value, 0) }, numeric(length(outs))))
  cat("\n2. Is a rung's out-of-sample error different from the theory rung's? Approximate p-values (paired over cases)\n"); print(round(pv, 3))
  cat("   difference in out-of-sample R2 from the theory rung (positive = predicts better than the theory structure)\n"); print(round(out - rep(out["theory", ], each = nrow(out)), 3))
  ad <- lapply(cv, `[[`, "added"); lab <- sort(table(unlist(ad)), decreasing = TRUE)
  cat("\n3. What the calibrated search added inside the", length(cv), "training folds\n")
  for (i in seq_along(lab)) cat(sprintf("   %3d of %d folds (%5.1f%%)  %s\n", lab[i], length(cv), 100 * lab[i] / length(cv), names(lab)[i]))
  cat("   number of additions per fold:", paste(names(table(lengths(ad))), "additions:", table(lengths(ad)), "folds", collapse = " | "), "\n")
  sg <- sort(table(unlist(lapply(cv, `[[`, "suggested"))), decreasing = TRUE)
  if (length(sg)) { cat("   listed as 'suggestive only' (not added) inside the training folds:\n"); for (i in seq_along(sg)) cat(sprintf("   %3d of %d folds (%5.1f%%)  %s\n", sg[i], length(cv), 100 * sg[i] / length(cv), names(sg)[i])) }
  if (file.exists(sprintf("results/search_%s.rds", nm))) { full <- readRDS(sprintf("results/search_%s.rds", nm)); lab_of <- function(x) if (length(x)) paste(vapply(x, function(a) paste0("[", a$type, "] ", a$label), ""), collapse = "  +  ") else "nothing"
    cat("   on all cases the search added:", lab_of(full$added), "| suggestive only:", lab_of(full$suggested), "\n") }
  ft <- r$ins$forced_tab; steps <- nrow(ft); fk <- paste0("forced_", seq_len(steps)); fo <- t(vapply(fk, r2, numeric(length(outs)))); fi <- t(vapply(fk, r2_in, numeric(length(outs))))
  fl <- lapply(cv, `[[`, "forced")
  cat("\n4. FORCED PATH: keep adding the best remaining empty construct (robust gain minus BIC penalty), supported or not\n")
  tab <- data.frame(step = 0:steps, added_on_all_cases = c("(theory model)", ft$addition), k = c(NA, ft$k), gain = c(NA, round(ft$gain, 1)), gain_minus_bic = c(NA, round(ft$gain_minus_bic, 1)),
                    R2_in = round(c(mean(inn["theory", ]), rowMeans(fi)), 4), R2_out = round(c(mean(out["theory", ]), rowMeans(fo)), 4),
                    same_first_s_in_folds = c(NA, vapply(seq_len(steps), function(s) round(100 * mean(vapply(fl, function(x) setequal(x[seq_len(min(s, length(x)))], ft$addition[seq_len(s)]), TRUE))), 0)))
  tab$change_in <- c(NA, round(diff(tab$R2_in), 4)); tab$change_out <- c(NA, round(diff(tab$R2_out), 4)); print(tab, row.names = FALSE)
  cat("   gain = robust gain (gain divided by its heteroskedasticity factor) | R2_in, R2_out = mean over the outcomes of the in-sample and out-of-sample scale-score R2 |\n   same_first_s_in_folds = % of training folds whose first s forced additions are the same set as on all cases\n")
  cat("   out-of-sample R2 per outcome along the forced path\n"); print(round(rbind(theory = out["theory", ], fo), 3))
  bound <- pmax(out["items_ridge", ], out["items_forest", ])
  cat("\n5. STRUCTURE VERSUS DATA: how much of what the upstream data can predict does each structure deliver? (out-of-sample R2)\n")
  led <- rbind(`theory structure` = out["theory", ], `theory + search` = out["search", ], `all paths between constructs` = out["all_paths", ], `best model without constructs (ridge or forest)` = bound,
               `theory as % of the best model without constructs` = 100 * out["theory", ] / bound, `theory + search as % of it` = 100 * out["search", ] / bound)
  print(round(cbind(led, MEAN = c(rowMeans(led[1:4, ]), 100 * mean(out["theory", ]) / mean(bound), 100 * mean(out["search", ]) / mean(bound))), 3))
  # every rung removes one restriction of the rung before it; the difference is what that restriction costs (or saves) out of sample
  price <- rbind(`paths: only the theory's paths -> every upstream construct predicts every outcome` = out["all_paths", ] - out["theory", ],
                 `weights: must represent their block -> free predictive weights (still one weighted sum per block)` = out["all_paths_pw", ] - out["all_paths", ],
                 `constructs: one weighted sum per block -> every upstream indicator on its own (ridge)` = out["items_ridge", ] - out["all_paths", ],
                 `linearity: ridge -> random forest on the same indicators` = out["items_forest", ] - out["items_ridge", ])
  cat("\n6. THE PRICE OF EACH RESTRICTION: out-of-sample R2 gained by removing it (negative = the restriction helps prediction)\n")
  print(round(cbind(price, MEAN = rowMeans(price)), 3))
}
