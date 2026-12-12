options(width = 200); suppressMessages(library(seminr)); source("specs.R")
blockstats <- function(nm, d, mmA_, mmB_, smx, nb = 100) { pA <- suppressMessages(estimate_pls(d, mmA_, smx)); pB <- suppressMessages(estimate_pls(d, mmB_, smx)); cs <- colnames(pA$outer_weights)
  set.seed(1); boots <- replicate(nb, { b <- d[sample(nrow(d), replace = TRUE), ]; suppressMessages(estimate_pls(b, mmB_, smx))$outer_weights }); bootA <- replicate(nb, { b <- d[sample(nrow(d), replace = TRUE), ]; suppressMessages(estimate_pls(b, mmA_, smx))$outer_weights })
  st <- t(sapply(cs, function(k) { i <- pA$outer_weights[, k] != 0; if (sum(i) < 2) return(c(items = 1, mean_r = NA, cos_AB = NA, cv_wB = NA, cv_wA = NA, min_wB = NA, r_AB = NA))
    r <- cor(d[, rownames(pA$outer_weights)[i]]); a <- pA$outer_weights[i, k]; b <- pB$outer_weights[i, k]
    c(items = sum(i), mean_r = mean(r[upper.tri(r)]), cos_AB = sum(a * b) / sqrt(sum(a^2) * sum(b^2)), cv_wB = mean(apply(boots[i, k, ], 1, sd)) / mean(abs(b)), cv_wA = mean(apply(bootA[i, k, ], 1, sd)) / mean(abs(a)), min_wB = min(b),
      r_AB = cor(pA$construct_scores[, k], pB$construct_scores[, k])) }))
  cat("\n=====", nm, "\n"); print(round(st, 3)); cat("R2 Mode A:", round(pA$rSquared[1, ], 3), "\nR2 Mode B:", round(pB$rSquared[1, ], 3), "\n") }
blockstats("mobi", mobi, mobi_mms$PLS_modeA, mobi_mms$PLS_modeB, mobi_sm)
blockstats("corp (reference = published: drivers B, outcomes A; vs all Mode B)", corp_rep, corp_rep_mms$PLS_published, corp_rep_mms$PLS_modeB, corp_rep_sm)
