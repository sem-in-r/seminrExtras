options(width = 200); suppressMessages({library(seminr); library(lavaan)}); source("specs.R")
topo <- function(S) { done <- character(0); while (length(done) < ncol(S)) done <- c(done, setdiff(colnames(S)[colSums(S[setdiff(rownames(S), done), , drop = FALSE]) == 0], done)); done }
run <- function(nm, d, mm, smx) { p <- suppressMessages(estimate_pls(d, mm, smx)); H <- as.data.frame(p$construct_scores); S <- p$path_coef != 0; ord <- topo(S); endo <- ord[colSums(S[, ord]) > 0]
  cat("\n=====", nm, "\n-- mean inter-item correlation per block (heterogeneity of the block)\n")
  mi <- sapply(colnames(S), function(k) { x <- p$mmMatrix[p$mmMatrix[, "construct"] == k, "measurement"]; if (length(x) < 2) NA else { r <- cor(d[, x]); mean(r[upper.tri(r)]) } }); print(round(mi, 2))
  out <- do.call(rbind, lapply(endo, function(k) { up <- ord[seq_len(match(k, ord) - 1)]; new <- up[!S[up, k]]; if (!length(new)) return(NULL)
    f <- lm(reformulate(up, k), H); co <- summary(f)$coefficients; r2s <- summary(lm(reformulate(up[S[up, k]], k), H))$r.squared
    data.frame(path = paste(new, "->", k), beta = co[new, 1], t = co[new, 3], p = co[new, 4], dR2_alone = sapply(new, function(z) summary(lm(reformulate(c(up[S[up, k]], z), k), H))$r.squared - r2s),
               tolerance = sapply(new, function(z) 1 - summary(lm(reformulate(up[S[up, k]], z), H))$r.squared)) }))
  out$p_BH <- p.adjust(out$p, "BH"); out$p_holm <- p.adjust(out$p, "holm"); out <- out[order(out$p), ]; rownames(out) <- NULL
  cat("-- every unspecified upstream path: OLS on the specified model's construct scores (weights treated as fixed)\n"); print(cbind(path = out$path, round(out[, -1], 4)))
  invisible(list(p = p, H = H)) }
m <- run("mobi (ECSI)", mobi, mobi_mms[[1]], mobi_sm); cc <- run("corp", corp_rep, corp_rep_mms[[1]], corp_rep_sm)
# corp: is ONE unmeasured construct between the 4 drivers and COMP/LIKE enough?  rank-1 test = second canonical correlation
H <- cc$H; X <- as.matrix(H[, c("QUAL", "PERF", "CSOR", "ATTR")]); Y <- as.matrix(H[, c("COMP", "LIKE")]); cr <- cancor(X, Y)$cor; n <- nrow(H)
bart <- -(n - 1 - (4 + 2 + 1) / 2) * log(1 - cr[2]^2); cat("\ncorp: canonical correlations drivers vs (COMP, LIKE):", round(cr, 3), "| Bartlett test that rank = 1: chi2 =", round(bart, 2), "df 3, p =", signif(pchisq(bart, 3, lower.tail = FALSE), 3), "\n")
cat("corr(COMP, LIKE):", round(cor(H$COMP, H$LIKE), 3), "| partial corr given the 4 drivers:", round(cor(resid(lm(COMP ~ QUAL + PERF + CSOR + ATTR, H)), resid(lm(LIKE ~ QUAL + PERF + CSOR + ATTR, H))), 3), "\n")
# ECSI: is CB-SEM's chi-square difference for Image -> Quality significant?
mmr <- as.reflective(mobi_mms[[1]]); sm_rev <- relationships(paths(from = "Image", to = c("Expectation", "Quality", "Satisfaction", "Loyalty")), paths(from = "Expectation", to = c("Quality", "Value", "Satisfaction")),
  paths(from = "Quality", to = c("Value", "Satisfaction")), paths(from = "Value", to = "Satisfaction"), paths(from = "Satisfaction", to = c("Complaints", "Loyalty")), paths(from = "Complaints", to = "Loyalty"))
f0 <- suppressMessages(estimate_cbsem(mobi, mmr, mobi_sm))$lavaan_output; f1 <- suppressMessages(estimate_cbsem(mobi, mmr, sm_rev))$lavaan_output
cat("\nECSI CB-SEM, original vs +Image->Quality: scaled difference test\n"); print(tryCatch(lavTestLRT(f0, f1), error = function(e) conditionMessage(e)))
cat("unscaled difference:", round(fitMeasures(f0, "chisq") - fitMeasures(f1, "chisq"), 3), "p =", round(pchisq(fitMeasures(f0, "chisq") - fitMeasures(f1, "chisq"), 1, lower.tail = FALSE), 4), "\n")
cat("composite correlations Image/Expectation/Quality (PLS):\n"); print(round(cor(m$H[, c("Image", "Expectation", "Quality")]), 3))
cat("CB-SEM factor correlations Image/Expectation/Quality (original model):\n"); print(round(lavInspect(f0, "cor.lv")[c("Image", "Expectation", "Quality"), c("Image", "Expectation", "Quality")], 3))
# lambda curves
for (nm in c("mobi", "corp")) { x <- readRDS(paste0("results/lam_", nm, ".rds")); cat("\nlam_", nm, ".rds structure:\n", sep = ""); str(x, max.level = 2, give.attr = FALSE) }
