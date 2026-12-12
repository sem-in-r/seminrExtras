suppressMessages(library(seminr)); source("specs.R")
for (nm in names(corp_rep_mms)) { p <- suppressMessages(estimate_pls(corp_rep, corp_rep_mms[[nm]], corp_rep_sm)); H <- as.data.frame(p$construct_scores)
  f <- summary(lm(CUSA ~ QUAL + PERF + CSOR + ATTR + COMP + LIKE, H)); f0 <- summary(lm(CUSA ~ COMP + LIKE, H))
  cat(sprintf("%-14s QUAL->CUSA beta %.3f (t %.2f) | R2 CUSA specified %.3f -> all upstream %.3f | R2(QUAL ~ COMP+LIKE) %.3f | cor(QUAL,CUSA) %.3f\n", nm, f$coefficients["QUAL", 1], f$coefficients["QUAL", 3], f0$r.squared, f$r.squared, summary(lm(QUAL ~ COMP + LIKE, H))$r.squared, cor(H$QUAL, H$CUSA))) }
