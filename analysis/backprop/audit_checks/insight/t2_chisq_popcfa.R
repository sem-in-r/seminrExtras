suppressMessages({library(seminr); library(lavaan)}); source("sim_population.R")
# (a) population CFA: implied factor correlations in the composite population, base vs omitted path
mod <- paste(sapply(1:J, function(a) paste0(cn[a], " =~ ", paste(it[blk == a], collapse = " + "))), collapse = "\n")
for (sc in c("base", "omitted_path")) { pop <- population(sc, "composite")
  w <- character(0); f <- withCallingHandlers(cfa(mod, sample.cov = pop$Sig, sample.nobs = 100000, std.lv = TRUE, se = "none", test = "none", bounds = FALSE),
        warning = function(x) { w <<- c(w, substr(gsub("\\s+", " ", conditionMessage(x)), 1, 100)); invokeRestart("muffleWarning") })
  cat("\n", sc, ": converged", lavInspect(f, "converged"), "| warnings:", if (length(w)) w else "none", "\n factor correlations (CFA on the population covariance matrix):\n"); print(round(lavInspect(f, "cor.lv"), 3))
  # composite correlations in the population for comparison
  Wt <- matrix(0, J*K, J); for (a in 1:J) Wt[blk == a, a] <- pop$wtrue; cat(" composite correlations:\n"); print(round(cov2cor(t(Wt) %*% pop$Sig %*% Wt), 3)) }
# (b) ECSI chi-square: original vs + Image -> Quality
source("specs.R"); mmr <- as.reflective(mobi_mms[[1]])
sm_rev <- relationships(paths(from = "Image", to = c("Expectation", "Quality", "Satisfaction", "Loyalty")), paths(from = "Expectation", to = c("Quality", "Value", "Satisfaction")),
  paths(from = "Quality", to = c("Value", "Satisfaction")), paths(from = "Value", to = "Satisfaction"), paths(from = "Satisfaction", to = c("Complaints", "Loyalty")), paths(from = "Complaints", to = "Loyalty"))
for (nm in c("original", "revised")) { smx <- if (nm == "original") mobi_sm else sm_rev
  w <- character(0); f <- withCallingHandlers(tryCatch(estimate_cbsem(mobi, mmr, smx), error = function(e) { cat("seminr error:", substr(conditionMessage(e), 1, 150), "\n"); NULL }), warning = function(x) { w <<- c(w, substr(gsub("\\s+", " ", conditionMessage(x)), 1, 110)); invokeRestart("muffleWarning") })
  if (!is.null(f)) { l <- f$lavaan_output; fm <- fitMeasures(l, c("chisq", "df", "chisq.scaled", "chisq.scaling.factor", "logl", "npar"))
    cat("\nECSI", nm, ": converged", lavInspect(l, "converged"), "iterations", lavInspect(l, "iterations"), "\n"); print(round(fm, 3)); cat(" warnings:", unique(w), sep = "\n  ")
    cat(" max |gradient| at solution:", signif(max(abs(lavInspect(l, "gradient"))), 3), "\n") } }
