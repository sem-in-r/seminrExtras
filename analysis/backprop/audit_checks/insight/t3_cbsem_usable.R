# Why is CB-SEM "usable" in only 1-10% of samples (omitted path, composite population)?
suppressMessages(library(seminr)); source("sim_population.R")
pop <- population("omitted_path", "composite"); popb <- population("base", "composite")
set.seed(1); msgs <- character(0); lav_conv <- logical(0); lav_warn <- character(0)
for (r in 1:20) { d <- draw(pop, 300)
  e <- tryCatch({ suppressMessages(estimate_cbsem(d, mmR, sm, estimator = "ML", se = "none", test = "none")); "OK" }, error = function(e) conditionMessage(e))
  msgs <- c(msgs, substr(e, 1, 110))
  # same model directly in lavaan
  mod <- paste(c(sapply(1:J, function(a) paste0(cn[a], " =~ ", paste(it[blk == a], collapse = " + "))), "C2 ~ C1", "C3 ~ C1 + C2", "C4 ~ C2 + C3"), collapse = "\n")
  w <- character(0); f <- withCallingHandlers(lavaan::sem(mod, d, std.lv = TRUE, se = "none", test = "none"), warning = function(x) { w <<- c(w, substr(conditionMessage(x), 1, 90)); invokeRestart("muffleWarning") })
  lav_conv <- c(lav_conv, lavaan::lavInspect(f, "converged")); lav_warn <- c(lav_warn, if (length(w)) w[1] else "none") }
cat("seminr::estimate_cbsem outcome, 20 samples n=300, omitted_path/composite:\n"); print(table(msgs))
cat("direct lavaan::sem on the same samples: converged share", mean(lav_conv), "\n"); print(table(lav_warn))
set.seed(1); mb <- character(0); for (r in 1:20) { d <- draw(popb, 300); mb <- c(mb, tryCatch({ suppressMessages(estimate_cbsem(d, mmR, sm, estimator = "ML", se = "none", test = "none")); "OK" }, error = function(e) substr(conditionMessage(e), 1, 110))) }
cat("base/composite:\n"); print(table(mb))
