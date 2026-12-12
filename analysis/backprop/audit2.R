# CB-SEM failures under resampling: why?
options(width=200); suppressMessages(library(seminr)); source("machinery.R"); source("specs.R")
run <- function(d, mm, sm, nb = 120) { set.seed(5); idx <- lapply(1:nb, function(i) sample(nrow(d), replace = TRUE))
  parallel::mclapply(idx, function(r) { msgs <- character(0)
    fit <- withCallingHandlers(tryCatch(lavaan::sem(model = ref$lavaan_model, data = d[r, ], std.lv = TRUE, estimator = "ML", se = "none", test = "none"), error = function(e) { msgs <<- c(msgs, paste("ERROR", conditionMessage(e))); NULL }),
       warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") })
    conv <- !is.null(fit) && lavaan::lavInspect(fit, "converged"); adm <- conv && isTRUE(suppressWarnings(lavaan::lavInspect(fit, "post.check")))
    ss <- if (conv) { s <- lavaan::standardizedSolution(fit, se = FALSE); s$est.std[s$op == "~"] } else NA
    list(msg = paste(substr(gsub("\\s+", " ", msgs), 1, 70), collapse = " || "), conv = conv, adm = adm, paths = ss) }, mc.cores = 4) }
for (nm in c("mobi", "corp")) { d <- if (nm == "mobi") mobi else corp_rep; mm <- if (nm == "mobi") mobi_mms[[1]] else corp_rep_mms[[1]]; sm <- if (nm == "mobi") mobi_sm else corp_rep_sm
  ref <- suppressMessages(estimate_cbsem(d, as.reflective(mm), sm)); r <- run(d, mm, sm)
  cat("\n=====", nm, "\n"); cat("converged:", mean(sapply(r, `[[`, "conv")), " converged & admissible:", mean(sapply(r, `[[`, "adm")), " any warning:", mean(sapply(r, function(x) nchar(x$msg) > 0)), "\n")
  print(sort(table(sapply(r, `[[`, "msg")), decreasing = TRUE)[1:6])
  P <- do.call(rbind, lapply(r[sapply(r, `[[`, "conv")], `[[`, "paths"))
  cat("CB-SEM std path bootstrap spread over converged resamples: SD vs robust SD (1.4826*MAD)\n"); print(round(rbind(sd = apply(P, 2, sd), robust = apply(P, 2, mad), share_abs_gt_1 = colMeans(abs(P) > 1)), 2)) }
