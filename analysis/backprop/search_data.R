# The structured search on the real data. Every candidate and every generated data set is estimated with all
# weights free (net_engine.R); nothing is held at fixed scores.
#   ecsi      ECSI (mobi), the theory of the seminr demo
#   ecsi_rev  ECSI with Image -> Quality already in the theory
#   corp      corporate reputation
#   corp_rev  corporate reputation with QUAL -> CUSA already in the theory
# Args: B CORES [names ...]      (B = number of generated data sets per test; B = 0 prints the report of a saved search
#                                 again, without computing anything)
# Two sensitivity switches (environment variables); results then go to search_<name>_<switch>.rds:
#   SEARCH_PRODUCTS=upstream  the wider product stage: products and squares of any constructs upstream of an outcome,
#                             not only of its own predictors
#   SEARCH_LAMBDA=0.25        another weight on the measurement part of the loss (1 = the composite-backprop / GSCA loss);
#                             a smaller value ties the weights less to their own block, so they can move more
#   SEARCH_LEVEL=0.05         the lenient rule: every stage tested at 5% on its own (default 0.0125 = 0.05 / 4, which keeps
#                             the whole search at 5%)
options(width = 220); source("harness.R"); source("net_search.R"); RNGkind("L'Ecuyer-CMRG")
args <- commandArgs(TRUE); B <- as.integer(args[1]); CORES <- as.integer(args[2]); only <- args[-(1:2)]
PRODUCTS <- if (identical(Sys.getenv("SEARCH_PRODUCTS"), "upstream")) "upstream" else "predictors"; LAMBDA <- as.numeric(Sys.getenv("SEARCH_LAMBDA", "1")); LEVEL <- as.numeric(Sys.getenv("SEARCH_LEVEL", "0.0125"))
suffix <- paste0(c(if (PRODUCTS == "upstream") "_upstream", if (LAMBDA != 1) paste0("_lambda", LAMBDA), if (LEVEL != 0.0125) paste0("_level", LEVEL)), collapse = "")
mobi_sm_rev <- relationships(
  paths(from = "Image",        to = c("Expectation", "Quality", "Satisfaction", "Loyalty")),
  paths(from = "Expectation",  to = c("Quality", "Value", "Satisfaction")),
  paths(from = "Quality",      to = c("Value", "Satisfaction")),
  paths(from = "Value",        to = c("Satisfaction")),
  paths(from = "Satisfaction", to = c("Complaints", "Loyalty")),
  paths(from = "Complaints",   to = "Loyalty"))
corp_rep_sm_rev <- relationships(
  paths(from = c("QUAL", "PERF", "CSOR", "ATTR"), to = c("COMP", "LIKE")),
  paths(from = "QUAL",                            to = "CUSA"),
  paths(from = c("COMP", "LIKE"),                 to = c("CUSA", "CUSL")),
  paths(from = "CUSA",                            to = "CUSL"))
cases <- list(ecsi     = list(data = mobi,     mm = mobi_mms[[1]],     sm = mobi_sm,         title = "ECSI (mobi), theory model of the seminr demo"),
              ecsi_rev = list(data = mobi,     mm = mobi_mms[[1]],     sm = mobi_sm_rev,     title = "ECSI (mobi), theory model with Image -> Quality"),
              corp     = list(data = corp_rep, mm = corp_rep_mms[[2]], sm = corp_rep_sm,     title = "Corporate reputation"),
              corp_rev = list(data = corp_rep, mm = corp_rep_mms[[2]], sm = corp_rep_sm_rev, title = "Corporate reputation, theory model with QUAL -> CUSA"))
if (length(only)) cases <- cases[only]
for (nm in names(cases)) { cs <- cases[[nm]]; pls <- suppressMessages(estimate_pls(cs$data, cs$mm, cs$sm)); arch <- arch_from_net(sem_network(pls), lambda = LAMBDA)
  cat("\n\n==========================================================================================\n", cs$title, " | n = ", nrow(cs$data), if (B > 0) paste0(" | ", B, " generated data sets per test | ", CORES, " cores"), "\n", sep = "")
  cat("theory model:", paste(vapply(names(arch$pred), function(t) paste0(t, " <- {", paste(arch$pred[[t]], collapse = ", "), "}"), ""), collapse = "; "), "\n")
  if (PRODUCTS == "upstream") cat("product stage: products and squares of ANY upstream constructs (wider variant)\n")
  if (LAMBDA != 1) cat("weight on the measurement part of the loss:", LAMBDA, "\n")
  if (LEVEL != 0.0125) cat("LENIENT RULE: every stage is tested at", LEVEL, "on its own; the error rate of the whole search is then well above 5%\n")
  file <- sprintf("results/search_%s%s.rds", nm, suffix)
  if (B == 0) res <- readRDS(file) else { set.seed(20261215); res <- run_search(arch, cs$data, B = B, cores = CORES, level = LEVEL, products = PRODUCTS, min_draws = min(B, 200)) }
  report_search(res, reliability = summary(pls)$reliability)
  if (B > 0) saveRDS(res, file) }
