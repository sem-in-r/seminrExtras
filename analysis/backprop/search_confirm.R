# Do the familiar tools of PLS-SEM agree with what the search added?
#
# For every single path that the search added (results/search_<name>.rds) the PLS-SEM model is re-estimated in seminr
# with the paths included one after the other, and three standard checks are run on each added path:
#   1. its bootstrap t value and 95% interval                         (seminr::bootstrap_model)
#   2. BIC of the outcome's equation without and with the path        (seminr summary; smaller is better)
#   3. CVPAT: is the cross-validated prediction loss with the path lower than without it?
#                                                                      (seminrExtras::assess_cvpat_compare)
# Additions that PLS-SEM cannot express (a construct without indicators, a second weighted sum of a block, a tanh
# construct) have no such check and are listed as such. Single paths that the search lists as "suggestive only" (best
# candidate of a stage at 5%, but not at the level of the whole search) are checked in the same way, after the added
# ones, and are marked.
# Args: CORES [names ...]
options(width = 200); source("harness.R"); suppressMessages(library(seminrExtras))
args <- commandArgs(TRUE); CORES <- as.integer(args[1]); only <- args[-1]
cases <- list(ecsi = list(data = mobi, mm = mobi_mms[[1]], title = "ECSI (mobi), PLS Mode A"), corp = list(data = corp_rep, mm = corp_rep_mms[[2]], title = "Corporate reputation, PLS Mode A"),
              corp_published = list(data = corp_rep, mm = corp_rep_mms[[1]], title = "Corporate reputation, PLS with the published weighting (Mode B drivers, Mode A outcomes)", file = "corp"))
if (length(only)) cases <- cases[only]
sm_from_pred <- function(pred) do.call(relationships, unname(lapply(names(pred), function(t) paths(from = pred[[t]], to = t))))
for (nm in names(cases)) { cs <- cases[[nm]]; res <- readRDS(sprintf("results/search_%s.rds", if (is.null(cs$file)) nm else cs$file)); pred <- res$setup$theory
  cat("\n\n==========================================================================================\n", cs$title, "\n", sep = "")
  other <- Filter(function(a) a$type != "path", res$added); if (length(other)) cat("not expressible as a PLS-SEM path (no check here):", paste(vapply(other, function(a) a$label, ""), collapse = "; "), "\n")
  ends <- function(a) { if (is.null(a$from)) { x <- strsplit(a$label, " -> ", fixed = TRUE)[[1]]; a$from <- x[1]; a$to <- x[2] }; a }
  adds <- c(lapply(Filter(function(a) a$type == "path", res$added), function(a) c(a, list(status = "added by the search"))),
            lapply(Filter(function(a) a$type == "path", res$suggested), function(a) c(ends(a), list(status = "SUGGESTIVE ONLY, not added by the search"))))
  if (!length(adds)) { cat("the search added or suggested no single path; nothing to check\n"); next }
  prev <- suppressMessages(estimate_pls(cs$data, cs$mm, sm_from_pred(pred)))
  for (a in adds) { pred[[a$to]] <- c(pred[[a$to]], a$from); cur <- suppressMessages(estimate_pls(cs$data, cs$mm, sm_from_pred(pred)))
    cat("\n--- path:", a$label, "|", a$status, "(search-adjusted p =", format(a$p, digits = 3), ")\n")
    bt <- summary(suppressMessages(bootstrap_model(cur, nboot = 2000, cores = CORES, seed = 123)))$bootstrapped_paths; row <- bt[paste0(a$from, "  ->  ", a$to), ]
    cat(sprintf("1. PLS path coefficient %.3f | bootstrap SE %.3f | t = %.2f | 95%% interval %.3f to %.3f | R2 of %s: %.3f -> %.3f\n", row["Original Est."], row["Bootstrap SD"], row["T Stat."], row["2.5% CI"], row["97.5% CI"],
                a$to, prev$rSquared["Rsq", a$to], cur$rSquared["Rsq", a$to]))
    cat(sprintf("2. BIC of the %s equation: %.1f without the path, %.1f with it (difference %.1f; negative favours the path)\n", a$to, summary(prev)$it_criteria["BIC", a$to], summary(cur)$it_criteria["BIC", a$to],
                summary(cur)$it_criteria["BIC", a$to] - summary(prev)$it_criteria["BIC", a$to]))
    cv <- suppressMessages(assess_cvpat_compare(established_model = prev, alternative_model = cur, testtype = "two.sided", nboot = 2000, seed = 123, technique = predict_DA, noFolds = 10, reps = 10, cores = CORES))
    cat("3. CVPAT, model without the path (established) against model with it (alternative), 10 folds x 10:\n"); print(cv)
    prev <- cur } }
