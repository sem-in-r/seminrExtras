# Do the familiar tools of PLS-SEM agree with what the search added?
#
# For every single path that the search added (results/search_<name>.rds) the PLS-SEM model is re-estimated in seminr
# with the paths included one after the other, and three standard checks are run on each added path:
#   1. its bootstrap t value and 95% interval                         (seminr::bootstrap_model)
#   2. BIC of the outcome's equation without and with the path        (seminr summary; smaller is better)
#   3. CVPAT: is the cross-validated prediction loss with the path lower than without it?
#                                                                      (seminrExtras::assess_cvpat_compare)
# Single paths that the search lists as "suggestive only" (best candidate of a stage at 5%, but not at the level of the
# whole search) are checked in the same way, after the added ones, and are marked.
# A second dimension inside a block has a PLS-SEM counterpart: the block is split into two constructs. The split follows
# the profile that the search stored: among the outcomes that the block feeds, take the two whose outcome-specific
# weighted sums of the block's indicators correlate least; every indicator goes to the one in which its weight is larger.
# Both parts then predict every outcome that the block fed, and the split model is compared with the unsplit one
# (R2, bootstrap, CVPAT). This is exploratory: the split was chosen on the same data, so these checks are optimistic.
# It is done for the Mode A cases only. Additions that PLS-SEM cannot express at all (a construct without indicators,
# a tanh construct) have no check and are listed as such.
# Args: CORES [names ...]
options(width = 200); source("harness.R"); suppressMessages(library(seminrExtras))
args <- commandArgs(TRUE); CORES <- as.integer(args[1]); only <- args[-1]
cases <- list(ecsi = list(data = mobi, mm = mobi_mms[[1]], title = "ECSI (mobi), PLS Mode A"), corp = list(data = corp_rep, mm = corp_rep_mms[[2]], title = "Corporate reputation, PLS Mode A"),
              corp_published = list(data = corp_rep, mm = corp_rep_mms[[1]], title = "Corporate reputation, PLS with the published weighting (Mode B drivers, Mode A outcomes)", file = "corp"))
if (length(only)) cases <- cases[only]
sm_from_pred <- function(pred) do.call(relationships, unname(lapply(names(pred), function(t) paths(from = pred[[t]], to = t))))
for (nm in names(cases)) { cs <- cases[[nm]]; res <- readRDS(sprintf("results/search_%s.rds", if (is.null(cs$file)) nm else cs$file)); pred <- res$setup$theory
  cat("\n\n==========================================================================================\n", cs$title, "\n", sep = "")
  other <- Filter(function(a) !(a$type %in% c("path", "second dimension")), res$added); if (length(other)) cat("not expressible in PLS-SEM (no check here):", paste(vapply(other, function(a) a$label, ""), collapse = "; "), "\n")
  pred_added <- pred; for (a in Filter(function(a) a$type == "path", res$added)) pred_added[[a$to]] <- c(pred_added[[a$to]], a$from)      # theory + the added paths
  for (a in Filter(function(a) a$type == "second dimension" && !is.null(a$profile), res$added)) { if (!is.null(cs$file)) { cat("second dimension of", a$block, ": split check done for the Mode A case only\n"); next }
    pf <- a$profile; ij <- which(pf$cor == min(pf$cor), arr.ind = TRUE)[1, ]; o <- colnames(pf$cor)[ij]; part <- ifelse(pf$weights[, o[1]] >= pf$weights[, o[2]], 1, 2); nm2 <- paste0(a$block, c("a", "b"))
    items <- res$theory$arch$items; parts <- split(rownames(pf$weights), part)
    cat("\n--- second dimension of", a$block, "as a split of the block (exploratory; the split is chosen on the same data)\n")
    cat(sprintf("    %s = {%s}: the indicators that weigh more in the block's effect on %s\n    %s = {%s}: the indicators that weigh more in its effect on %s\n", nm2[1], paste(parts[[1]], collapse = ", "), o[1], nm2[2], paste(parts[[2]], collapse = ", "), o[2]))
    mm2 <- do.call(constructs, unlist(lapply(names(items), function(b) if (b == a$block) list(composite(nm2[1], parts[[1]]), composite(nm2[2], parts[[2]])) else list(composite(b, items[[b]]))), recursive = FALSE))
    pred2 <- lapply(pred_added, function(pr) unlist(lapply(pr, function(x) if (x == a$block) nm2 else x)))
    before <- suppressMessages(estimate_pls(cs$data, cs$mm, sm_from_pred(pred_added))); after <- suppressMessages(estimate_pls(cs$data, mm2, sm_from_pred(pred2)))
    cat("    correlation of the two parts:", round(cor(after$construct_scores[, nm2[1]], after$construct_scores[, nm2[2]]), 3), "\n")
    bt <- summary(suppressMessages(bootstrap_model(after, nboot = 2000, cores = CORES, seed = 123)))$bootstrapped_paths
    rows <- as.vector(outer(nm2, a$to, function(f, t) paste0(f, "  ->  ", t))); cat("    PLS paths of the two parts (bootstrap, 2000 resamples):\n"); print(round(bt[rows, c("Original Est.", "Bootstrap SD", "T Stat.", "2.5% CI", "97.5% CI")], 3))
    cat("    R2 before the split:", paste(a$to, round(before$rSquared["Rsq", a$to], 3), collapse = " | "), "\n    R2 after the split: ", paste(a$to, round(after$rSquared["Rsq", a$to], 3), collapse = " | "), "\n")
    cat("    BIC before:", paste(a$to, round(summary(before)$it_criteria["BIC", a$to], 1), collapse = " | "), "\n    BIC after: ", paste(a$to, round(summary(after)$it_criteria["BIC", a$to], 1), collapse = " | "), "\n")
    cv <- suppressMessages(assess_cvpat_compare(established_model = before, alternative_model = after, testtype = "two.sided", nboot = 2000, seed = 123, technique = predict_DA, noFolds = 10, reps = 10, cores = CORES))
    cat("    CVPAT, unsplit model (established) against split model (alternative), 10 folds x 10:\n"); print(cv) }
  ends <- function(a) { if (is.null(a$from)) { x <- strsplit(a$label, " -> ", fixed = TRUE)[[1]]; a$from <- x[1]; a$to <- x[2] }; a }
  adds <- c(lapply(Filter(function(a) a$type == "path", res$added), function(a) c(a, list(status = "added by the search"))),
            lapply(Filter(function(a) a$type == "path", res$suggested), function(a) c(ends(a), list(status = "SUGGESTIVE ONLY, not added by the search"))))
  if (!length(adds)) { cat("the search added or suggested no single path\n"); next }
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
