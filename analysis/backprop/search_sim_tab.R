# Tables for the search simulation (results/search_sim.rds, made by search_sim.R)
# Args: [results file]
options(width = 200); a <- commandArgs(TRUE); r <- readRDS(if (length(a)) a[1] else "results/search_sim.rds"); cells <- r$cells[seq_along(r$out), ]; alpha <- 0.05
stages <- if (is.null(r$stages)) c("A", "B", "C1", "C2") else r$stages; level <- alpha / 4
target <- c(path = "C1 -> C4", shared = "{C1, C2} -> construct -> {C4, C5}", undirected = "C4 <-> C5", second = "second dimension of C3 -> {C4, C5}", interaction = "C1*C2 -> C3", saturation = "tanh construct {C3} -> C5")
same <- function(x) sub(" \\(the same model as .*\\)$", "", x)                              # a path that was numerically the same fit as another candidate keeps its own name
bare <- function(x) sub("^\\[[^]]*\\] ", "", same(x))                                     # an addition without its type prefix
pct <- function(x) sprintf("%5.1f%%", 100 * mean(x)); se <- function(x) sprintf("%.1f", 100 * sqrt(mean(x) * (1 - mean(x)) / length(x)))
first_p <- function(o, s) vapply(o, function(x) { p <- x$steps$p[x$steps$stage == s & x$steps$step == 1]; if (length(p)) p else NA_real_ }, 0)   # p-value of the first test of stage s
cat("Search simulation:", r$B, "generated data sets per test; stages", paste(stages, collapse = ", "), "\n")
cat(sprintf("Decision rule: a stage adds its best candidate if the search-adjusted p <= %.4f (= %.2f / 4), so that the whole search is at %.0f%%.\n", level, alpha, 100 * alpha))
nothing <- function(scens, title) { cat(title)
  for (i in which(cells$scenario %in% scens)) { o <- r$out[[i]]; st <- lapply(o, `[[`, "stage"); p1 <- vapply(stages, function(s) first_p(o, s), numeric(length(o)))
    any_add <- lengths(st) > 0; lenient <- apply(p1 <= alpha, 1, any, na.rm = TRUE)
    cat(sprintf("   %-13s n = %d (%d data sets)\n      anything added (the rule used): %s (SE %s) | by stage: %s\n      a rule of 5%% per stage instead:  %s (SE %s) | by stage: %s\n", cells$scenario[i], cells$n[i], length(o),
                pct(any_add), se(any_add), paste(stages, vapply(stages, function(s) pct(vapply(st, function(x) s %in% x, TRUE)), ""), collapse = ", "),
                pct(lenient), se(lenient), paste(stages, apply(p1 <= alpha, 2, function(x) pct(x[!is.na(x)])), collapse = ", "))) } }
nothing(c("null", "null_het", "null_het_endo"), "\n1. THE THEORY IS EXACTLY TRUE: how often is anything added? (target: at most 5%)\n")
nothing(c("factor_null", "factor_lowrel"), paste0("\n1b. THE THEORY IS TRUE FOR COMMON FACTORS, the composites are measured with error (reliability 0.74; factor_lowrel: mediator 0.46).\n",
        "    Here a composite model must show weak direct paths around the mediator, so additions are not purely false:\n"))
for (i in which(cells$scenario %in% c("factor_null", "factor_lowrel"))) { o <- r$out[[i]]; np <- vapply(o, function(x) sum(grepl("^\\[path\\]", x$added)), 0); md <- do.call(rbind, lapply(o, `[[`, "med"))
  if (!is.null(md)) { md <- md[md$status == "added", ]; v <- md$vanishing
    cat(sprintf("   %s n = %d: a direct path was added in %s of the data sets (mean number of paths %.2f). Mediator check of these %d paths: a 'vanishing reliability' of the mediator exists for %d;\n      it is %.2f on average (quartiles %.2f to %.2f), and the mediator's alpha in the same samples is %.2f on average. Corrected at alpha, the mean coefficient of the paths goes from %.2f to %.2f\n",
              cells$scenario[i], cells$n[i], pct(np > 0), mean(np), nrow(md), sum(!is.na(v)), mean(v, na.rm = TRUE), quantile(v, .25, na.rm = TRUE), quantile(v, .75, na.rm = TRUE), mean(md$alpha),
              mean(abs(md$coef)), mean(abs(md$coef_corrected), na.rm = TRUE))) } }
if (any(cells$scenario == "null_ordinal")) nothing("null_ordinal", paste0("\n1c. THE THEORY IS EXACTLY TRUE FOR THE CONTINUOUS RESPONSES, but every indicator is observed on a skewed 10-point scale\n",
        "    (the category shares of the ECSI items). Coarse, bounded items bend the relations a little, so the composite model is only approximately true:\n"))

cat("\n2. ONE STRUCTURE IS PLANTED: is it found, in the right place, and is anything else added?\n")
tab <- do.call(rbind, lapply(which(cells$scenario %in% names(target)), function(i) { o <- r$out[[i]]; tg <- target[[cells$scenario[i]]]; ad <- lapply(o, function(x) bare(x$added))
  found <- vapply(ad, function(a) tg %in% a, TRUE); exact <- vapply(ad, function(a) identical(a, tg), TRUE)
  # weaker evidence: the planted structure is the best candidate of some test with p <= 5% (it is then added or listed as 'suggestive only')
  sug <- vapply(o, function(x) any(same(x$steps$best) == tg & x$steps$p <= alpha), TRUE)
  data.frame(planted = cells$scenario[i], n = cells$n[i], data_sets = length(o), found = pct(found), SE = se(found), exactly_right = pct(exact), found_or_suggestive = pct(found | sug), nothing_added = pct(lengths(ad) == 0),
             something_else_only = pct(!found & lengths(ad) > 0), found_plus_extra = pct(found & lengths(ad) > 1), mean_number_added = round(mean(lengths(ad)), 2)) }))
if (!is.null(tab)) { print(tab, row.names = FALSE)
  cat("   found = the planted structure was added | exactly_right = it is the only addition (right number, right place) |\n   found_or_suggestive = added, or the best candidate of a test with p <= 5% (the report then lists it as 'suggestive only')\n") }

cat("\n3. What exactly was added (the most frequent outcomes per scenario; '-' = nothing)\n")
for (i in seq_len(nrow(cells))) { ad <- vapply(r$out[[i]], function(o) if (length(o$added)) paste(same(o$added), collapse = "  +  ") else "-", ""); tb <- sort(table(ad), decreasing = TRUE)
  cat(sprintf("   %s, n = %d\n", cells$scenario[i], cells$n[i])); for (j in seq_len(min(5, length(tb)))) cat(sprintf("      %5.1f%%  %s\n", 100 * tb[j] / length(ad), names(tb)[j])) }

cat("\n4. Number of additions per data set (share of data sets, %)\n")
cnt <- t(vapply(seq_len(nrow(cells)), function(i) { k <- pmin(lengths(lapply(r$out[[i]], `[[`, "added")), 3); as.numeric(table(factor(k, 0:3))) / length(k) }, numeric(4)))
dimnames(cnt) <- list(paste0(cells$scenario, ", n = ", cells$n), c("0", "1", "2", "3 or more")); print(round(100 * cnt, 1))
cat("\n5. Per search: mean gain in the sum of R2 over the outcomes | mean number of free-weight re-estimations of the whole network | mean seconds (one core) |\n",
    "  per 1000 re-estimations: how many stopped at the iteration limit | generated data sets that could not be fitted (total) | searches that ended with an error (total)\n", sep = "")
num <- function(o, what) vapply(o, function(x) if (is.null(x[[what]])) NA_real_ else as.numeric(x[[what]]), 0)
print(data.frame(cell = paste0(cells$scenario, ", n = ", cells$n), gain_sum_R2 = round(vapply(r$out, function(o) mean(num(o, "dR2")), 0), 4),
                 re_estimations = round(vapply(r$out, function(o) mean(num(o, "refits")), 0)), seconds = round(vapply(r$out, function(o) mean(num(o, "seconds")), 0), 1),
                 not_converged_per_1000 = round(vapply(r$out, function(o) 1000 * sum(num(o, "nonconv")) / sum(num(o, "refits")), 0), 2),
                 failed_data_sets = vapply(r$out, function(o) sum(num(o, "failed")), 0), failed_searches = cells$reps - lengths(r$out)), row.names = FALSE)
