# Tables for the search simulation (results/search_sim.rds, made by search_sim.R)
# Args: [results file]
options(width = 200); a <- commandArgs(TRUE); r <- readRDS(if (length(a)) a[1] else "results/search_sim.rds"); cells <- r$cells[seq_along(r$out), ]; alpha <- 0.05
stages <- if (is.null(r$stages)) c("A", "B", "C1", "C2") else r$stages; level <- alpha / 4
target <- c(path = "C1 -> C4", shared = "{C1, C2} -> construct -> {C4, C5}", undirected = "C4 <-> C5", second = "second dimension of C3 -> {C4, C5}", interaction = "C1*C2 -> C3")
bare <- function(x) sub("^\\[[^]]*\\] ", "", x)                                           # an addition without its type prefix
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
lr <- which(cells$scenario == "factor_lowrel")
for (i in lr) { o <- r$out[[i]]; np <- vapply(o, function(x) sum(grepl("^\\[path\\]", x$added)), 0); md <- do.call(rbind, lapply(o, `[[`, "med"))
  if (!is.null(md)) cat(sprintf("   factor_lowrel n = %d: a direct path was added in %s of the data sets (mean number of paths %.2f). For those paths the 'vanishing reliability' of the mediator was %.2f on average\n      (quartiles %.2f to %.2f), and the mediator's alpha in the same samples %.2f on average: the check flags them as possible measurement artefacts\n",
              cells$n[i], pct(np > 0), mean(np), mean(md$vanishing), quantile(md$vanishing, .25), quantile(md$vanishing, .75), mean(md$alpha))) }

cat("\n2. ONE STRUCTURE IS PLANTED: is it found, in the right place, and is anything else added?\n")
tab <- do.call(rbind, lapply(which(cells$scenario %in% names(target)), function(i) { o <- r$out[[i]]; tg <- target[[cells$scenario[i]]]; ad <- lapply(o, function(x) bare(x$added))
  found <- vapply(ad, function(a) tg %in% a, TRUE); exact <- vapply(ad, function(a) identical(a, tg), TRUE)
  # weaker evidence: the planted structure is the best candidate of some test with p <= 5% (it is then added or listed as 'suggestive only')
  sug <- vapply(o, function(x) any(x$steps$best == tg & x$steps$p <= alpha), TRUE)
  data.frame(planted = cells$scenario[i], n = cells$n[i], data_sets = length(o), found = pct(found), SE = se(found), exactly_right = pct(exact), found_or_suggestive = pct(found | sug), nothing_added = pct(lengths(ad) == 0),
             something_else_only = pct(!found & lengths(ad) > 0), found_plus_extra = pct(found & lengths(ad) > 1), mean_number_added = round(mean(lengths(ad)), 2)) }))
if (!is.null(tab)) { print(tab, row.names = FALSE)
  cat("   found = the planted structure was added | exactly_right = it is the only addition (right number, right place) |\n   found_or_suggestive = added, or the best candidate of a test with p <= 5% (the report then lists it as 'suggestive only')\n") }

cat("\n3. What exactly was added (the most frequent outcomes per scenario; '-' = nothing)\n")
for (i in seq_len(nrow(cells))) { ad <- vapply(r$out[[i]], function(o) if (length(o$added)) paste(o$added, collapse = "  +  ") else "-", ""); tb <- sort(table(ad), decreasing = TRUE)
  cat(sprintf("   %s, n = %d\n", cells$scenario[i], cells$n[i])); for (j in seq_len(min(5, length(tb)))) cat(sprintf("      %5.1f%%  %s\n", 100 * tb[j] / length(ad), names(tb)[j])) }

cat("\n4. Number of additions per data set (share of data sets, %)\n")
cnt <- t(vapply(seq_len(nrow(cells)), function(i) { k <- pmin(lengths(lapply(r$out[[i]], `[[`, "added")), 3); as.numeric(table(factor(k, 0:3))) / length(k) }, numeric(4)))
dimnames(cnt) <- list(paste0(cells$scenario, ", n = ", cells$n), c("0", "1", "2", "3 or more")); print(round(100 * cnt, 1))
cat("\n5. Per search: mean gain in the sum of R2 over the outcomes | mean number of free-weight re-estimations of the whole network | mean seconds (one core)\n")
print(data.frame(cell = paste0(cells$scenario, ", n = ", cells$n), gain_sum_R2 = round(vapply(r$out, function(o) mean(vapply(o, `[[`, 0, "dR2")), 0), 4),
                 re_estimations = round(vapply(r$out, function(o) mean(vapply(o, function(x) if (is.null(x$refits)) NA_real_ else x$refits, 0)), 0)),
                 seconds = round(vapply(r$out, function(o) mean(vapply(o, `[[`, 0, "seconds")), 0), 1)), row.names = FALSE)
