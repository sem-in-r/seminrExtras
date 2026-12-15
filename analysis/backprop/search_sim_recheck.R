# Re-run selected data sets of a finished simulation file with the current code and the same seeds, and compare.
# Written after the heteroskedasticity factor was corrected (a regressor that an equation already contains is not a new
# direction, see het_factor in net_search.R). That correction can change a search only after a product or square was
# added, so exactly the data sets with such an addition are re-run. A few data sets without one are re-run as a
# control: they must come out identical in every stored number, which checks the seeds and that nothing else changed.
# Args: FILE CONTROLS [CELLS] [WRITE]
#   FILE     results file of search_sim.R
#   CONTROLS number of cells from which one unaffected data set is re-run as a control
#   CELLS    which cells of the file to check, e.g. 1-8 (default: all)
#   WRITE    1 = store the re-run results in the file (only needed if a decision changed)
a <- commandArgs(TRUE); file <- a[1]; n_control <- as.integer(a[2]); write <- length(a) > 3 && a[4] == "1"
# population, generator and one(): the part of search_sim.R before its run section (its own arguments are not used here)
src <- readLines("search_sim.R"); suppressWarnings(eval(parse(text = src[seq_len(grep("^OUT <- ", src)[1] - 1)])))
r <- readRDS(file); cells <- r$cells; B <- r$B; STAGES <- if (is.null(r$stages)) c("A", "B", "C1", "C2") else r$stages; TANH <- if (is.null(r$tanh_starts)) 0L else r$tanh_starts
which_cells <- if (length(a) > 2 && nzchar(a[3]) && a[3] != "all") { v <- as.integer(strsplit(a[3], "-")[[1]]); seq(v[1], v[length(v)]) } else seq_along(r$out)
set.seed(2026); seeds <- lapply(cells$reps, function(m) sample.int(1e8, m))                                  # as in search_sim.R
key <- function(x) list(x$added, x$stage, round(x$p_added, 10), x$steps)
changed <- 0; rerun <- 0; controls <- 0
for (i in which_cells) { o <- r$out[[i]]; stopifnot(length(o) == cells$reps[i])                               # no failed searches, so results and seeds line up
  aff <- which(vapply(o, function(x) any(grepl("^\\[product\\]", x$added)), TRUE)); ctrl <- if (match(i, which_cells) <= n_control) setdiff(seq_along(o), aff)[1] else integer(0)
  for (j in c(aff, ctrl)) { set.seed(seeds[[i]][j]); new <- one(cells$n[i], cells$scenario[i], STAGES)
    if (j %in% aff) { rerun <- rerun + 1; same <- identical(new$added, o[[j]]$added); if (!same) changed <- changed + 1
      cat(sprintf("%-14s n=%d data set %3d | stored: %s | current code: %s | additions %s\n", cells$scenario[i], cells$n[i], j, paste(o[[j]]$added, collapse = " + "), paste(new$added, collapse = " + "), if (same) "the same" else "DIFFERENT"))
      if (write) r$out[[i]][[j]] <- new
    } else { controls <- controls + 1; same <- identical(key(new), key(o[[j]]))
      cat(sprintf("%-14s n=%d data set %3d (control, no product added) | identical in every stored number: %s\n", cells$scenario[i], cells$n[i], j, same)); stopifnot(same) } } }
cat(sprintf("\n%s, cells %s: %d data sets with a product or square addition were re-run with the current code; the additions changed in %d of them. %d control data sets were reproduced exactly.\n",
            file, paste(range(which_cells), collapse = " to "), rerun, changed, controls))
if (write && rerun > 0) { saveRDS(r, file); cat("the re-run results were stored in the file\n") }
