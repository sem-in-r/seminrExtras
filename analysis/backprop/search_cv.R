# Structure versus data, out of sample.
#
# A ladder of models that use less and less of the theory's structure and more and more of the raw data. Each rung
# predicts every outcome construct's indicators from everything measured upstream of it ("upstream" = constructs in
# an earlier layer of the theory model), and is scored by the out-of-sample R2 of the outcome's scale score
# (mean of its indicators), the measure used throughout this lab. Predictors are always observed values (the
# "direct antecedents" way of predicting), so the rungs differ only in how they may use the upstream data:
#
#   pls           PLS-SEM (Mode A), theory structure
#   theory        composite network, theory structure, all weights free
#   search        theory + whatever the calibrated search adds. The WHOLE search is repeated inside every training
#                 fold, so its out-of-sample R2 is an honest estimate for the procedure, not for one chosen model
#   chosen        theory + the additions that the search chose on ALL cases (results/search_<name>.rds), kept fixed and
#                 re-estimated on every training fold. Optimistic, because the test cases helped to choose the structure;
#                 it shows what exactly these additions are worth out of sample
#   all_paths     every upstream construct predicts every outcome (no path restrictions; one composite per block)
#   all_paths_pw  all paths, and every predictor block acts through its own free weighted sum that does not have to
#                 represent its indicators ("predictive weights")
#   items_ridge   no constructs on the predictor side: ridge regression on all upstream indicators
#   items_forest  no constructs and no linearity: random forest on all upstream indicators
#
# and a forced path: the best remaining empty construct (by gain minus a BIC penalty) is added again and again,
# whether or not it is supported, to see what "increasingly more" does in sample and out of sample.
# Args: REPS CORES B FOLDS [names ...]
options(width = 220); source("harness.R"); source("net_search.R"); suppressMessages(library(ranger)); RNGkind("L'Ecuyer-CMRG")
args <- commandArgs(TRUE); REPS <- as.integer(args[1]); CORES <- as.integer(args[2]); B <- as.integer(args[3]); FOLDS <- as.integer(args[4]); only <- args[-(1:4)]
STEPS <- 6
cases <- list(ecsi = list(data = mobi,     mm = mobi_mms[[1]],     sm = mobi_sm,     title = "ECSI (mobi)"),
              corp = list(data = corp_rep, mm = corp_rep_mms[[2]], sm = corp_rep_sm, title = "Corporate reputation"))
if (length(only)) cases <- cases[only]

# ---- the rungs ---------------------------------------------------------------------------------------
std_with <- function(fit, d) { sc <- fit$P$scaling; (as.matrix(d[, fit$P$items]) - rep(sc$mu, each = nrow(d))) / rep(sc$sd, each = nrow(d)) }
# predicted scale scores of the outcomes from a fitted network: mean of the predicted indicators, raw scale
scale_pred <- function(fit, d, outs) { Xh <- net_predict_std(fit, std_with(fit, d), "DA"); sc <- fit$P$scaling
  Xr <- Xh * rep(sc$sd, each = nrow(Xh)) + rep(sc$mu, each = nrow(Xh)); colnames(Xr) <- fit$P$items
  vapply(outs, function(t) rowMeans(Xr[, fit$arch$items[[t]], drop = FALSE]), numeric(nrow(d))) }
arch_all <- function(arch) { S <- theory_setup(arch); for (t in S$endo) arch$pred[[t]] <- S$blocks[S$layer < S$layer[t]]; arch }
arch_pw  <- function(arch) { for (j in intersect(names(arch$items), unique(unlist(arch$pred)))) if (length(arch$items[[j]]) >= 2) {
    arch$extra[[length(arch$extra) + 1]] <- list(name = paste0(j, ".1"), type = "items", block = j); arch$pred <- lapply(arch$pred, function(p) replace(p, p == j, paste0(j, ".1"))) }
  arch }
fit_pw <- function(arch, d, f_all) { a <- arch_pw(arch_all(arch)); st <- f_all$par; for (e in a$extra) st[[e$name]] <- f_all$par[[e$block]]; net_fit(a, d, st) }
# ridge regression of y on standardized X; the penalty minimises the exact leave-one-out error
ridge <- function(X, y, grid = 10^seq(-3, 3, length.out = 31)) { n <- nrow(X); mu <- colMeans(X); s <- apply(X, 2, sd); Xs <- (X - rep(mu, each = n)) / rep(s, each = n); ym <- mean(y)
  sv <- svd(Xs); d2 <- sv$d^2; uy <- drop(crossprod(sv$u, y - ym))
  press <- vapply(grid * n, function(l) { sh <- d2 / (d2 + l); e <- (y - ym) - drop(sv$u %*% (sh * uy)); h <- 1 / n + drop(sv$u^2 %*% sh); sum((e / (1 - h))^2) }, 0)
  l <- grid[which.min(press)] * n; b <- drop(sv$v %*% (sv$d / (d2 + l) * uy))
  list(predict = function(Xn) ym + drop(((Xn - rep(mu, each = nrow(Xn))) / rep(s, each = nrow(Xn))) %*% b), penalty = l / n) }
# forced path: add the best remaining candidate of any kind, by robust gain minus k * log(n); no test, no stopping
greedy_path <- function(fit, data, S, steps, top = 8, after = function(fit) NULL) { n <- fit$n; path <- list()
  for (s in seq_len(steps)) { opts <- list()
    add <- function(label, type, k, G, get) opts[[length(opts) + 1]] <<- list(label = label, type = type, k = k, G = G, get = get)
    # a block that already acts through two weighted sums (its ".1" and ".2" nodes) is not offered a "missing path" to the same outcome
    twice <- function(j, t) paste0(j, ".1") %in% fit$arch$pred[[t]]
    cA <- Filter(function(cd) (cd$type == "path" && !twice(cd$from, cd$to)) || (cd$type == "shared" && !any(outer(cd$src, cd$to, Vectorize(twice)))), cands_A(fit$arch, S))
    if (length(cA)) { ev <- eval_A(cA, fit, data); for (i in seq_along(cA)) local({ f1 <- ev$fits[[i]]; add(cA[[i]]$label, cA[[i]]$type, cA[[i]]$k, ev$R[i], function() f1) }) }
    for (j in Filter(function(j) length(fit$arch$items[[j]]) >= 2 && sum(vapply(fit$arch$pred, function(pr) j %in% pr, TRUE)) >= 2, S$blocks)) local({
      succ <- names(fit$arch$pred)[vapply(fit$arch$pred, function(pr) j %in% pr, TRUE)]; o <- fit_block(block_models(fit$arch, j, succ), j, succ, data, fit$par)
      add(paste0("second dimension of ", j, " -> {", paste(succ, collapse = ", "), "}"), "second dimension", 2 * length(fit$arch$items[[j]]) + length(succ) - 4, gain(fit, o$f2, succ) / het_block(fit, j, succ), function() o$f2) })
    c1 <- cands_C1(fit$arch); if (length(c1)) { e1 <- eval_C1(c1, fit, data, top); for (i in which(!is.na(e1$G))) local({ cd <- c1[[i]]; add(cd$label, "product", 1, e1$R[i], function() net_fit(apply_cand(fit$arch, cd), data, fit$par)) }) }
    for (cd in cands_C2(fit$arch)) local({ f1 <- fit_C2(cd, fit, data); add(cd$label, "tanh", cd$k, gain(fit, f1, cd$to) / het_cand(cd, fit), function() f1) })
    if (!length(opts)) break
    q <- vapply(opts, function(o) o$G - o$k * log(n), 0); b <- opts[[which.max(q)]]; fit <- b$get()
    path[[s]] <- list(label = b$label, type = b$type, k = b$k, G = b$G, bic = max(q), sumR2 = sum(fit$R2), out = after(fit)) }
  path }

# ---- one training / test split ---------------------------------------------------------------------------
one_split <- function(cs, arch, S, train, test, B, nested = TRUE, full = NULL) { outs <- S$endo; nd <- net_data(train, unlist(arch$items, use.names = FALSE)); res <- list()
  y_tr <- vapply(outs, function(t) rowMeans(as.matrix(train[, arch$items[[t]], drop = FALSE])), numeric(nrow(train)))
  res$naive <- matrix(colMeans(y_tr), nrow(test), length(outs), byrow = TRUE, dimnames = list(NULL, outs))
  pls <- fit_pls(cs$mm, cs$sm)(train); P <- lab_predict(pls, test, "DA"); res$pls <- vapply(outs, function(t) rowMeans(P[, arch$items[[t]], drop = FALSE]), numeric(nrow(test)))
  f0 <- net_fit(arch, nd); res$theory <- scale_pred(f0, test, outs)
  if (nested) { sr <- run_search(arch, nd, B = B, cores = 1, verbose = FALSE); res$search <- scale_pred(sr$final, test, outs)
    res$added <- vapply(sr$added, function(a) paste0("[", a$type, "] ", a$label), ""); res$suggested <- vapply(sr$suggested, function(a) paste0("[", a$type, "] ", a$label), "") }
  if (!is.null(full)) res$chosen <- scale_pred(net_fit(full$final$arch, nd, full$final$par), test, outs)
  fa <- net_fit(arch_all(arch), nd, f0$par); res$all_paths <- scale_pred(fa, test, outs)
  res$all_paths_pw <- scale_pred(fit_pw(arch, nd, fa), test, outs)
  up <- lapply(setNames(outs, outs), function(t) unlist(arch$items[S$blocks[S$layer < S$layer[t]]], use.names = FALSE))
  res$items_ridge  <- vapply(outs, function(t) ridge(as.matrix(train[, up[[t]]]), y_tr[, t])$predict(as.matrix(test[, up[[t]]])), numeric(nrow(test)))
  res$items_forest <- vapply(outs, function(t) predict(ranger(x = train[, up[[t]], drop = FALSE], y = y_tr[, t], num.trees = 500, num.threads = 1), test[, up[[t]], drop = FALSE])$predictions, numeric(nrow(test)))
  gp <- greedy_path(f0, nd, S, STEPS, after = function(fit) scale_pred(fit, test, outs))
  for (s in seq_along(gp)) res[[paste0("forced_", s)]] <- gp[[s]]$out
  res$forced <- vapply(gp, function(g) paste0("[", g$type, "] ", g$label), ""); res$forced_tab <- do.call(rbind, lapply(gp, function(g) data.frame(addition = paste0("[", g$type, "] ", g$label), k = g$k, gain = g$G, gain_minus_bic = g$bic, sum_R2 = g$sumR2)))
  res }

# ---- run ---------------------------------------------------------------------------------------------------
for (nm in names(cases)) { cs <- cases[[nm]]; d <- cs$data; n <- nrow(d); arch <- arch_from_net(sem_network(suppressMessages(estimate_pls(d, cs$mm, cs$sm)))); S <- theory_setup(arch); outs <- S$endo
  cat("\n\n==========================================================================================\n", cs$title, " | n = ", n, " | ", FOLDS, "-fold cross-validation x ", REPS, " | search inside every training fold with ", B, " generated data sets per test\n", sep = "")
  y <- vapply(outs, function(t) rowMeans(as.matrix(d[, arch$items[[t]], drop = FALSE])), numeric(n))
  set.seed(123); jobs <- list(); for (r in seq_len(REPS)) { fo <- sample(rep(seq_len(FOLDS), length.out = n)); for (k in seq_len(FOLDS)) jobs[[length(jobs) + 1]] <- which(fo == k) }
  t0 <- Sys.time(); full <- if (file.exists(sprintf("results/search_%s.rds", nm))) readRDS(sprintf("results/search_%s.rds", nm)) else NULL
  cv <- parallel::mclapply(seq_along(jobs), function(i) { set.seed(1000 + i); tryCatch(one_split(cs, arch, S, d[-jobs[[i]], ], d[jobs[[i]], ], B, full = full), error = function(e) conditionMessage(e)) }, mc.cores = CORES, mc.set.seed = FALSE, mc.preschedule = FALSE)
  bad <- vapply(cv, is.character, TRUE); if (any(bad)) { cat("failed splits:", sum(bad), "\n"); print(unique(unlist(cv[bad]))) }
  set.seed(99); ins <- one_split(cs, arch, S, d, d, B, nested = FALSE, full = full)         # in sample: fitted and scored on all cases
  if (!is.null(full)) ins$search <- scale_pred(full$final, d, outs)
  saveRDS(list(jobs = jobs, cv = cv, ins = ins, y = y, minutes = as.numeric(difftime(Sys.time(), t0, units = "mins"))), sprintf("results/search_cv_%s.rds", nm))
  cat(sprintf("computing time: %.1f minutes on %d cores\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), CORES))
}
