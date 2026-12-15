# Structured search: how many empty constructs does the data support, and where?
#
# The theory model is the starting network. Candidates are added one at a time. Every candidate is
# evaluated by re-estimating the WHOLE network with all weights free (net_engine.R), never at fixed scores.
# A candidate is kept only if the best gain found is larger than the best gain that the same search finds in
# data where the current network is exactly true (net_generate: a wild bootstrap of the whole network,
# with the network re-estimated, weights free, on every generated data set). Every gain is first divided by its
# own heteroskedasticity factor (het_factor below), in the observed and in every generated data set alike.
#
# Places for an empty construct, from simple to general:
#   A  between constructs  : a single missing path | a shared construct fed by upstream constructs and
#                            feeding two or more outcomes | a same-level pair of outcomes whose residuals
#                            correlate (reported; the data cannot give it a direction)
#   B  inside a block      : a second weighted sum of a block's indicators (the block feeds its outcomes
#                            through two dimensions instead of one)
#   C1 nonlinear, named    : the product or square of two predictors of an outcome
#   C2 nonlinear, general  : a tanh construct fed by the predictors of an outcome
source("net_engine.R")

theory_setup <- function(arch) { bl <- names(arch$items); layer <- setNames(rep(0, length(bl)), bl)
  repeat { new <- layer; for (t in names(arch$pred)) new[t] <- 1 + max(layer[arch$pred[[t]]]); if (identical(new, layer)) break; layer <- new }
  list(blocks = bl, endo = names(arch$pred), layer = layer, theory = arch$pred) }
node_types <- function(arch) setNames(vapply(arch$extra, function(e) e$type, ""), extra_names(arch))
# Gain of a modified network f1 over the current network f0, both fully re-estimated: the drop in the fitted
# criterion (explained variance of outcomes + squared loadings), in units of the residual variance of the outcomes
# that the modification feeds. With one new path and fixed weights this is n * (partial correlation)^2, the usual
# score statistic; with free weights it can only be larger.
gain <- function(f0, f1, to) f0$n * (f0$crit - f1$crit) / mean(f0$rss[to])

apply_cand <- function(arch, cd) {
  add_node <- function(arch, nd) { arch$extra[[length(arch$extra) + 1]] <- nd; arch }
  if (cd$type == "path") arch$pred[[cd$to]] <- c(arch$pred[[cd$to]], cd$from)
  if (cd$type == "shared") { arch <- add_node(arch, list(name = cd$node, type = "linear", src = cd$src, to = cd$to)); for (t in cd$to) arch$pred[[t]] <- c(arch$pred[[t]], cd$node) }
  if (cd$type == "undirected") arch$tied[[length(arch$tied) + 1]] <- cd$pair
  if (cd$type == "product") { if (!(cd$node %in% extra_names(arch))) arch <- add_node(arch, list(name = cd$node, type = "product", src = cd$src)); arch$pred[[cd$to]] <- c(arch$pred[[cd$to]], cd$main, cd$node) }
  if (cd$type == "tanh") { arch <- add_node(arch, list(name = cd$node, type = "tanh", src = cd$src)); arch$pred[[cd$to]] <- c(arch$pred[[cd$to]], cd$node) }
  arch }

# ---- Heteroskedasticity factor ---------------------------------------------------------------------
# Residuals of survey data are heteroskedastic: their size depends on the predictors. The chance level of a gain is
# then not its number of parameters but that number times a factor: the mean of the squared residuals with every case
# weighted by its leverage in the new directions, divided by their plain mean (the ratio of the robust "sandwich"
# variance to the usual one; 1 if the residuals are homoskedastic). The factor is computed from the null fit of the
# data set at hand, observed or generated, and every gain is divided by its own factor ("robust gain"). The test then
# no longer depends on how well the generated data reproduce the heteroskedasticity of the observed data. They cannot
# reproduce it fully: an endogenous construct is generated anew, so a residual whose size depends on that construct
# loses part of the dependence.
#   D = the new regressors that the candidate adds to the equation of outcome t (at the null fit)
# A regressor that the equation already contains is not new and is left out (for example the square of a construct
# when that square was added before): what is left of it after the equation's predictors is rounding error, and a
# factor computed from rounding error is arbitrary.
het_factor <- function(fit, t, D) { D <- as.matrix(D); E <- qr.resid(qr(cbind(1, fit$Z[, fit$arch$pred[[t]], drop = FALSE])), D)
  E <- E[, sqrt(colSums(E^2)) > 1e-6 * sqrt(colSums(D^2)), drop = FALSE]; if (!ncol(E)) return(c(f = 1, m = 0))
  qd <- qr(E); m <- qd$rank; if (m == 0) return(c(f = 1, m = 0))
  r <- fit$resid[, t]; c(f = sum(rowSums(qr.Q(qd)[, seq_len(m), drop = FALSE]^2) * r^2) / (m * mean(r^2)), m = m) }
het_pool <- function(x) if (sum(x["m", ]) > 0) sum(x["f", ] * x["m", ]) / sum(x["m", ]) else 1      # several outcomes: weighted by the number of new directions
het_cand <- function(cd, fit) { Z <- fit$Z
  switch(cd$type,
    path = het_factor(fit, cd$to, Z[, cd$from])[["f"]],
    undirected = { a <- fit$resid[, cd$pair[1]]^2; b <- fit$resid[, cd$pair[2]]^2; mean(a * b) / (mean(a) * mean(b)) },
    shared = het_pool(vapply(cd$to, function(t) het_factor(fit, t, Z[, setdiff(cd$src, fit$arch$pred[[t]]), drop = FALSE]), c(f = 0, m = 0))),
    product = het_factor(fit, cd$to, cbind(Z[, cd$main, drop = FALSE], Z[, cd$src[1]] * Z[, cd$src[2]]))[["f"]],
    # a tanh construct: the directions it can take near a linear model are the squares and products of its inputs
    # (if the equation already contains all of these, the cubes of its inputs)
    tanh = { P <- Z[, cd$src, drop = FALSE]; ij <- which(upper.tri(diag(ncol(P)), diag = TRUE), arr.ind = TRUE); h <- het_factor(fit, cd$to, P[, ij[, 1], drop = FALSE] * P[, ij[, 2], drop = FALSE])
      if (h[["m"]] == 0) h <- het_factor(fit, cd$to, P^3); h[["f"]] }) }
# a second weighted sum of block j: the new directions are the block's indicators, in every outcome that the block feeds
het_block <- function(fit, j, succ) het_pool(vapply(succ, function(t) het_factor(fit, t, fit$P$X[, fit$P$blk == match(j, fit$P$blocks), drop = FALSE]), c(f = 0, m = 0)))

# ---- Stage A: between constructs -----------------------------------------------------------------
# number of connected pieces of a table of open cells (rows = source constructs, columns = outcomes)
n_pieces <- function(open) { nr <- nrow(open); lab <- seq_len(nr + ncol(open))
  for (i in seq_len(nr)) for (j in seq_len(ncol(open))) if (open[i, j]) { a <- lab[i]; b <- lab[nr + j]; lab[lab == a | lab == b] <- min(a, b) }
  length(unique(lab)) }
cands_A <- function(arch, S) { out <- list(); lay <- S$layer
  open <- lapply(setNames(S$endo, S$endo), function(t) setdiff(S$blocks[lay < lay[t]], arch$pred[[t]]))      # upstream constructs with no path to t
  for (t in S$endo) for (i in open[[t]]) out[[length(out) + 1]] <- list(type = "path", label = paste(i, "->", t), from = i, to = t, k = 1)
  tg <- S$endo[lengths(open) > 0]; lin <- Filter(function(e) e$type == "linear", arch$extra); have <- vapply(lin, function(e) paste(sort(e$to), collapse = "+"), "")
  if (length(tg) >= 2) for (m in 2:length(tg)) for (T in combn(tg, m, simplify = FALSE)) {
    src <- S$blocks[lay < min(lay[T])]; src <- src[vapply(src, function(i) !all(vapply(T, function(t) i %in% arch$pred[[t]], TRUE)), TRUE)]
    if (!length(src)) next
    open <- matrix(vapply(T, function(t) !(src %in% arch$pred[[t]]), logical(length(src))), nrow = length(src)); nc <- colSums(open)   # open cells: source is not yet a predictor of the outcome
    k <- length(src) + length(T) - n_pieces(open)                                                               # free parameters of one construct on the open cells
    # keep it only if one construct is a real restriction (fewer parameters than the separate paths)
    if (all(nc > 0) && sum(nc) > k && !(paste(sort(T), collapse = "+") %in% have))
      out[[length(out) + 1]] <- list(type = "shared", label = paste0("{", paste(src, collapse = ", "), "} -> construct -> {", paste(T, collapse = ", "), "}"),
                                     node = paste0("H", length(lin) + 1), src = src, to = T, k = k) }
  if (length(S$endo) >= 2) for (pr in combn(S$endo, 2, simplify = FALSE))
    if (lay[pr[1]] == lay[pr[2]] && !any(vapply(arch$tied, function(x) setequal(x, pr), TRUE)))
      out[[length(out) + 1]] <- list(type = "undirected", label = paste(pr[1], "<->", pr[2]), pair = pr, k = 1)
  out }
# Starting input weights of a shared construct: rank-one least squares on the current residuals (a start only;
# the construct is then estimated jointly with all weights)
shared_start <- function(fit, src, to) { Z <- fit$Z
  rs <- lapply(to, function(t) { Q <- qr(Z[, fit$arch$pred[[t]], drop = FALSE]); list(r = qr.resid(Q, Z[, t]), S = qr.resid(Q, Z[, src, drop = FALSE])) })
  a <- svd(vapply(rs, function(x) drop(crossprod(x$S, x$r)), numeric(length(src))), nu = 1, nv = 0)$u[, 1]
  for (i in 1:25) { b <- vapply(rs, function(x) { h <- drop(x$S %*% a); sum(h * x$r) / max(sum(h * h), 1e-12) }, 0)
    A <- Reduce(`+`, Map(function(x, bb) bb^2 * crossprod(x$S), rs, b)); rhs <- Reduce(`+`, Map(function(x, bb) bb * drop(crossprod(x$S, x$r)), rs, b))
    a <- drop(solve(A + diag(1e-8 * fit$n, length(src)), rhs)) }
  a / sqrt(mean(drop(Z[, src, drop = FALSE] %*% a)^2)) }
# What the usual fixed-score statistic says about a path candidate: n * (partial correlation)^2 of the source with the
# outcome given the outcome's current predictors, with all scores held at their current values. Reported next to the
# free-weight gain; never used for a decision.
fixed_gain <- function(cd, fit) { if (cd$type != "path") return(NA_real_)
  Q <- qr(fit$Z[, fit$arch$pred[[cd$to]], drop = FALSE]); fit$n * cor(qr.resid(Q, fit$Z[, cd$to]), qr.resid(Q, fit$Z[, cd$from]))^2 }
eval_A <- function(cands, fit, data, keep = TRUE) { n <- fit$n
  res <- lapply(cands, function(cd) {
    if (cd$type == "undirected") { r <- cor(fit$resid[, cd$pair[1]], fit$resid[, cd$pair[2]]); return(list(G = n * r^2)) }
    a1 <- apply_cand(fit$arch, cd)
    st <- if (cd$type == "path") fit$par else c(fit$par, setNames(list(shared_start(fit, cd$src, cd$to)), cd$node))
    f1 <- net_fit(a1, data, st, light = !keep)
    list(G = gain(fit, f1, cd$to), crit = f1$crit, fit = if (keep) f1) })
  G <- vapply(res, function(x) x$G, 0); het <- vapply(cands, het_cand, 0, fit = fit)
  list(G = G, het = het, R = G / het, crit = vapply(res, function(x) if (is.null(x$crit)) NA_real_ else x$crit, 0), fits = lapply(res, function(x) x$fit)) }   # R = robust gain
# Candidates that are the same model are merged into one (same fitted criterion and same residuals; "fits" are the full
# fits). This happens for single paths into a table of effects that a shared construct already covers: with two
# sources and two outcomes each of the four paths makes the table unrestricted. Returns, for every model, the index of
# the first model it is equal to.
same_model <- function(crit, fits, tol = 1e-6) vapply(seq_along(crit), function(i) { if (is.na(crit[i])) return(i)
  which(vapply(seq_len(i), function(j) !is.na(crit[j]) && abs(crit[j] - crit[i]) < tol && max(abs(fits[[j]]$resid - fits[[i]]$resid)) < 1e-3, TRUE))[1] }, 1L)

# ---- Stage B: a second dimension inside a block --------------------------------------------------
# M1: the block feeds its outcomes through ONE free weighted sum of its items (not tied to representing the items)
# M2: through TWO. The test is M2 against M1, so a block whose predictive weights merely differ from its
# representative weights is not counted as having a second dimension.
block_models <- function(arch, j, succ) { n1 <- paste0(j, ".1"); n2 <- paste0(j, ".2")
  a1 <- arch; a1$extra[[length(a1$extra) + 1]] <- list(name = n1, type = "items", block = j)
  for (t in succ) a1$pred[[t]] <- replace(a1$pred[[t]], a1$pred[[t]] == j, n1)
  a2 <- a1; a2$extra[[length(a2$extra) + 1]] <- list(name = n2, type = "items", block = j)
  for (t in succ) a2$pred[[t]] <- c(a2$pred[[t]], n2)
  list(a1 = a1, a2 = a2, n1 = n1, n2 = n2) }
# starting weights of a second weighted sum of block j: the direction of its items that the residuals of its outcomes
# still relate to most (this start reached the best solution in every check, search_check.R)
second_start <- function(f1, j, succ) svd(crossprod(f1$P$X[, f1$P$blk == match(j, f1$P$blocks), drop = FALSE], f1$resid[, succ, drop = FALSE]), nu = 1, nv = 0)$u[, 1]
fit_block <- function(bm, j, succ, data, par0, f1 = NULL, light = FALSE) {
  if (is.null(f1)) f1 <- net_fit(bm$a1, data, c(par0, setNames(list(par0[[j]]), bm$n1)))
  f2 <- net_fit(bm$a2, data, c(f1$par, setNames(list(second_start(f1, j, succ)), bm$n2)), light = light)
  list(f1 = f1, f2 = f2, G = gain(f1, f2, succ)) }

# ---- Stage C: nonlinear ---------------------------------------------------------------------------
linear_preds <- function(arch, t) { ty <- node_types(arch); pr <- arch$pred[[t]]; pr[!(pr %in% names(ty)[ty %in% c("product", "tanh")])] }
# Default: products and squares of the outcome's own predictors (one parameter each).
# S given (the wider variant): products and squares of ANY constructs upstream of the outcome; a construct that is not
# yet a predictor of the outcome enters with its main effect, so such a candidate has 2 or 3 parameters.
cands_C1 <- function(arch, S = NULL) { out <- list()
  for (t in names(arch$pred)) { pr <- linear_preds(arch, t); if (!is.null(S)) pr <- union(pr, S$blocks[S$layer < S$layer[t]])
    for (a in seq_along(pr)) for (b in a:length(pr)) { nm <- paste0(pr[a], "*", pr[b]); main <- setdiff(unique(pr[c(a, b)]), arch$pred[[t]])
      if (!(nm %in% arch$pred[[t]])) out[[length(out) + 1]] <- list(type = "product", label = paste0(nm, " -> ", t, if (length(main)) paste0(" (with ", paste(main, collapse = ", "), " -> ", t, ")")),
                                                                    node = nm, src = pr[c(a, b)], to = t, main = main, k = 1 + length(main)) } }
  out }
# cheap ranking of the product candidates at fixed scores (used, after division by the heteroskedasticity factor, only
# to choose which ones are re-estimated in full and as each candidate's chance-level scale): n * share of the outcome's
# residual variance explained by the added terms
score_C1 <- function(cands, fit) { Z <- fit$Z; qrs <- lapply(setNames(names(fit$arch$pred), names(fit$arch$pred)), function(t) qr(cbind(1, Z[, fit$arch$pred[[t]], drop = FALSE])))
  vapply(cands, function(cd) { M <- qr.resid(qrs[[cd$to]], cbind(Z[, cd$main, drop = FALSE], Z[, cd$src[1]] * Z[, cd$src[2]])); r <- fit$resid[, cd$to]
    fit$n * (1 - sum(qr.resid(qr(M), r)^2) / max(sum(r * r), 1e-12)) }, 0) }
eval_C1 <- function(cands, fit, data, top = 8, keep = TRUE) { het <- vapply(cands, het_cand, 0, fit = fit); sc <- score_C1(cands, fit) / het      # robust fixed-score gains
  k <- vapply(cands, function(x) x$k, 0); pick <- order(-(sc - k * log(fit$n)))[seq_len(min(top, length(cands)))]
  G <- rep(NA_real_, length(cands)); G[pick] <- vapply(cands[pick], function(cd) gain(fit, net_fit(apply_cand(fit$arch, cd), data, fit$par, light = TRUE), cd$to), 0)
  list(score = sc, G = G, het = het, R = G / het) }
cands_C2 <- function(arch) { out <- list()
  for (t in names(arch$pred)) { nm <- paste0("N.", t); pr <- linear_preds(arch, t)
    if (!(nm %in% arch$pred[[t]])) out[[length(out) + 1]] <- list(type = "tanh", label = paste0("tanh construct {", paste(pr, collapse = ", "), "} -> ", t), node = nm, src = pr, to = t, k = length(pr) + 2) }
  out }
# The loss of a network with a tanh construct has several local optima. The fit starts from two informed points and
# keeps the better end point; extra > 0 adds that many random starts (bias N(0, 1), input weights N(0, 0.7^2)). The
# test stays valid with any number of starts, because the generated data sets are fitted in exactly the same way.
fit_C2 <- function(cd, fit, data, light = FALSE, extra = 0) { b <- fit$beta[[cd$to]][cd$src]; Z <- fit$Z[, cd$src, drop = FALSE]; r <- fit$resid[, cd$to]
  d1 <- b / sqrt(sum(b^2)); ev <- eigen(crossprod(Z * r, Z) / fit$n, symmetric = TRUE); d2 <- ev$vectors[, which.max(abs(ev$values))]   # fitted direction; main curvature direction of the residual
  starts <- list(c(fit$par, setNames(list(c(1, 0.5 * d1)), cd$node)), c(fit$par, setNames(list(c(1, 0.5 * d2)), cd$node)))
  for (i in seq_len(extra)) starts[[length(starts) + 1]] <- c(fit$par, setNames(list(c(rnorm(1), rnorm(length(cd$src), sd = 0.7))), cd$node))
  net_fit_best(apply_cand(fit$arch, cd), data, starts, light = light) }

# ---- Calibration: the same statistic in data where the current network is exactly true -----------
# draw() returns the robust gains of all candidates in one generated data set. Every stage gets ONE search-adjusted
# p-value for its best candidate: the largest statistic over the candidates, ranked among the largest statistics of the
# generated data sets. The chance level of a robust gain still differs between candidates (a shared construct or a
# tanh construct is not a regular k-parameter addition, and free weights add a little); each candidate is therefore
# measured against its own chance distribution, estimated from the other data sets (observed and generated treated
# alike, which keeps the p-value valid). Two statistics:
#   "bic" (stages A, C1: candidates can contain one another, e.g. a shared construct contains single paths)
#         gain / own chance level, put on the scale of the number of parameters k, minus a BIC penalty k * log(n)
#   "z"   (stages B, C2: candidates are separate places with very different numbers of parameters)
#         cube root of the gain, standardized by its own chance mean and standard deviation. The cube root makes
#         chi-square-like gains nearly symmetric whatever k is, so every candidate has about the same chance of
#         being the largest when nothing is there.
# The Monte Carlo loop stops early once the result is clearly not significant. A generated data set on which a fit
# fails is counted as one that beats the observed data (the cautious choice).
# The floors (0.2 * k for a chance level, 0.1 for a standard deviation; regular values are about k and 0.3 to 0.5) only
# matter for a degenerate candidate whose gain is zero in every data set: without them it would be a ratio of rounding
# errors and could come out as "best".
corrected <- function(Gall, k, n, scale = Gall) { m <- nrow(Gall)
  mu <- (rep(colSums(scale), each = m) - scale) / (m - 1)                  # leave-one-out chance level of every candidate
  Gt <- Gall * rep(k, each = m) / pmax(mu, rep(0.2 * k, each = m))
  list(chance = colMeans(scale[-1, , drop = FALSE]), corrected = Gt[1, ], Q = Gt - rep(k * log(n), each = m)) }
standardized <- function(Gall) { m <- nrow(Gall); T <- pmax(Gall, 0)^(1 / 3); mu <- (rep(colSums(T), each = m) - T) / (m - 1)
  v <- ((rep(colSums(T^2), each = m) - T^2) - (m - 1) * mu^2) / (m - 2)    # leave-one-out variance
  list(chance = colMeans(Gall[-1, , drop = FALSE]), corrected = ((T - mu) / sqrt(pmax(v, 0.01)))[1, ], Q = (T - mu) / sqrt(pmax(v, 0.01))) }
calibrate <- function(obs, draw, B = 199, h = 20, cores = 1, stat = c("bic", "z"), k = NULL, n = NULL, obs_scale = NULL, min_draws = 40) {
  stat <- match.arg(stat); nc <- length(obs); has_scale <- !is.null(obs_scale); width <- if (has_scale) 2 * nc else nc
  check <- if (has_scale) nc + seq_len(nc) else seq_len(nc)                 # columns that must be complete in a usable draw
  null <- NULL; chunk <- 8
  # Every generated data set gets its own seed, all drawn here, plus one seed to continue from afterwards. The result is
  # then the same for any number of cores. (Left to itself, mclapply hands the same random-number streams to its workers
  # in every call, so with cores > 1 each chunk would repeat the previous one.)
  seeds <- sample.int(.Machine$integer.max, B + 1)
  eval_stat <- function(null) { ok <- stats::complete.cases(null[, check, drop = FALSE]); failed <- sum(!ok); null <- null[ok, , drop = FALSE]
    Gall <- rbind(obs, null[, seq_len(nc), drop = FALSE])
    cr <- if (stat == "bic") corrected(Gall, k, n, if (has_scale) rbind(obs_scale, null[, check, drop = FALSE]) else Gall) else standardized(Gall)
    T <- apply(cr$Q, 1, max, na.rm = TRUE); ex <- sum(T[-1] >= T[1]) + failed
    list(ex = ex, B = nrow(null) + failed, failed = failed, cr = cr, each = (1 + failed + colSums(null[, seq_len(nc), drop = FALSE] >= rep(obs, each = nrow(null)))) / (1 + failed + nrow(null))) }
  repeat { m <- min(chunk, B - NROW(null))
    new <- parallel::mclapply(seeds[NROW(null) + seq_len(m)], function(sd) { set.seed(sd); n0 <- net_count$n; v <- tryCatch(draw(), error = function(e) rep(NA_real_, width))
      d <- net_count$n - n0; net_count$n <- n0; c(v, d) }, mc.cores = cores, mc.set.seed = FALSE)            # last entry: fits of this draw that did not converge
    null <- rbind(null, do.call(rbind, new)); st <- eval_stat(null)
    if (nrow(null) >= B || (nrow(null) >= min_draws && st$ex >= h)) break }
  set.seed(seeds[B + 1])
  list(p = (1 + st$ex) / (1 + st$B), draws = st$B, failed = st$failed, nonconv = sum(null[, width + 1]), best = which.max(st$cr$Q[1, ]), chance = st$cr$chance, corrected = st$cr$corrected, Q = st$cr$Q[1, ],
       p_each = st$each)                                                    # p_each: every candidate on its own, not adjusted for the search (information only)
}

# ---- The search ------------------------------------------------------------------------------------
# alpha is the error rate for the WHOLE search: if the starting model is true, the probability that anything at all is
# added is at most alpha. The search has four stages, each with one search-adjusted test per step, so every stage is
# run at level = alpha / 4. A best candidate that passes at alpha within its own stage but not at that level is listed
# as "suggestive" and is not added. (level = alpha gives the lenient stage-by-stage rule.)
# A test stops early once h generated data sets beat the observed one (and at least min_draws were generated). The
# default h is the smallest number for which the p-value is then above alpha whatever the remaining data sets would
# show, so stopping early does not turn a non-result into a result ("added" or "suggestive only").
# tanh_starts = number of random starts that every fit of a tanh construct gets on top of its two informed starts (see fit_C2).
run_search <- function(arch0, data, B = 199, h = NULL, cores = 1, alpha = 0.05, level = alpha / 4, stages = c("A", "B", "C1", "C2"), top = 8, max_steps = 8, verbose = TRUE,
                       products = c("predictors", "upstream"), min_draws = 40, tanh_starts = 0) {
  products <- match.arg(products); if (is.null(h)) h <- ceiling(alpha * (B + 1)); calib <- function(...) calibrate(..., min_draws = min_draws)
  if (1 / (B + 1) > level + 1e-9) warning(sprintf("With B = %d generated data sets the smallest possible p-value is %.4f, above the level %.4f of a stage: nothing can be added. Use B >= %d.",
                                                  B, 1 / (B + 1), level, ceiling(1 / level) - 1))
  say <- function(...) if (verbose) cat(...)
  t_start <- Sys.time(); refits <- 1; failed <- 0; nonconv <- 0; net_count$n <- 0L
  data <- net_data(data, unlist(arch0$items, use.names = FALSE)); S <- theory_setup(arch0); fit <- net_fit(arch0, data); theory <- fit; n <- fit$n; log <- list(); added <- list(); suggested <- list()
  feeds <- function(arch, j) names(arch$pred)[vapply(arch$pred, function(pr) j %in% pr, TRUE)]
  # One line of the log per test. cd = the best candidate, G = its gain, het = its heteroskedasticity factor,
  # fits = number of times the whole network was re-estimated with all weights free for this test (observed and generated data)
  note <- function(stage, step, tab, cal, cd, G, het, fits) { refits <<- refits + fits; failed <<- failed + cal$failed; nonconv <<- nonconv + cal$nonconv
    keep <- cal$p <= level + 1e-9                                           # the tolerance makes 1/80 pass at level 0.05/4 whatever the rounding
    log[[length(log) + 1]] <<- list(stage = stage, step = step, table = tab, p = cal$p, best = cd$label, decision = if (keep) paste("added", cd$label) else if (cal$p <= alpha) paste("suggestive only:", cd$label) else "nothing added",
                                    draws = cal$draws, failed = cal$failed, refits = fits)
    if (!keep && cal$p <= alpha) suggested[[length(suggested) + 1]] <<- c(cd, list(stage = stage, G = G, het = het, p = cal$p))
    say(sprintf("  %s step %d: best = %s (gain %.1f, heteroskedasticity factor %.2f), search-adjusted p = %.3f [%d draws%s] -> %s\n", stage, step, cd$label, G, het, cal$p, cal$draws,
                if (cal$failed > 0) sprintf(", %d of them failed", cal$failed) else "", if (keep) "ADDED" else if (cal$p <= alpha) "suggestive only, stop" else "stop"))
    keep }
  record <- function(cd, before, after, G, het, p, stage) { added[[length(added) + 1]] <<- c(cd, list(stage = stage, G = G, het = het, p = p, R2_before = before$R2, R2_after = after$R2,
      moved = min(diag(cor(before$Z[, S$blocks], after$Z[, S$blocks]))))) }
  # A: between constructs
  if ("A" %in% stages) for (step in seq_len(max_steps)) { cands <- cands_A(fit$arch, S); if (!length(cands)) break
    ev <- eval_A(cands, fit, data); grp <- same_model(c(fit$crit, ev$crit), c(list(fit), ev$fits))[-1] - 1L     # 0 = the candidate does not change the current model
    dup <- grp > 0 & grp != seq_along(grp)
    for (g in unique(grp[dup])) cands[[g]]$label <- paste0(cands[[g]]$label, " (the same model as ", paste(vapply(cands[dup & grp == g], function(x) x$label, ""), collapse = ", "), ")")
    if (any(dup | grp == 0)) { keepc <- !(dup | grp == 0); cands <- cands[keepc]; ev <- lapply(ev, function(x) x[keepc]); if (!length(cands)) break }
    k <- vapply(cands, function(x) x$k, 0)
    cal <- calib(ev$R, function() { db <- net_generate(fit); fb <- net_fit(fit$arch, db, fit$par); eval_A(cands, fb, db, FALSE)$R }, B, h, cores, "bic", k = k, n = n)
    best <- cal$best; nf <- sum(vapply(cands, function(x) x$type != "undirected", TRUE))
    tab <- data.frame(candidate = vapply(cands, function(x) x$label, ""), type = vapply(cands, function(x) x$type, ""), k = k, gain = round(ev$G, 2),
                      gain_fixed_scores = round(vapply(cands, fixed_gain, 0, fit = fit), 2), het_factor = round(ev$het, 2), robust_gain = round(ev$R, 2), chance_level = round(cal$chance, 2),
                      corrected_gain = round(cal$corrected, 2), minus_penalty = round(cal$Q, 2), p_alone = round(cal$p_each, 3))
    if (!note("A", step, tab[order(-tab$minus_penalty), ], cal, cands[[best]], ev$G[best], ev$het[best], nf + cal$draws * (nf + 1))) break
    new <- if (cands[[best]]$type == "undirected") { f <- fit; f$arch <- apply_cand(fit$arch, cands[[best]]); f$P$arch <- f$arch; f } else ev$fits[[best]]
    record(cands[[best]], fit, new, ev$G[best], ev$het[best], cal$p, "A"); fit <- new }
  # B: a second dimension inside a block. Null model of the test: every eligible block feeds its outcomes through ONE
  # free weighted sum of its own (all of them at once), so the generated data have exactly one dimension per block.
  if ("B" %in% stages) for (step in seq_len(max_steps)) {
    el <- Filter(function(j) length(fit$arch$items[[j]]) >= 2 && length(feeds(fit$arch, j)) >= 2, S$blocks); if (!length(el)) break
    succ <- lapply(setNames(el, el), function(j) feeds(fit$arch, j)); a1 <- fit$arch; st <- fit$par
    for (j in el) { a1 <- block_models(a1, j, succ[[j]])$a1; st[[paste0(j, ".1")]] <- fit$par[[j]] }
    f1 <- net_fit(a1, data, st)
    second <- function(f1, d) vapply(el, function(j) { n2 <- paste0(j, ".2"); a2 <- a1; a2$extra[[length(a2$extra) + 1]] <- list(name = n2, type = "items", block = j)
        for (t in succ[[j]]) a2$pred[[t]] <- c(a2$pred[[t]], n2)
        gain(f1, net_fit(a2, d, c(f1$par, setNames(list(second_start(f1, j, succ[[j]])), n2)), light = TRUE), succ[[j]]) }, 0)
    hets <- function(f1) vapply(el, function(j) het_block(f1, j, succ[[j]]), 0)
    G <- second(f1, data); het <- hets(f1); k <- vapply(el, function(j) length(fit$arch$items[[j]]) + length(succ[[j]]) - 3, 0)
    cal <- calib(G / het, function() { db <- net_generate(f1); fb <- net_fit(a1, db, f1$par); second(fb, db) / hets(fb) }, B, h, cores, "z")
    best <- cal$best; j <- el[best]; cd <- list(type = "second dimension", label = paste0("second dimension of ", j, " -> {", paste(succ[[j]], collapse = ", "), "}"), block = j, to = succ[[j]], k = k[best])
    tab <- data.frame(block = el, feeds = vapply(succ, paste, "", collapse = ", "), k = k, gain_second_dimension = round(G, 2), het_factor = round(het, 2), robust_gain = round(G / het, 2), chance_level = round(cal$chance, 2),
                      standardized = round(cal$Q, 2), p_alone = round(cal$p_each, 3), row.names = NULL)
    if (!note("B", step, tab[order(-tab$standardized), ], cal, cd, G[best], het[best], 1 + length(el) + cal$draws * (1 + length(el)))) break
    # The test is "one dimension per block is enough" against "block j needs two", with every block free to choose its one
    # dimension. The model carried forward stays as close to the theory as possible: only block j gets its two weighted sums.
    o <- fit_block(block_models(fit$arch, j, succ[[j]]), j, succ[[j]], data, fit$par)
    record(cd, fit, o$f2, G[best], het[best], cal$p, "B"); added[[length(added)]]$profile <- second_dimension_profile(o$f2, j); fit <- o$f2 }
  # C1: products and squares
  if ("C1" %in% stages) for (step in seq_len(max_steps)) { cands <- cands_C1(fit$arch, if (products == "upstream") S); if (!length(cands)) break
    ev <- eval_C1(cands, fit, data, top); k <- vapply(cands, function(x) x$k, 0)
    # with one parameter per candidate the penalty is the same for all and drops out; in the wider variant it is k * log(n) as in stage A
    cal <- calib(ev$R, function() { db <- net_generate(fit); fb <- net_fit(fit$arch, db, fit$par); e <- eval_C1(cands, fb, db, top, FALSE); c(e$R, e$score) }, B, h, cores, "bic", k = k, n = if (all(k == 1)) 1 else n, obs_scale = ev$score)
    best <- cal$best; nt <- min(top, length(cands))
    tab <- data.frame(candidate = vapply(cands, function(x) x$label, ""), k = k, gain = round(ev$G, 2), het_factor = round(ev$het, 2), robust_gain = round(ev$R, 2), chance_level = round(cal$chance, 2),
                      corrected_gain = round(cal$corrected, 2), minus_penalty = round(cal$Q, 2))
    if (!note("C1", step, tab[order(-tab$minus_penalty), ], cal, cands[[best]], ev$G[best], ev$het[best], nt + cal$draws * (nt + 1))) break
    f1 <- net_fit(apply_cand(fit$arch, cands[[best]]), data, fit$par); record(cands[[best]], fit, f1, ev$G[best], ev$het[best], cal$p, "C1"); fit <- f1 }
  # C2: a tanh construct
  if ("C2" %in% stages) for (step in seq_len(max_steps)) { cands <- cands_C2(fit$arch); if (!length(cands)) break
    fits <- lapply(cands, fit_C2, fit = fit, data = data, extra = tanh_starts); G <- mapply(function(f1, cd) gain(fit, f1, cd$to), fits, cands); het <- vapply(cands, het_cand, 0, fit = fit)
    cal <- calib(G / het, function() { db <- net_generate(fit); fb <- net_fit(fit$arch, db, fit$par); vapply(cands, function(cd) gain(fb, fit_C2(cd, fb, db, light = TRUE, extra = tanh_starts), cd$to) / het_cand(cd, fb), 0) }, B, h, cores, "z")
    best <- cal$best
    tab <- data.frame(candidate = vapply(cands, function(x) x$label, ""), k = vapply(cands, function(x) x$k, 0), gain = round(G, 2), het_factor = round(het, 2), robust_gain = round(G / het, 2), chance_level = round(cal$chance, 2),
                      standardized = round(cal$Q, 2), p_alone = round(cal$p_each, 3))
    ns <- (2 + tanh_starts) * length(cands)                                 # fits of a tanh candidate per data set
    if (!note("C2", step, tab[order(-tab$standardized), ], cal, cands[[best]], G[best], het[best], ns + cal$draws * (ns + 1))) break
    record(cands[[best]], fit, fits[[best]], G[best], het[best], cal$p, "C2"); fit <- fits[[best]] }
  list(setup = S, theory = theory, final = fit, added = added, suggested = suggested, log = log, n = n, refits = refits, failed = failed, nonconv = nonconv + net_count$n,
       seconds = as.numeric(difftime(Sys.time(), t_start, units = "secs")), B = B, alpha = alpha, level = level, products = products, tanh_starts = tanh_starts)
}

# ---- Could an added path come from a poorly measured mediator? ----------------------------------------
# If the truth is source -> mediator -> target with no direct path, but the mediator is measured with a reliability
# below 1, a composite model still shows a direct path. The check asks how unreliable the mediator would have to be.
# In the correlation matrix of the target's predictors the mediator's variance is replaced by rho (its true-score
# variance; its covariances stay), and rho is solved for the value at which the coefficient of the added path is zero:
# the "vanishing reliability". With one mediator that is the target's only other predictor this is
#   r(source, mediator) * r(mediator, target) / r(source, target);
# with more predictors it is the general solution (the numerator of the coefficient is linear in rho).
# Mediators = the target's predictors that lie downstream of the source. Per path the check returns
#   vanishing       for every mediator on its own (the other predictors taken as measured without error)
#   common          the reliability at which the path vanishes if ALL its mediators are equally unreliable
#   coef            the coefficient of the path at the theory model's scores
#   coef_corrected  the coefficient that remains when every mediator is corrected at its own reliability (the argument
#                   "reliability", a matrix with a column rhoA as in summary(pls)$reliability; default: the standardized
#                   Cronbach's alpha of its indicators)
# NA = no possible reliability makes the path vanish (the corrected matrix would not be a correlation matrix).
# Reading: a vanishing reliability far below any plausible reliability of the mediator means that measurement error
# cannot be the explanation. One near or above the mediator's reliability means that the path may be an artefact of
# measurement error (or may be real: the check clears, it does not convict). Only the mediators are corrected; source
# and target are taken as measured.
mediator_check <- function(res, reliability = NULL) { th <- res$theory; S <- res$setup; R <- cor(th$Z[, S$blocks]); pred <- lapply(S$theory, intersect, S$blocks); out <- list()
  alpha_of <- function(m) { X <- th$P$X[, th$P$blk == match(m, S$blocks), drop = FALSE]; K <- ncol(X); if (K > 1) K / (K - 1) * (1 - K / sum(cor(X))) else NA_real_ }
  downstream <- function(s) { d <- character(0); repeat { new <- names(pred)[vapply(pred, function(p) any(c(s, d) %in% p), TRUE)]; if (setequal(new, d)) return(d); d <- new } }
  is_path <- function(a) a$type == "path" && !is.null(a$from)
  todo <- c(lapply(Filter(is_path, res$added), function(a) c(a, status = "added")), lapply(Filter(is_path, res$suggested), function(a) c(a, status = "suggestive only")))
  for (a in todo) { P <- c(pred[[a$to]], a$from); med <- intersect(pred[[a$to]], downstream(a$from)); s <- length(P)     # P = predictors of the target, the source last
    if (a$status == "added") pred[[a$to]] <- P
    if (!length(med)) next
    Cm <- function(rho, which) { C <- R[P, P, drop = FALSE]; diag(C)[match(which, P)] <- rho; C }
    num <- function(rho, which) { C <- Cm(rho, which); C[, s] <- R[P, a$to]; det(C) }                                # numerator of the path coefficient (Cramer's rule)
    ok <- function(rho, which) min(eigen(Cm(rho, which), symmetric = TRUE, only.values = TRUE)$values) > 1e-8        # is the corrected matrix a possible correlation structure?
    coef_at <- function(rho, which) if (ok(rho, which)) solve(Cm(rho, which), R[P, a$to])[s] else NA_real_
    single <- vapply(med, function(m) { v <- num(0, m) / (num(0, m) - num(1, m)); if (is.finite(v) && v > 0 && v <= 1 && ok(v, m)) v else NA_real_ }, 0)
    common <- if (length(med) == 1) single[[1]] else { g <- seq(1, 0.01, by = -0.005); g <- g[cumprod(vapply(g, ok, TRUE, which = med)) == 1]; f <- vapply(g, num, 0, which = med)
      i <- which(f[-1] * f[1] <= 0)[1]; if (is.na(i)) NA_real_ else stats::uniroot(num, c(g[i + 1], g[i]), which = med, tol = 1e-9)$root }
    al <- vapply(med, alpha_of, 0); rel <- if (is.null(reliability)) al else reliability[med, "rhoA"]
    out[[length(out) + 1]] <- data.frame(path = a$label, status = a$status, mediator = med, vanishing = single, alpha = al, common = common, coef = coef_at(1, med),
                                         coef_corrected = if (anyNA(rel)) NA_real_ else coef_at(rel, med), row.names = NULL) }
  do.call(rbind, out) }

# ---- What does a second dimension inside a block mean? -------------------------------------------------
# The two weighted sums of a block span a plane; the individual sums are only one of many equivalent bases of it and
# should not be interpreted one by one. What IS identified: for every outcome that the block feeds, the one weighted
# sum of the block's indicators that the outcome's equation uses (coefficient of sum 1 times its weights + coefficient
# of sum 2 times its weights). With one dimension these outcome-specific sums are the same variable for every outcome
# (the "proportionality constraint" of a composite); with two they differ. Returned: the outcome-specific weights
# (scaled so that each sum has variance 1), their size (the standardized coefficient of that sum in the outcome's
# equation) and the correlations between the sums.
second_dimension_profile <- function(fit, j) { n1 <- paste0(j, ".1"); n2 <- paste0(j, ".2"); it <- fit$arch$items[[j]]; X <- fit$P$X[, match(it, fit$P$items), drop = FALSE]
  outs <- names(fit$beta)[vapply(fit$beta, function(b) all(c(n1, n2) %in% names(b)), TRUE)]
  E <- vapply(outs, function(t) fit$par[[n1]] * fit$beta[[t]][[n1]] + fit$par[[n2]] * fit$beta[[t]][[n2]], numeric(length(it))); rownames(E) <- it
  size <- sqrt(colMeans((X %*% E)^2)); list(weights = E / rep(size, each = length(it)), size = size, cor = cor(X %*% E)) }

# ---- Plain-language report of a search --------------------------------------------------------------
report_search <- function(res, reliability = NULL, tables = TRUE) { th <- res$theory; fi <- res$final; S <- res$setup
  if (tables) for (l in res$log) { cat(sprintf("\n-- stage %s, step %d: %s (search-adjusted p = %.3f, %d generated data sets)\n", l$stage, l$step, l$decision, l$p, l$draws))
    print(utils::head(l$table, 12), row.names = FALSE) }
  if (!is.null(res$refits)) cat(sprintf("\nThe whole network was re-estimated with all weights free %d times (%.0f s of computing in total).%s%s\n", res$refits, res$seconds,
                                        if (isTRUE(res$failed > 0)) sprintf(" %d generated data sets could not be fitted and were counted against the candidates.", res$failed) else "",
                                        if (!is.null(res$nonconv)) sprintf(" %d of these estimations stopped at the iteration limit instead of converging.", res$nonconv) else ""))
  cat("Columns: gain = n x drop of the criterion in units of the outcomes' residual variance, all weights re-estimated | het_factor = how much heteroskedastic residuals inflate such a gain\n",
      "        by chance in this data set (1 = not at all) | robust_gain = gain / het_factor | chance_level = mean robust gain of the same candidate in the generated data sets\n", sep = "")
  cat(sprintf("\nDecision rule: every stage is tested at p <= %.4f, so that the whole search adds anything to a true model in at most %.0f%% of data sets.\n", res$level, 100 * res$alpha))
  cat("\nWhat was added (in the order found):\n")
  if (!length(res$added)) cat("  nothing: no place for an additional path or construct passed the search-adjusted test\n")
  for (i in seq_along(res$added)) { a <- res$added[[i]]; ch <- a$R2_after - a$R2_before; ch <- ch[abs(ch) > 0.0005]
    cat(sprintf("  %d. [%s] %s | gain %.1f (robust %.1f), search-adjusted p = %.3f | R2 change: %s | smallest correlation of a construct's scores before/after = %.4f\n", i, a$type, a$label, a$G, a$G / a$het, a$p,
                paste0(names(ch), " ", sprintf("%+.3f", ch), collapse = ", "), a$moved)) }
  cat(sprintf("\nSuggestive only (best candidate of a stage with p <= %.2f within that stage, but not at the level of the whole search; NOT added):\n", res$alpha))
  if (!length(res$suggested)) cat("  none\n")
  for (a in res$suggested) cat(sprintf("  [%s] %s | gain %.1f (robust %.1f), p = %.3f within stage %s\n", a$type, a$label, a$G, a$G / a$het, a$p, a$stage))
  cat("\nR2 of every outcome construct, theory model -> final model (all weights re-estimated):\n")
  print(round(rbind(theory = th$R2, final = fi$R2, change = fi$R2 - th$R2), 3))
  cat(sprintf("Sum of R2 over outcomes: %.3f -> %.3f. Share of the final explained variance that the theory's own structure already delivered: %.1f%%\n", sum(th$R2), sum(fi$R2), 100 * sum(th$R2) / sum(fi$R2)))
  cat("Smallest correlation between a construct's scores in the theory model and in the final model:", round(min(diag(cor(th$Z[, S$blocks], fi$Z[, S$blocks]))), 4), "\n")
  cat("\nCoefficients of the final model (rows = predictors, columns = outcomes):\n")
  pr <- unique(unlist(lapply(fi$beta, names))); M <- matrix(vapply(fi$beta, function(b) unname(b[pr]), numeric(length(pr))), nrow = length(pr), dimnames = list(pr, names(fi$beta))); print(round(M, 3), na.print = "")
  for (e in fi$arch$extra) if (e$type %in% c("linear", "tanh")) cat("input weights of", e$name, "(", paste(if (e$type == "tanh") c("bias", e$src) else e$src, collapse = ", "), "):", round(fi$par[[e$name]], 3), "\n")
  for (a in Filter(function(a) a$type == "second dimension", res$added)) { sp <- if (is.null(a$profile)) second_dimension_profile(fi, a$block) else a$profile      # as estimated right after this addition
    cat("\nSecond dimension of", a$block, "\n  What was tested: one weighted sum per block is enough (every block free to choose its own) against two for this block.\n",
        " What was added: two weighted sums for this block only; the other blocks keep the single weighted sum of the theory model.\n",
        " The weighted sum of its indicators that each outcome's equation uses (weights scaled so that the sum has variance 1):\n"); print(round(sp$weights, 2))
    cat("standardized coefficient of that sum in the outcome's equation:", paste(names(sp$size), round(sp$size, 3), collapse = " | "), "\n")
    cat("correlations between these outcome-specific sums (all 1 if the block acted through one dimension):\n"); print(round(sp$cor, 2)) }
  mc <- mediator_check(res, reliability)
  if (!is.null(mc)) { cat("\nCould a path be produced by a poorly measured mediator? Under full mediation the path vanishes if the mediator's reliability is as low as\nthe 'vanishing reliability' below. Compare it with the mediator's reliability (far below it: measurement error cannot explain the path):\n")
    for (p in unique(mc$path)) { m <- mc[mc$path == p, ]; cat(sprintf("  %s [%s]: coefficient %.3f at the theory model's scores\n", p, m$status[1], m$coef[1]))
      for (i in seq_len(nrow(m))) cat(sprintf("     via %s: %s | reliability of %s: alpha %.3f%s\n", m$mediator[i],
                                               if (is.na(m$vanishing[i])) "no possible reliability of this mediator alone makes the path vanish" else sprintf("vanishing reliability %.3f", m$vanishing[i]), m$mediator[i],
                                               if (is.null(reliability)) m$alpha[i] else reliability[m$mediator[i], "alpha"], if (is.null(reliability)) " (standardized)" else sprintf(", rhoA %.3f", reliability[m$mediator[i], "rhoA"])))
      if (nrow(m) > 1) cat("     all", nrow(m), "mediators equally unreliable:", if (is.na(m$common[1])) "no possible common reliability makes the path vanish\n" else sprintf("the path vanishes at a common reliability of %.3f\n", m$common[1]))
      cat(sprintf("     coefficient that remains when %s corrected for unreliability at %s: %s\n", if (nrow(m) > 1) "the mediators are" else "the mediator is", if (is.null(reliability)) "alpha" else "rhoA",
                  if (is.na(m$coef_corrected[1])) "not defined (the corrected correlations are not possible ones)" else sprintf("%.3f", m$coef_corrected[1]))) } }
  invisible(NULL) }
