# Does the search find the right number of empty constructs in the right places, and how often does it add
# something that is not there? Known populations, five constructs with four indicators each.
#   theory model:  C1 -> C2, C1 -> C3, C2 -> C3, C3 -> C4, C3 -> C5
# Scenarios (what the population contains beyond the theory model):
#   null         nothing: the theory is exactly true
#   path         one missing path                 C1 -> C4 (0.25)
#   shared       one unmeasured construct         fed by C1 and C2, feeding C4 and C5 (four cells of 0.17, rank one)
#   undirected   C4 and C5 share an unmeasured cause that is unrelated to C1, C2, C3 (residual correlation 0.3)
#   second       a second dimension inside block C3 that affects C5 only (0.3)
#   interaction  C1 x C2 -> C3 (0.25)
#   factor_null  common-factor population in which the theory is exactly true for the factors (every block has
#                reliability about 0.74). For composites the theory is then only approximately true: measurement error
#                in the mediator C3 leaves small direct paths from C1 and C2 to C4 and C5 (in the population each has a
#                gain of about 3 per 1000 cases, C4 <-> C5 one of about 2.5 and the shared construct one of about 10)
#   factor_lowrel as factor_null, but the mediator C3 is measured poorly (loadings .5, .45, .4, .35; reliability about
#                0.46). The direct paths that a composite model must show are now large (gain 12 to 15 per 1000 cases;
#                the shared construct about 41)
#   null_het     the theory is exactly true, but the size of every outcome's error depends on C1:
#                error variance proportional to 0.3 + C1^2. The mean structure is unchanged, so nothing should be added;
#                the usual score test of a path from C1 is inflated by a factor of about 2.5 in this population
#   null_het_endo the theory is exactly true, but the size of the errors of C4 and C5 depends on their own predictor C3
#                (error variance proportional to 0.3 + C3^2). C3 is endogenous, so the data generator of the test builds
#                it anew and cannot reproduce this pattern in full; the usual test of the square of C3 is inflated by
#                a factor of about 3.5
#   null_ordinal (not in the default list; run it by name) the theory is exactly true for continuous responses, but
#                every indicator is recorded on a 10-point scale with the skewed category shares of the ECSI items
#                (1.7, 1.6, 2.1, 2.8, 8.7, 8.1, 21.5, 26.0, 11.3 and 16.2% for the values 1 to 10). Coarse, bounded
#                items bend the relations a little, so the composite model is only approximately true for the recorded data
#   saturation   (not in the default list; run it by name) the effect of C3 on C5 levels off at both ends:
#                C5 = 0.67 tanh(2.5 C3) + error instead of 0.5 C3 + error (85% of the largest effect is reached at half a
#                standard deviation of C3). The best straight line through it is still 0.5 C3; what the line cannot fit
#                is 6% of the variance of C5 (gain about 80 per 1000 cases). That part is an odd function of C3, so no
#                square or product can stand in for it: only the tanh stage can find it
# Args: REPS CORES B [scenario names ...]
#   REPS = data sets per cell for the planted scenarios at the first sample size; cells where nothing is planted get more
#          (false additions are rare events), the second sample size gets fewer (see reps_of below)
#   B    = generated data sets per test. B = 79 makes the smallest possible p-value 1/80 = 0.05/4, exactly the level of a stage.
# Environment: SIM_OUT = file for the results (default results/search_sim.rds); SIM_N = sample sizes (default "250,500");
#              SIM_NOTANH = 1 to skip the tanh stage; SIM_RESUME = 1 to continue an interrupted run;
#              SIM_TANH_STARTS = number of random starts per fit of a tanh construct on top of the two informed ones (default 0)
options(width = 220); suppressMessages(library(seminr)); source("net_search.R"); RNGkind("L'Ecuyer-CMRG")
args <- commandArgs(TRUE); REPS <- as.integer(args[1]); CORES <- as.integer(args[2]); B <- as.integer(args[3]); only <- args[-(1:3)]
J <- 5; K <- 4; cn <- paste0("C", 1:J); itn <- setNames(lapply(1:J, function(j) paste0("x", j, 1:K)), cn)
Sjj <- matrix(.2, K, K); Sjj[1, 2] <- Sjj[2, 1] <- .6; Sjj[3, 4] <- Sjj[4, 3] <- .5; diag(Sjj) <- 1
w0 <- c(.6, .4, .25, .1); w <- w0 / sqrt(drop(t(w0) %*% Sjj %*% w0)); lamc <- drop(Sjj %*% w); wb <- rev(w0); lamf <- c(.8, .7, .6, .5)
Bt <- matrix(0, J, J, dimnames = list(cn, cn)); Bt["C1", "C2"] <- .5; Bt["C1", "C3"] <- .3; Bt["C2", "C3"] <- .4; Bt["C3", "C4"] <- .5; Bt["C3", "C5"] <- .5
theory <- new_arch(itn, list(C2 = "C1", C3 = c("C1", "C2"), C4 = "C3", C5 = "C3"))
sdb <- sqrt(drop(t(wb) %*% (Sjj - tcrossprod(lamc)) %*% wb))                               # sd of the part of the second weighted sum that the first does not contain
sat_g <- integrate(function(z) z * tanh(2.5 * z) * dnorm(z), -Inf, Inf)$value                                          # slope of the best straight line through tanh(2.5 z), z standard normal (0.751)
sat_v <- (0.5 / sat_g)^2 * integrate(function(z) (tanh(2.5 * z) - sat_g * z)^2 * dnorm(z), -Inf, Inf)$value          # variance of what that line leaves of 0.67 tanh(2.5 z) (0.060)
gen <- function(n, scen) { Bp <- Bt
  if (scen == "path") Bp["C1", "C4"] <- .25
  if (scen == "shared") Bp[c("C1", "C2"), c("C4", "C5")] <- .3 * .5 / sqrt(.75)             # U = .5 C1 + .5 C2 (variance .75), standardized, then 0.3 to each outcome
  R <- diag(J); for (k in 2:J) for (i in 1:(k - 1)) R[i, k] <- R[k, i] <- sum(Bp[1:(k - 1), k] * R[1:(k - 1), i])
  expl <- sapply(1:J, function(k) sum(Bp[, k] * R[, k])); Z <- matrix(0, n, J); X <- list(); eps <- matrix(rnorm(n * J), n)
  if (scen == "undirected") eps[, 5] <- .3 * eps[, 4] + sqrt(1 - .09) * eps[, 5]
  block <- function(z, lam, type) if (type == "factor") tcrossprod(z, lam) + matrix(rnorm(n * K), n) * rep(sqrt(1 - lam^2), each = n) else {
    Xr <- matrix(rnorm(n * K), n) %*% chol(Sjj); tcrossprod(z, lamc) + Xr - tcrossprod(drop(Xr %*% w), lamc) }
  type <- if (scen %in% c("factor_null", "factor_lowrel")) "factor" else "composite"
  for (k in 1:J) { extra <- 0; ev <- 0
    if (scen == "null_het" && k >= 2) eps[, k] <- eps[, k] * sqrt((0.3 + Z[, 1]^2) / 1.3)                  # variance 1 on average, larger where C1 is extreme
    if (scen == "null_het_endo" && k >= 4) eps[, k] <- eps[, k] * sqrt((0.3 + Z[, 3]^2) / 1.3)             # larger where the outcome's own predictor C3 is extreme
    if (scen == "interaction" && k == 3) { extra <- .25 * (Z[, 1] * Z[, 2] - R[1, 2]); ev <- .0625 * (1 + R[1, 2]^2) }
    if (scen == "saturation" && k == 5) { extra <- 0.5 / sat_g * tanh(2.5 * Z[, 3]) - 0.5 * Z[, 3]; ev <- sat_v }     # in total 0.67 tanh(2.5 C3)
    if (scen == "second" && k == 5) { extra <- .3 * drop((X[[3]] - tcrossprod(Z[, 3], lamc)) %*% wb) / sdb; ev <- .09 }
    Z[, k] <- drop(Z %*% Bp[, k]) + extra + sqrt(1 - expl[k] - ev) * eps[, k]
    X[[k]] <- block(Z[, k], if (type == "factor") { if (scen == "factor_lowrel" && k == 3) c(.5, .45, .4, .35) else lamf } else lamc, type) }
  d <- as.data.frame(do.call(cbind, X)); names(d) <- unlist(itn)
  if (scen == "null_ordinal") d[] <- lapply(d, function(x) findInterval(x, ordinal_cuts) + 1)                    # indicators have mean 0 and variance 1 before the cut
  d }
ordinal_cuts <- qnorm(cumsum(c(.017, .016, .021, .028, .087, .081, .215, .260, .113))[1:9])                      # mean category shares of the 24 ECSI items
# One data set and one search, all four stages, at the strict level (every stage at 0.05 / 4, so that the whole search
# is at 5%). Every test of every stage is stored, which also shows what a lenient rule (every stage at 5%) would have
# decided at the first test of a stage.
# (min_draws = 20: a test stops once 20 data sets were generated and 4 of them beat the observed one, which cannot change a decision.)
one <- function(n, scen, stages) { d <- gen(n, scen); r <- tryCatch(run_search(theory, d, B = B, cores = 1, stages = stages, verbose = FALSE, min_draws = 20, tanh_starts = TANH), error = function(e) NULL)
  if (is.null(r)) return(NULL)
  list(added = vapply(r$added, function(a) paste0("[", a$type, "] ", a$label), ""), stage = vapply(r$added, function(a) a$stage, ""), p_added = vapply(r$added, function(a) a$p, 0),
       steps = do.call(rbind, lapply(r$log, function(l) data.frame(stage = l$stage, step = l$step, best = l$best, p = l$p, draws = l$draws))),
       dR2 = sum(r$final$R2) - sum(r$theory$R2), med = mediator_check(r), seconds = r$seconds, refits = r$refits, failed = r$failed, nonconv = r$nonconv) }
OUT <- Sys.getenv("SIM_OUT", "results/search_sim.rds"); NS <- as.integer(strsplit(Sys.getenv("SIM_N", "250,500"), ",")[[1]])
TANH <- as.integer(Sys.getenv("SIM_TANH_STARTS", "0"))
STAGES <- if (identical(Sys.getenv("SIM_NOTANH"), "1")) c("A", "B", "C1") else c("A", "B", "C1", "C2")
cells <- expand.grid(scenario = if (length(only)) only else c("null", "null_het", "null_het_endo", "factor_null", "path", "shared", "undirected", "second", "interaction", "factor_lowrel"), n = NS, stringsAsFactors = FALSE)
# data sets per cell: first sample size  null 4 x REPS | null_het, null_het_endo, null_ordinal, factor_null 2 x REPS | all others REPS
#                     later sample sizes null 2 x REPS | null_het, null_het_endo, null_ordinal, factor_null, factor_lowrel REPS | planted structures REPS / 2
reps_of <- function(s, first) REPS * if (first) switch(s, null = 4, null_het = , null_het_endo = , null_ordinal = , factor_null = 2, 1) else switch(s, null = 2, null_het = , null_het_endo = , null_ordinal = , factor_null = , factor_lowrel = 1, 0.5)
cells$reps <- ceiling(mapply(reps_of, cells$scenario, cells$n == NS[1]))
set.seed(2026); seeds <- lapply(cells$reps, function(m) sample.int(1e8, m)); t0 <- Sys.time(); out <- list()
# SIM_RESUME = 1: keep the cells that an interrupted run already finished (same arguments required) and continue after them
if (identical(Sys.getenv("SIM_RESUME"), "1") && file.exists(OUT)) { old <- readRDS(OUT); stopifnot(identical(old$cells, cells), old$B == B); out <- old$out; cat("resuming after", length(out), "finished cells\n") }
for (i in seq_len(nrow(cells))) { if (i <= length(out)) next; sc <- cells$scenario[i]; n <- cells$n[i]
  r <- parallel::mclapply(seeds[[i]], function(s) { set.seed(s); one(n, sc, STAGES) }, mc.cores = CORES, mc.set.seed = FALSE); r <- r[!vapply(r, is.null, TRUE)]
  out[[i]] <- r; saveRDS(list(cells = cells, out = out, B = B, stages = STAGES, tanh_starts = TANH), OUT)
  cat(sprintf("%s n=%d done: %d of %d reps, %.1f min elapsed\n", sc, n, length(r), cells$reps[i], as.numeric(difftime(Sys.time(), t0, units = "mins")))) }
