# Task 2: GSCA-lambda path vs RGCCA-tau path
options(width = 200); source("harness.R")
cosv <- function(a, b) abs(sum(a * b)) / sqrt(sum(a^2) * sum(b^2))
src <- readLines("/tmp/claude-0/s/041289869811/scratchpad/agents/theory/t1b.R"); eval(parse(text = src[grep("^prof_fit <- ", src):(grep("^d <- mobi", src) - 1)]))
rgcca <- function(net, tau, iters = 500) { X <- net$X; nn <- nrow(X) - 1; m <- net$mm_mask; A <- net$sm_mask | t(net$sm_mask); W <- m * 1; tau <- rep_len(tau, ncol(m)); names(tau) <- colnames(m)
  for (i in seq_len(iters)) { Wold <- W
    for (j in colnames(m)) { H <- scale(X %*% W); it <- which(m[, j]); if (length(it) < 2) next
      z <- H[, A[j, ], drop = FALSE] %*% drop(cor(H[, j], H[, A[j, ], drop = FALSE]))                 # factorial scheme
      S <- crossprod(X[, it]) / nn; W[it, j] <- solve(tau[j] * diag(length(it)) + (1 - tau[j]) * S, crossprod(X[, it], z) / nn) }
    W <- W / rep(scores_of(W, net)$sds, each = nrow(W)); if (max(abs(W - Wold)) < 1e-12) break }
  H <- X %*% W; B <- net$sm_mask * 0; for (k in net$endogenous) { a <- which(net$sm_mask[, k]); B[a, k] <- solve(crossprod(H[, a, drop = FALSE]), crossprod(H[, a, drop = FALSE], H[, k])) }
  list(W = W, B = B, iters = i) }
cat("===== (a) two blocks, Image (5 items) -> Value (2 items): the inner proxies coincide, only the filter differs\n")
mm2 <- constructs(composite("Image", multi_items("IMAG", 1:5)), composite("Value", multi_items("PERV", 1:2))); sm2 <- relationships(paths("Image", "Value"))
net <- sem_network(suppressMessages(estimate_pls(mobi, mm2, sm2))); X <- net$X; nn <- nrow(X) - 1; W0 <- net$mm_mask * 1; out <- NULL
for (lam in c(0, 0.1, 0.3, 1, 3, 10)) { f <- prof_fit(net, lam, W0); H <- X %*% f$W; b <- f$B["Image", "Value"]; row <- c(lambda = lam, path = abs(b)); taus <- list()
  for (j in c("Image", "Value")) { it <- which(net$mm_mask[, j]); S <- crossprod(X[, it]) / nn; w <- f$W[it, j]; o <- setdiff(c("Image", "Value"), j)
    g <- b * crossprod(X[, it], H[, o]) / nn; th <- sum(w * g) + lam * sum((S %*% w)^2); e <- eigen(S); dd <- e$values; rho <- th - lam * dd[1]
    tm <- lam * dd[1] * dd[-1] / (rho + lam * dd[-1] * (dd[1] - 1)); taus[[j]] <- tm
    cs_tau <- function(t) cosv(solve(t * diag(length(it)) + (1 - t) * S, g), w)
    best <- optimize(function(t) -cs_tau(t), c(0, max(tm) * 1.5 + 0.1), tol = 1e-10)
    row <- c(row, setNames(c(min(tm), max(tm), best$minimum, 1 - cs_tau(best$minimum)), paste0(substr(j, 1, 3), c("_tau_min", "_tau_max", "_tau_best", "_1-cos")))) }
  # full RGCCA run with the block-specific tau taken from the formula (Value exact; Image: best-fitting tau)
  r <- rgcca(net, c(row["Ima_tau_best"], taus$Value[1])); row <- c(row, rgcca_path = abs(r$B["Image", "Value"]), rgcca_1mcos_Image = 1 - cosv(r$W[, 1], f$W[, 1]), rgcca_1mcos_Value = 1 - cosv(r$W[, 2], f$W[, 2]))
  out <- rbind(out, row); W0 <- f$W }
print(signif(out, 4), digits = 4)
cat("\n===== (b) full ECSI model: one common tau (RGCCA, factorial scheme) vs one lambda (composite backprop)\n")
pA <- suppressMessages(estimate_pls(mobi, mobi_mms[[1]], mobi_sm)); pB <- suppressMessages(estimate_pls(mobi, mobi_mms[[2]], mobi_sm)); net <- sem_network(pA); blocks <- colnames(net$mm_mask)[colSums(net$mm_mask) > 1]
taus <- c(0, 0.1, 0.25, 0.5, 0.75, 1); lams <- c(0, 0.1, 0.25, 0.5, 1, 2, 4, 25)
R <- lapply(taus, function(t) rgcca(net, t)); W0 <- pA$outer_weights; G <- list(); for (l in lams) { G[[length(G) + 1]] <- prof_fit(net, l, W0); W0 <- G[[length(G)]]$W }
cat("check: RGCCA tau=1 vs seminr Mode A, tau=0 vs seminr Mode B (min cosine over blocks; path-weighting vs factorial scheme differ slightly):", round(min(sapply(blocks, function(j) cosv(R[[6]]$W[, j], pA$outer_weights[, j]))), 5), round(min(sapply(blocks, function(j) cosv(R[[1]]$W[, j], pB$outer_weights[, j]))), 5), "\n")
M <- sapply(R, function(r) sapply(G, function(g) min(sapply(blocks, function(j) cosv(r$W[, j], g$W[, j]))))); dimnames(M) <- list(paste0("lam_", lams), paste0("tau_", taus))
cat("min over blocks of cosine(weights), lambda (rows) x tau (cols)\n"); print(round(M, 4))
P <- sapply(R, function(r) sapply(G, function(g) max(abs(abs(r$B) - abs(g$B))[net$sm_mask]))); dimnames(P) <- dimnames(M); cat("max |path difference|\n"); print(round(P, 4))
cat("per block: tau that best reproduces the lambda weights (given the lambda solution's own RGCCA proxy), and 1-cos at that tau\n")
bt <- t(sapply(G, function(g) { H <- net$X %*% g$W; A <- net$sm_mask | t(net$sm_mask); unlist(lapply(blocks, function(j) { it <- which(net$mm_mask[, j]); S <- crossprod(net$X[, it]) / (nrow(H) - 1)
  z <- H[, A[j, ], drop = FALSE] %*% drop(cor(H[, j], H[, A[j, ], drop = FALSE])); gg <- crossprod(net$X[, it], z); o <- optimize(function(t) -cosv(solve(t * diag(length(it)) + (1 - t) * S, gg), g$W[it, j]), c(0, 3), tol = 1e-8)
  setNames(c(o$minimum, 1 + o$objective), paste0(substr(j, 1, 4), c("_tau", "_1-cos"))) })) })); rownames(bt) <- paste0("lam_", lams); print(signif(bt, 3))
cat("\ndefault trainer at lambda = 25 (as lam.R): "); f <- train(net, loss_sum(list(loss_structural(), loss_measurement()), c(1, 25))); cat("converged", f$converged, "epochs", f$epochs, "max gradient", signif(f$max_gradient, 3), "lr", f$learning_rate, "| loss", f$loss, "vs BFGS", G[[8]]$loss, "\n")
