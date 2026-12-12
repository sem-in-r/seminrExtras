# Task 1: fixed-point equation of F(lambda), limits, and the filter view
options(width = 200); source("harness.R")
cosv <- function(a, b) abs(sum(a * b)) / sqrt(sum(a^2) * sum(b^2))
fp <- function(f, net, lam) { X <- net$X; n1 <- nrow(X) - 1; H <- X %*% f$W; B <- f$B; cs <- colnames(H); out <- list()
  for (j in cs) { it <- which(net$mm_mask[, j]); if (length(it) < 2) next
    Xj <- X[, it]; S <- crossprod(Xj) / n1; w <- f$W[it, j]
    zt <- H[, j] * 0
    if (j %in% net$endogenous) zt <- zt + H %*% B[, j]
    for (k in cs[net$sm_mask[j, ]]) zt <- zt + B[j, k] * (H[, k] - H[, setdiff(cs, j)] %*% B[setdiff(cs, j), k])
    g <- crossprod(Xj, zt) / n1; th <- sum(w * g) + lam * sum((S %*% w)^2)
    e <- eigen(S); gu <- drop(t(e$vectors) %*% g); d <- e$values
    rho <- th - lam * d[1]
    wf <- e$vectors %*% (gu / (d * (th - lam * d)))             # weights rebuilt from the filter form
    out[[j]] <- c(resid = max(abs((th * S - lam * S %*% S) %*% w - g)), cos_filter = cosv(wf, w), theta = th, lam_d1 = lam * d[1], rho = rho,
                  share_g_u1 = gu[1]^2 / sum(gu^2), lamA_lo = rho / d[2], lamA_hi = rho / d[length(d)],
                  cos_PC1 = cosv(w, e$vectors[, 1]), cos_g = cosv(w, g), cos_modeB_own = cosv(w, solve(S, g))) }
  do.call(rbind, out) }
for (nm in c("mobi", "corp")) { d <- if (nm == "mobi") mobi else corp_rep; mm <- if (nm == "mobi") mobi_mms[[1]] else corp_rep_mms[["PLS_modeA"]]; sm <- if (nm == "mobi") mobi_sm else corp_rep_sm
  pA <- suppressMessages(estimate_pls(d, mm, sm)); net <- sem_network(pA)
  pB <- suppressMessages(estimate_pls(d, if (nm == "mobi") mobi_mms[[2]] else corp_rep_mms[["PLS_modeB"]], sm))
  cat("\n=========", nm, "\n"); summ <- NULL
  for (lam in c(0, 0.25, 1, 4, 25, 400)) { f <- train(net, loss_sum(list(loss_structural(), loss_measurement()), c(1, lam)), max_epochs = 60000, tolerance = 1e-9)
    r <- fp(f, net, lam); sg <- sign(colSums(cor_loadings(net, f$W))); Bs <- f$B * outer(sg, sg)
    cA <- sapply(rownames(r), function(j) cosv(f$W[, j], pA$outer_weights[, j])); cB <- sapply(rownames(r), function(j) cosv(f$W[, j], pB$outer_weights[, j]))
    summ <- rbind(summ, c(lambda = lam, conv = f$converged, max_resid = max(r[, "resid"]), min_cos_filter = min(r[, "cos_filter"]), min_cos_PC1 = min(r[, "cos_PC1"]), min_cos_ModeA = min(cA), min_cos_ModeB = min(cB),
                          maxdiff_paths_ModeA = max(abs(Bs - pA$path_coef)[net$sm_mask]), maxdiff_paths_ModeB = max(abs(Bs - pB$path_coef)[net$sm_mask])))
    if (lam == 1) { cat("lambda = 1, per block\n"); print(round(cbind(r, cos_PLS_A = cA), 4)) } }
  print(round(summ, 5)) }
