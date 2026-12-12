options(width=200); suppressMessages(library(seminr)); source("machinery.R"); source("specs.R"); source("losses.R")
nets <- list(mobi = sem_network(suppressMessages(estimate_pls(mobi, mobi_mms[[1]], mobi_sm))), corp = sem_network(suppressMessages(estimate_pls(corp_rep, corp_rep_mms[[1]], corp_rep_sm))))
Ls <- list(structural = loss_structural(), gsca = loss_sum(list(loss_structural(), loss_measurement())))
for (nm in names(nets)) for (l in names(Ls)) { net <- nets[[nm]]; f <- train(net, Ls[[l]], tolerance = 1e-10); b <- as.numeric(l == "gsca")
  E <- f$H - f$H %*% f$B; E[, setdiff(colnames(E), net$endogenous)] <- 0
  cs <- sapply(colnames(net$mm_mask), function(j) { it <- net$mm_mask[, j]; if (sum(it) < 2) return(c(cosine = NA, norm_rhs = NA, share_modeA = NA))
    Xj <- net$X[, it, drop = FALSE]; s <- E %*% f$B[j, ] - E[, j]
    lam <- crossprod(Xj, f$H[, j]) / n1(net)
    modeB_term <- solve(crossprod(Xj), crossprod(Xj, s)); rhs <- modeB_term + b * lam
    c(cosine = sum(rhs * f$W[it, j]) / sqrt(sum(rhs^2) * sum(f$W[it, j]^2)), norm_rhs = sqrt(sum(rhs^2)), share_modeA = if (b) sqrt(sum(lam^2)) / (sqrt(sum(lam^2)) + sqrt(sum(modeB_term^2))) else 0) })
  cat("\n", nm, l, "\n"); print(round(cs, 5)) }
