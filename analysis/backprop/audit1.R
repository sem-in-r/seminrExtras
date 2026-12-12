options(width=200); suppressMessages(library(seminr)); source("machinery.R"); source("specs.R"); source("losses.R")
pls <- list(mobi = suppressMessages(estimate_pls(mobi, mobi_mms[[1]], mobi_sm)), corp = suppressMessages(estimate_pls(corp_rep, corp_rep_mms[[1]], corp_rep_sm)))
plsA <- list(mobi = pls$mobi, corp = suppressMessages(estimate_pls(corp_rep, corp_rep_mms$PLS_modeA, corp_rep_sm)))
nets <- lapply(pls, sem_network)
Ls <- list(structural = loss_structural(), gsca = loss_sum(list(loss_structural(), loss_measurement())))
cat("\n##### (a) random starts with random SIGNS (40 per loss)\n"); set.seed(11)
for (nm in names(nets)) for (l in names(Ls)) { net <- nets[[nm]]
  ref <- train(net, Ls[[l]])
  r <- t(sapply(1:40, function(i) { st <- list(W = net$mm_mask * rnorm(length(net$mm_mask)), B = net$sm_mask * 0, L = net$mm_mask * 0)
    f <- train(net, Ls[[l]], start = st); c(loss = f$loss, conv = f$converged, maxabs_scorecor = min(abs(diag(cor(f$H, ref$H))))) }))
  cat(sprintf("%s %-10s ref loss %.6f | random-sign losses: min %.6f max %.6f | n distinct (1e-5) %d | converged %d/40 | min |cor| of scores with ref %.4f\n", nm, l, ref$loss, min(r[,1]), max(r[,1]), length(unique(round(r[,1],5))), sum(r[,2]), min(r[,3])))
  if (length(unique(round(r[,1],5))) > 1) print(table(round(r[,1],4))) }
cat("\n##### (c) HTMT (PLS-based discriminant validity; >0.90 = constructs not distinguishable)\n")
for (nm in names(plsA)) print(round(summary(plsA[[nm]])$validity$htmt, 2))
cat("\n##### (f) fixed-point equations: cosine between w_j and a*(Xj'Xj)^-1 Xj's_j + b*lambda_j\n")
for (nm in names(nets)) for (l in names(Ls)) { net <- nets[[nm]]; f <- train(net, Ls[[l]], tolerance = 1e-9); b <- as.numeric(l == "gsca")
  E <- f$H - f$H %*% f$B; E[, setdiff(colnames(E), net$endogenous)] <- 0
  cs <- sapply(colnames(net$mm_mask), function(j) { it <- net$mm_mask[, j]; if (sum(it) < 2) return(NA)
    Xj <- net$X[, it, drop = FALSE]; s <- E %*% f$B[j, ] - E[, j]
    lam <- crossprod(Xj, f$H[, j]) / n1(net)
    rhs <- solve(crossprod(Xj), crossprod(Xj, s)) * n1(net) + b * lam
    sum(rhs * f$W[it, j]) / sqrt(sum(rhs^2) * sum(f$W[it, j]^2)) })
  cat(nm, l, ":", round(cs, 6), "\n") }
cat("\n##### gradient of each loss at the PLS solutions (0 = PLS solves that loss)\n")
for (nm in names(nets)) for (v in c("first","modeA")) { p <- if (v=="first") pls[[nm]] else plsA[[nm]]; net <- nets[[nm]]
  par <- list(W = p$outer_weights, B = p$path_coef, L = p$outer_loadings)
  cat(nm, v, sapply(Ls, function(f) signif(max(abs(unlist(loss_and_gradient(par, net, f)$grad[c("W")]))), 3)), "\n") }
cat("\n##### (g) covariance criterion ('new Mode A', RGCCA tau=1, factorial) by gradient ascent vs PLS Mode A\n")
newA <- function(net, iters = 5000, lr = 0.05) { M <- net$mm_mask; X <- net$X; C <- net$sm_mask | t(net$sm_mask)
  W <- sweep(M * 1, 2, sqrt(colSums(M)), "/"); n <- nrow(X) - 1
  for (i in 1:iters) { Y <- X %*% W; S <- crossprod(Y) / n * C; G <- (crossprod(X, Y %*% (2 * S)) / n) * M  # d/dW of 0.5*sum C*cov^2 *2
    Wn <- W + lr * G; Wn <- sweep(Wn, 2, sqrt(colSums(Wn^2)), "/"); if (max(abs(Wn - W)) < 1e-10) break; W <- Wn }
  Y <- X %*% W; W <- sweep(W, 2, apply(Y, 2, sd), "/"); H <- X %*% W
  B <- net$sm_mask * 0; for (k in net$endogenous) { a <- net$sm_mask[, k]; B[a, k] <- solve(crossprod(H[, a, drop=FALSE]), crossprod(H[, a, drop=FALSE], H[, k])) }
  list(W = W, B = B, H = H, iters = i) }
for (nm in names(nets)) { net <- nets[[nm]]; f <- newA(net); mm <- if (nm=="mobi") mobi_mms$PLS_modeA else corp_rep_mms$PLS_modeA; d <- if (nm=="mobi") mobi else corp_rep; sm <- if (nm=="mobi") mobi_sm else corp_rep_sm
  pf <- suppressMessages(estimate_pls(d, mm, sm, inner_weights = path_factorial)); pw <- plsA[[nm]]
  g <- train(net, Ls$gsca)
  cat(sprintf("%s iters %d | max |path diff| newA vs PLS-A(path weighting) %.4f, vs PLS-A(factorial) %.4f | GSCA-backprop vs PLS-A(pw) %.4f | max |weight diff| newA vs PLS-A(pw) %.4f, GSCA vs PLS-A %.4f | min score cor newA-PLSA %.5f\n", nm, f$iters,
     max(abs(f$B - pw$path_coef)), max(abs(f$B - pf$path_coef)), max(abs(g$B - pw$path_coef)), max(abs(f$W - pw$outer_weights)), max(abs(g$W - pw$outer_weights)), min(diag(cor(f$H, pw$construct_scores))))) }
cat("\n##### (d) overfit vs weight instability WITHIN method (method means removed)\n")
e <- new.env(); load("../ws.RData", envir = e)
for (nm in c("mobi_outcomes","corp_rep_outcomes")) { o <- e[[nm]]; cen <- function(v) v - ave(v, o$method)
  cat(nm, "pooled r(own, antecedent):", round(cor(o$r2_overfit, o$own_weight_se),2), round(cor(o$r2_overfit, o$antecedent_weight_se),2),
      "| within-method r:", round(cor(cen(o$r2_overfit), cen(o$own_weight_se)),2), round(cor(cen(o$r2_overfit), cen(o$antecedent_weight_se)),2),
      "| within-outcome (across methods) r:", round(cor(o$r2_overfit - ave(o$r2_overfit, o$outcome), o$own_weight_se - ave(o$own_weight_se, o$outcome)),2), round(cor(o$r2_overfit - ave(o$r2_overfit, o$outcome), o$antecedent_weight_se - ave(o$antecedent_weight_se, o$outcome)),2), "\n") }
