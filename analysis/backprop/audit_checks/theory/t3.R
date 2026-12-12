# Task 3: unmeasured construct = reduced-rank regression; Mode B HOC; canonical variate; r > 1
options(width = 200); source("factor_losses.R"); src <- readLines("hidden.R"); eval(parse(text = src[grep("^hidden_fit <- ", src):(grep("^fit_hidden <- ", src) - 1)]))
cosv <- function(a, b) abs(sum(a * b)) / sqrt(sum(a^2) * sum(b^2)); nrm <- function(a) a / sum(a)
isq <- function(S) { e <- eigen(S); e$vectors %*% diag(1 / sqrt(e$values)) %*% t(e$vectors) }
rrr <- function(X, Y, r = 1, G = diag(ncol(Y))) { nn <- nrow(X) - 1; Sxx <- crossprod(X) / nn; Sxy <- crossprod(X, Y) / nn; Gh <- t(chol(G))      # weight matrix G = Gh Gh'
  s <- svd(isq(Sxx) %*% Sxy %*% Gh); list(A = isq(Sxx) %*% s$u[, 1:r, drop = FALSE], d = s$d) }
from <- c("QUAL", "PERF", "CSOR", "ATTR"); to <- c("COMP", "LIKE"); pls <- suppressMessages(estimate_pls(corp_rep, corp_rep_mms[[1]], corp_rep_sm)); net <- sem_network(pls)
H <- scale(pls$construct_scores); X <- H[, from]; Y <- H[, to]; nn <- nrow(X) - 1
cat("== (i) fixed PLS scores, structural loss ||Y - X a b'||^2 by BFGS vs SVD (identity-weighted reduced-rank regression)\n")
obj <- function(v) sum((Y - (X %*% v[1:4]) %*% t(v[5:6]))^2) / nn; set.seed(1)
os <- lapply(1:5, function(i) optim(runif(6, -1, 1), obj, method = "BFGS", control = list(reltol = 1e-15, maxit = 5000))); a_bp <- os[[1]]$par[1:4]; R1 <- rrr(X, Y)
cat("5 starts loss range:", format(range(sapply(os, `[[`, "value")), digits = 10), "| 1 - cos(a_backprop, a_SVD):", signif(1 - cosv(a_bp, R1$A), 3), "| min cos among starts:", min(sapply(os, function(o) cosv(o$par[1:4], a_bp))), "\n")
cat("singular values of Sxx^-1/2 Sxy:", round(R1$d, 4), "| loss of rank 1 vs unrestricted OLS: predicted sigma2^2 =", round(R1$d[2]^2, 5), ", actual =", round(os[[1]]$value - sum(resid(lm(Y ~ X - 1))^2) / nn, 5), "\n")
cat("a (sum to 1):", round(nrm(drop(R1$A)), 3), "\n")
cat("== (ii) log-det loss on the same scores vs leading canonical variate\n")
objl <- function(v) as.numeric(determinant(crossprod(Y - (X %*% v[1:4]) %*% t(v[5:6])) / nn)$modulus); ol <- optim(os[[1]]$par, objl, method = "BFGS", control = list(reltol = 1e-15, maxit = 5000))
cc <- cancor(X, Y); cat("1 - cos(a_logdet, canonical x-coefficient):", signif(1 - cosv(ol$par[1:4], cc$xcoef[, 1]), 3), "| 1 - cos(a_logdet, a_structural):", signif(1 - cosv(ol$par[1:4], a_bp), 3), "| canonical a (sum to 1):", round(nrm(cc$xcoef[, 1]), 3), "\n")
cat("   also = SVD with weight Syy^-1:", signif(1 - cosv(rrr(X, Y, 1, solve(crossprod(Y) / nn))$A, cc$xcoef[, 1]), 3), "\n")
cat("== (iii) Mode B composite of the four scores with two single-score outcomes (second stage of a two-stage HOC, outcomes fixed)\n")
D <- as.data.frame(H[, c(from, to)]); for (sch in c("path_weighting", "path_factorial")) { p2 <- suppressMessages(estimate_pls(D, constructs(composite("REP", from, weights = mode_B), composite("COMP", single_item("COMP")), composite("LIKE", single_item("LIKE"))),
    relationships(paths("REP", to)), inner_weights = get(sch))); cat(sch, ": 1 - cos(HOC Mode B weights, a_SVD):", signif(1 - cosv(p2$outer_weights[from, "REP"], R1$A), 3), "| cor of scores:", round(abs(cor(p2$construct_scores[, "REP"], X %*% R1$A)), 8), "\n") }
cat("== (iv) hidden.R fits (weights W co-trained): are (a, b) the reduced-rank regression of the fit's own scores?\n")
gsca <- loss_sum(list(loss_structural(), loss_measurement()))
for (nm in c("gsca", "structural")) { h <- hidden_fit(net, if (nm == "gsca") gsca else loss_structural(), from, to); Hh <- net$X %*% h$W; Rh <- rrr(Hh[, from], Hh[, to])
  cat(nm, ": 1 - cos(paths_in, SVD on own scores):", signif(1 - cosv(h$paths_in, Rh$A), 3), "| cor(hidden, two-stage RRR on PLS scores):", round(abs(cor(h$hidden, X %*% R1$A)), 4), "| sigma:", round(Rh$d, 4), "\n") }
cat("== (v) r = 2 hidden constructs, 4 drivers -> 4 outcomes (COMP, LIKE, CUSA, CUSL scores), fixed scores\n")
Y4 <- H[, c("COMP", "LIKE", "CUSA", "CUSL")]; obj2 <- function(v) sum((Y4 - X %*% matrix(v[1:8], 4) %*% t(matrix(v[9:16], 4)))^2) / nn
set.seed(2); o2 <- lapply(1:3, function(i) optim(runif(16, -1, 1), obj2, method = "BFGS", control = list(reltol = 1e-15, maxit = 10000))); R2 <- rrr(X, Y4, 2)
A <- lapply(o2, function(o) matrix(o$par[1:8], 4)); pang <- function(A1, A2) { q1 <- qr.Q(qr(X %*% A1)); q2 <- qr.Q(qr(X %*% A2)); svd(crossprod(q1, q2))$d }
cat("loss, 3 starts:", format(sapply(o2, `[[`, "value"), digits = 10), "| SVD rank-2 loss:", format(sum((Y4 - X %*% R2$A %*% solve(crossprod(X %*% R2$A), crossprod(X %*% R2$A, Y4)))^2) / nn, digits = 10), "\n")
cat("A from start 1 vs start 2: max |difference| after scaling columns to unit-variance scores:", round(max(abs(abs(scale(X %*% A[[1]])) - abs(scale(X %*% A[[2]])))), 3), "(different matrices)\n")
cat("cosines of principal angles between hidden-score spaces: start1 vs start2:", round(pang(A[[1]], A[[2]]), 8), "| start1 vs SVD:", round(pang(A[[1]], R2$A), 8), "\n")
cat("singular values (4 outcomes):", round(R2$d, 4), "\n")
