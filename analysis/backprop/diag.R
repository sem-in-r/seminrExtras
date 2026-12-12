options(width=200); source("harness.R")
net <- sem_network(suppressMessages(estimate_pls(mobi, mobi_mms[[1]], mobi_sm)))
a <- train(net, loss_structural()); b <- train(net, loss_logdet()); e <- net$endogenous
rc <- function(f) { E <- (f$H - f$H %*% f$B)[, e]; round(cor(E), 2) }
cat("residual correlations, sum-of-R2 loss\n"); print(rc(a)); cat("residual correlations, log-det loss\n"); print(rc(b))
cat("paths: sum_R2 vs logdet\n"); print(round(cbind(sum_R2 = a$B[net$sm_mask], logdet = b$B[net$sm_mask]), 3))
cat("R2 per outcome: sum_R2 vs logdet\n"); print(round(rbind(1 - colSums(((a$H - a$H %*% a$B)[, e])^2) / 249, 1 - colSums(((b$H - b$H %*% b$B)[, e])^2) / 249), 3))
