options(width=200); source("graph_losses.R"); source("sim_population.R")
src <- readLines("hidden.R"); eval(parse(text = src[grep("^hidden_fit <- ", src):(grep("^fit_hidden <- ", src))]))
gsca <- loss_sum(list(loss_structural(), loss_measurement()))
mm <- corp_rep_mms[[1]]; smc <- corp_rep_sm; d <- corp_rep[1:300,]; te <- corp_rep[301:344,]
t0<-Sys.time(); fb <- fit_bp(mm, smc, gsca)(d); fg <- fit_graph(mm, smc, 0)(d); cat("time", Sys.time()-t0, "\n")
net <- fb$net; Bg <- fb$B*0; for (k in net$endogenous) Bg[rownames(fg$nets[[k]]$beta)[-1], k] <- fg$nets[[k]]$beta[-1,1]
cat("(d) max|B_gsca - OLS on scores|", max(abs(Bg - fb$B)), " intercepts", max(abs(sapply(fg$nets, function(z) z$beta[1,1]))), "\n")
# OLS on perturbed W is not equal to B: identity requires stationarity, check with PLS weights
for (tq in c("DA","EA")) cat(tq, "max pred diff", max(abs(lab_predict(fb, te, tq) - lab_predict(fg, te, tq))[, rowSums(endo_item_mask(net))>0]), "\n")
# hidden: DA/EA via harness vs via explicit hidden construct
from <- c("QUAL","PERF","CSOR","ATTR"); to <- c("COMP","LIKE")
h <- hidden_fit(net, gsca, from, to); cat("hidden grad", h$grad_check, "\n")
items <- rownames(net$mm_mask); X <- sweep(sweep(as.matrix(te[, items]), 2, net$meanData[items]), 2, net$sdData[items], "/")
H <- X %*% h$W; hid <- H[, from] %*% h$paths_in; P <- H %*% h$B; P2 <- P; P2[, to] <- hid %*% t(h$paths_out)
cat("(c) DA diff", max(abs(P - P2)), " sd(hidden train)", sd(h$hidden), " cor(hidden, H a)", cor(h$hidden, (net$X %*% h$W)[, from] %*% h$paths_in), "\n")
cat("rank of B[from,to]:", qr(h$B[from,to])$rank, " paths_out^2 vs R2:", h$paths_out^2, "\n")
# fit_reflective: Lp vs fit_bp L
fr <- fit_reflective(mm, smc)(d); f0 <- fit_bp(mm, smc, loss_reflective(), free_loadings = TRUE)(d)
cat("(b) max|Lp_reflective - Lp_fitbp| on endo items", max(abs((fr$Lp - f0$Lp)*endo_item_mask(net))), " W same", max(abs(fr$W-f0$W)), " nonzero Lp on exo items:", sum(fr$Lp[!endo_item_mask(net)]!=0), "\n")
# does reflective's B have the scale problem (only products identified)?  compare B with OLS on scores
Hh <- net$X %*% fr$W; Bo <- fr$B*0; for (k in net$endogenous) { a <- which(net$sm_mask[,k]); Bo[a,k] <- solve(crossprod(Hh[,a,drop=FALSE]), crossprod(Hh[,a,drop=FALSE], Hh[,k])) }
cat("reflective B vs OLS-on-scores B: max diff", max(abs(fr$B-Bo)), "\n"); print(round(rbind(fr$B[net$sm_mask], Bo[net$sm_mask]),3))
