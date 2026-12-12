source("graph_losses.R")
f <- fit_graph(corp_rep_mms[[1]], corp_rep_sm, 3)(corp_rep)
print(sapply(f$nets, function(z) c(maxC = max(abs(z$C)), maxA = max(abs(z$A[-1,])), bias = max(abs(z$A[1,])))))
