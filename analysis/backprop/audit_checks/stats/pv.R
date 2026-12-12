options(width=200)
R <- "/home/user/seminrExtras/analysis/backprop/results/"; fs <- list.files(R, pattern="_(mobi|corp)\\.rds$")
rows <- list()
for (f in fs) { x <- readRDS(paste0(R,f)); n <- if (grepl("mobi", f)) 250 else 344
  for (tq in c("DA","EA")) { s <- x[[tq]]; if (is.null(s$p_items_vs_first)) next
    m <- names(s$p_items_vs_first); d <- s$rmse_out[m]^2 - s$rmse_out[1]^2; p <- s$p_items_vs_first; t <- qt(1-p/2, n-1); se <- abs(d)/t
    rows[[length(rows)+1]] <- data.frame(file=f, tq=tq, kind="items", first=names(s$rmse_out)[1], method=m, outcome="ALL", p=p, diff_mse=d, se=se, mse0=s$rmse_out[1]^2, rmse0=s$rmse_out[1], rmse=s$rmse_out[m], n=n)
    pm <- s$p_vs_first; for (j in colnames(pm)) rows[[length(rows)+1]] <- data.frame(file=f, tq=tq, kind="outcome", first=names(s$rmse_out)[1], method=j, outcome=rownames(pm), p=pm[,j], diff_mse=NA, se=NA, mse0=NA, rmse0=NA, rmse=NA, n=n) } }
A <- do.call(rbind, rows); rownames(A) <- NULL
cat("total p-values in lab_cv rds:", nrow(A), " | pooled-item tests:", sum(A$kind=="items"), " | per-outcome:", sum(A$kind=="outcome"), "\n")
A$data <- sub(".*_(mobi|corp)\\.rds","\\1",A$file)
# unique comparisons: dedupe on data, tq, kind, first, method, outcome, rounded p
U <- A[!duplicated(paste(A$data, A$tq, A$kind, A$first, A$method, A$outcome, signif(A$p,4))), ]
# DA and EA per-outcome p identical for first-layer outcomes; leave
cat("unique:", nrow(U), " items:", sum(U$kind=="items"), "\n")
cat("p<.05:", sum(U$p<.05), " expected under global null:", .05*nrow(U), "\n")
U$holm <- p.adjust(U$p, "holm"); U$bh <- p.adjust(U$p, "BH")
cat("survive Holm .05:", sum(U$holm<.05), " survive BH .05:", sum(U$bh<.05), " Bonferroni threshold:", .05/nrow(U), "\n")
I <- U[U$kind=="items",]; I$dir <- ifelse(I$diff_mse<0,"better","worse"); I$pct_rmse <- 100*(I$rmse/I$rmse0-1); I$mdd_pct_rmse <- 100*(sqrt(1+2.8*I$se/I$mse0)-1)
I$holm_all <- I$holm
print(I[order(I$p), c("file","tq","first","method","p","holm_all","bh","dir","pct_rmse","mdd_pct_rmse")][1:45,], digits=3, row.names=FALSE)
cat("\n== MDD (80% power, two-sided .05) as % of RMSE, all pooled-item comparisons, by data/technique: quantiles\n")
print(aggregate(mdd_pct_rmse ~ data + tq, I, function(v) round(quantile(v, c(0,.25,.5,.75,1), na.rm=TRUE),2)))
cat("\nselected MDDs\n"); print(I[I$method %in% c("composite_backprop","PLS_modeB","lam_0","lam_1","hidden3_specified","hidden8_specified","linear_upstream","hidden3_upstream","factor_backprop","factor_backprop_ML","with_hidden","items_linear"), c("file","tq","first","method","p","pct_rmse","mdd_pct_rmse")], digits=3, row.names=FALSE)
O <- U[U$kind=="outcome" & U$p<.05,]; cat("\nper-outcome p<.05 (unique):", nrow(O), " of ", sum(U$kind=="outcome"), "; surviving Holm:", sum(O$holm<.05), "\n"); print(O[order(O$p), c("file","tq","first","method","outcome","p","holm","bh")], digits=3, row.names=FALSE)
sink("pv2.out"); options(width=160)
cat("ITEM tests unique:", nrow(I), " p<.05:", sum(I$p<.05), " of which better:", sum(I$p<.05 & I$dir=="better"), " worse:", sum(I$p<.05 & I$dir=="worse"), "\n")
I$holm_i <- p.adjust(I$p, "holm"); cat("Holm within item tests: survive", sum(I$holm_i<.05), " better:", sum(I$holm_i<.05 & I$dir=="better"), "\n")
cat("\nALL 'better than first' item tests with p<.10\n"); B <- I[I$dir=="better" & I$p<.10,]; print(B[order(B$p), c("file","tq","first","method","p","holm_i","holm_all","pct_rmse")], digits=3, row.names=FALSE)
cat("\n'worse' with .0005<p<.05 (fragile)\n"); W <- I[I$dir=="worse" & I$p<.05 & I$holm_i>=.05,]; print(W[order(W$p), c("file","tq","first","method","p","holm_i","pct_rmse")], digits=3, row.names=FALSE)
cat("\nMDD % RMSE quantiles by data x tq (comparisons with |pct_rmse|<1.5 only, i.e. near-equivalent methods)\n"); J <- I[abs(I$pct_rmse)<1.5 & is.finite(I$mdd_pct_rmse),]
print(aggregate(mdd_pct_rmse ~ data + tq, J, function(v) round(quantile(v, c(0,.25,.5,.75,1)),2)))
sel <- I[I$method %in% c("composite_backprop","PLS_modeB","lam_0","lam_1","hidden3_specified","hidden8_specified","linear_upstream","hidden3_upstream","factor_backprop","factor_backprop_ML","with_hidden","items_linear","cv_lambda","lam_cv"),]
print(sel[!duplicated(paste(sel$data,sel$tq,sel$method,sel$first)), c("data","tq","first","method","p","pct_rmse","mdd_pct_rmse")], digits=3, row.names=FALSE)
Ob <- U[U$kind=="outcome",]; cat("\nper-outcome unique:", nrow(Ob), " p<.05:", sum(Ob$p<.05), " Holm(all 860):", sum(Ob$holm<.05), "\n")
cat("methods in files:\n"); for (f in fs) cat(f, ":", paste(names(readRDS(paste0(R,f))$DA$rmse_out), collapse=", "), "\n")
sink()
