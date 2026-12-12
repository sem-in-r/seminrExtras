options(width=250)
R <- "/home/user/seminrExtras/analysis/backprop/results/"
x <- readRDS(paste0(R,"sim3.rds"))
bootse <- function(M, f, B=300) { n <- nrow(M); sd(replicate(B, f(M[sample(n, n, TRUE), , drop=FALSE]))) }
set.seed(1)
cat("== sim3: per-path median estimates (truth in first row of each cell), MC SE of ratio stat, per-path bias\n")
for (i in seq_along(x$res)) { r <- x$res[[i]]; tr <- x$pops[[i]]$truth; cat("\n--", x$cells$pop[i], x$cells$n[i], " truth:", round(tr,3), "\n")
  opt <- do.call(rbind, lapply(r, `[[`, "optimal"))
  for (m in c("PLS_modeA","composite_backprop","A_own","factor_backprop","factor_backprop_ML","PLSc")) { M <- do.call(rbind, lapply(r, `[[`, m))
    med <- apply(M[,1:5],2,median); ratio <- function(M) mean(apply(M[,1:5],2,median)/tr)
    ex <- 100*(M[,"rmse_DA"]/opt[,"rmse_DA"]-1)
    cat(sprintf("%-20s med: %s | ratio %.3f (MCSE %.3f) | per-path ratio %s | sd per path %s | min/max est %.2f %.2f | DA excess %.3f (MCSE %.3f)\n", m, paste(sprintf("%.3f",med),collapse=" "), ratio(M), bootse(M, ratio),
      paste(sprintf("%.2f",med/tr),collapse=" "), paste(sprintf("%.2f",apply(M[,1:5],2,sd)),collapse=" "), min(M[,1:5]), max(M[,1:5]), mean(ex), sd(ex)/sqrt(length(ex)))) } }
x <- readRDS(paste0(R,"sim2.rds")); meth <- c("PLS_modeA","PLS_modeB","BP_structural","BP_lam0.25","BP_gsca","BP_lam4","BP_gsca_EA","PLSc","CBSEM")
cat("\n== sim2: DA excess % (mean, MCSE), paired diff vs PLS_modeA (mean, MCSE); bias stat with MCSE\n")
for (i in seq_along(x$res)) { r <- x$res[[i]]; r <- r[sapply(r,is.list)]; tr <- x$pops[[i]]$truth; opt <- do.call(rbind, lapply(r, `[[`, "optimal"))
  cat("\n--", x$cells$scenario[i], x$cells$pop[i], x$cells$n[i], "\n")
  ref <- sapply(r, function(z) z$PLS_modeA["rmse_DA"]); refE <- sapply(r, function(z) z$PLS_modeA["rmse_EA"])
  for (m in meth) { ok <- !sapply(r, function(z) is.null(z[[m]])); if (sum(ok) < 5) { cat(m, "usable", sum(ok), "\n"); next }
    M <- do.call(rbind, lapply(r[ok], function(z) z[[m]])); ex <- 100*(M[,"rmse_DA"]/opt[ok,"rmse_DA"]-1); exE <- 100*(M[,"rmse_EA"]/opt[ok,"rmse_EA"]-1)
    d <- 100*(M[,"rmse_DA"]-ref[ok])/opt[ok,"rmse_DA"]; dE <- 100*(M[,"rmse_EA"]-refE[ok])/opt[ok,"rmse_EA"]
    bias <- function(M) mean(abs(apply(M[,1:5],2,median)-tr))
    cat(sprintf("%-14s n=%3d bias %.3f (%.3f) | DA ex %.2f (%.2f) dvsA %+.3f (%.3f) z=%.1f | EA ex %.2f (%.2f) dvsA %+.3f (%.3f) z=%.1f | NA pred %d\n", m, sum(ok), bias(M), bootse(M,bias,200), mean(ex,na.rm=T), sd(ex,na.rm=T)/sqrt(sum(!is.na(ex))), mean(d,na.rm=T), sd(d,na.rm=T)/sqrt(sum(!is.na(d))), mean(d,na.rm=T)/(sd(d,na.rm=T)/sqrt(sum(!is.na(d)))),
      mean(exE,na.rm=T), sd(exE,na.rm=T)/sqrt(sum(!is.na(exE))), mean(dE,na.rm=T), sd(dE,na.rm=T)/sqrt(sum(!is.na(dE))), mean(dE,na.rm=T)/(sd(dE,na.rm=T)/sqrt(sum(!is.na(dE)))), sum(is.na(ex)))) } }
