# (a) excess prediction error = a + b/n fitted to the saved simulation (results/sim2.rds); crossover n* of Mode B vs Mode A
options(width = 200); x <- readRDS("results/sim2.rds"); cells <- x$cells
ex <- function(i, m, col) { r <- x$res[[i]]; r <- r[sapply(r, is.list)]; ok <- !sapply(r, function(z) is.null(z[[m]])); 100 * mean(sapply(r[ok], function(z) z[[m]][col] / z$optimal[col]) - 1, na.rm = TRUE) }
out <- NULL
for (sc in unique(cells$scenario)) for (pp in unique(cells$pop[cells$scenario == sc])) for (col in c("rmse_DA", "rmse_EA")) { id <- which(cells$scenario == sc & cells$pop == pp); n <- cells$n[id]
  co <- sapply(c("PLS_modeA", "PLS_modeB", "BP_gsca", "BP_structural"), function(m) { y <- sapply(id, ex, m = m, col = col); f <- lm(y ~ I(1 / n)); c(coef(f), max(abs(resid(f)))) })
  out <- rbind(out, data.frame(scenario = sc, pop = pp, target = sub("rmse_", "", col), a_A = co[1, 1], b_A = co[2, 1], a_B = co[1, 2], b_B = co[2, 2], maxres = max(co[3, 1:2]),
     n_star_B_vs_A = (co[2, 2] - co[2, 1]) / (co[1, 1] - co[1, 2]), a_gsca = co[1, 3], b_gsca = co[2, 3], n_star_struct_vs_gsca = (co[2, 4] - co[2, 3]) / (co[1, 3] - co[1, 4]))) }
print(cbind(out[, 1:3], round(out[, -(1:3)], 3)), row.names = FALSE)
