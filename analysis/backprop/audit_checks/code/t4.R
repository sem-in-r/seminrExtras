source("factor_losses.R"); source("sim_population.R")
pop <- population("omitted_path", "factor"); set.seed(3); d <- draw(pop, 200); s <- cb_setup(suppressMessages(estimate_pls(d, mmA, sm))); s$Sm <- pop$Sig
for (ty in c("ML","ULS")) { o <- optim(cb_start(s), cb_loss, cb_grad, s = s, type = ty, method = "BFGS", control = list(maxit = 5000, reltol = 1e-14)); cat(ty, "population pseudo-true std paths:", round(cb_std_paths(o$par, s), 3), " F=", signif(o$value,3), "\n") }
cat("reference used as truth:", round(pop$truth, 3), "\n")
