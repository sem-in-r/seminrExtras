options(width=200); source("harness.R"); source("losses2.R")
for (nm in c("mobi","corp")) { d <- if (nm=="mobi") mobi else corp_rep; mm <- if (nm=="mobi") mobi_mms[[1]] else corp_rep_mms[[1]]; sm <- if (nm=="mobi") mobi_sm else corp_rep_sm
  net <- sem_network(suppressMessages(estimate_pls(d, mm, sm)))
  for (l in list(gsca_EA=loss_gsca_EA(), meas_EA=loss_meas_EA(), gsca_DA=loss_gsca_DA())) print(signif(numeric_gradient_error2(net, l), 3))
  t0 <- Sys.time(); f <- train2(net, loss_gsca_EA()); cat(nm, "gsca_EA epochs", f$epochs, "conv", f$converged, "loss", f$loss, "sec", round(difftime(Sys.time(), t0, units="secs"),1), "\n")
  g <- train(net, loss_sum(list(loss_structural(), loss_measurement()))); cat("max |B - B_gsca|", max(abs(f$B - g$B)), "\n")
  # different starts
  set.seed(1); ls <- sapply(1:6, function(i) { s <- start2(net); s$W <- s$W * runif(length(s$W), .2, 1.5); s$B <- net$sm_mask * runif(length(s$B), -.3, .5); train2(net, loss_gsca_EA(), start = s)$loss }); cat("losses from 6 random starts:", format(ls, digits = 10), "\n")
  t0 <- Sys.time(); f <- train2(net, loss_meas_EA()); cat(nm, "meas_EA epochs", f$epochs, "conv", f$converged, "loss", f$loss, "sec", round(difftime(Sys.time(), t0, units="secs"),1), "\n") }
