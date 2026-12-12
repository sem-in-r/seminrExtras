# Is the unmeasured construct of hidden.R the same thing as a higher-order construct (HOC)?
# Compare it with seminr's two-stage HOC of the four drivers (formative Mode B and correlation-weight Mode A).
options(width = 200); source("factor_losses.R"); src <- readLines("hidden.R"); eval(parse(text = src[grep("^hidden_fit <- ", src):(grep("^fit_hidden <- ", src))]))
gsca <- loss_sum(list(loss_structural(), loss_measurement())); from <- c("QUAL", "PERF", "CSOR", "ATTR"); to <- c("COMP", "LIKE")
net <- sem_network(suppressMessages(estimate_pls(corp_rep, corp_rep_mms[[1]], corp_rep_sm)))
h <- hidden_fit(net, gsca, from, to); hs <- hidden_fit(net, loss_structural(), from, to)
hoc <- function(w) { mm <- constructs(
    composite("QUAL", multi_items("qual_", 1:8), weights = mode_B), composite("PERF", multi_items("perf_", 1:5), weights = mode_B),
    composite("CSOR", multi_items("csor_", 1:5), weights = mode_B), composite("ATTR", multi_items("attr_", 1:3), weights = mode_B),
    higher_composite("REP", dimensions = from, method = two_stage, weights = w),
    composite("COMP", multi_items("comp_", 1:3)), composite("LIKE", multi_items("like_", 1:3)),
    composite("CUSA", single_item("cusa")), composite("CUSL", multi_items("cusl_", 1:3)))
  sm <- relationships(paths("REP", to), paths(to, c("CUSA", "CUSL")), paths("CUSA", "CUSL"))
  suppressMessages(estimate_pls(corp_rep, mm, sm)) }
mB <- hoc(mode_B); mA <- hoc(mode_A)
sc <- cbind(hidden_composite_backprop = h$hidden, hidden_structural_loss = hs$hidden, HOC_modeB = mB$construct_scores[, "REP"], HOC_modeA = mA$construct_scores[, "REP"],
            equal_weight_drivers = rowSums(scale(net$X %*% h$W)[, from]))
cat("correlations between the learned scores\n"); print(round(cor(sc), 3))
cat("\nweights / paths from the four drivers into the construct (rescaled to sum to 1 for comparison)\n")
w <- rbind(hidden_composite_backprop = h$paths_in, hidden_structural_loss = hs$paths_in, HOC_modeB = mB$outer_weights[from, "REP"], HOC_modeA = mA$outer_weights[from, "REP"]); print(round(w / rowSums(w), 3))
cat("\npaths out and R2\n"); print(round(rbind(
  hidden_composite_backprop = c(h$paths_out, R2 = h$paths_out^2), hidden_structural_loss = c(hs$paths_out, R2 = hs$paths_out^2),
  HOC_modeB = c(mB$path_coef["REP", to], R2 = mB$rSquared["Rsq", to]), HOC_modeA = c(mA$path_coef["REP", to], R2 = mA$rSquared["Rsq", to])), 3))
