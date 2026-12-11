# Estimating the ECSI model by backpropagation and gradient descent,
# and comparing the result with PLS.
#
# The ECSI path model is written as a small "structured" neural network:
#
#   indicators --(outer weights W)--> construct scores --(paths B)--> construct scores
#                                            |
#                                            +--(loadings L)--> reconstructed indicators
#
# Only the connections allowed by the measurement and structural models exist
# (all others are masked to zero), and every construct score is standardized,
# exactly as in PLS. What differs from PLS is HOW the parameters are found:
#
#   PLS      : alternates inner/outer approximations until the weights stop
#              changing. Mode A PLS does not minimize one single loss function.
#   Backprop : states ONE explicit loss function, computes its gradient with
#              respect to every parameter by the chain rule (backpropagation),
#              and walks downhill (gradient descent).
#
# Two loss functions are demonstrated:
#
#   "structural" : sum of unexplained variance of the endogenous constructs,
#                  i.e. minimize sum(1 - R^2). Only W and B are trained.
#   "gsca"       : structural loss + indicator reconstruction loss,
#                  i.e. the global least-squares criterion of Generalized
#                  Structured Component Analysis (Hwang & Takane, 2004).
#                  W, B and L are trained.
#
# Everything is written in base R so each step of the backward pass is visible.

library(seminr)

# 1. Specify and estimate the ECSI model with PLS (the benchmark) ----
mobi_mm <- constructs(
  composite("Image",        multi_items("IMAG", 1:5)),
  composite("Expectation",  multi_items("CUEX", 1:3)),
  composite("Quality",      multi_items("PERQ", 1:7)),
  composite("Value",        multi_items("PERV", 1:2)),
  composite("Satisfaction", multi_items("CUSA", 1:3)),
  composite("Complaints",   single_item("CUSCO")),
  composite("Loyalty",      multi_items("CUSL", 1:3))
)

mobi_sm <- relationships(
  paths(from = "Image",        to = c("Expectation", "Satisfaction", "Loyalty")),
  paths(from = "Expectation",  to = c("Quality", "Value", "Satisfaction")),
  paths(from = "Quality",      to = c("Value", "Satisfaction")),
  paths(from = "Value",        to = c("Satisfaction")),
  paths(from = "Satisfaction", to = c("Complaints", "Loyalty")),
  paths(from = "Complaints",   to = "Loyalty")
)

mobi_pls <- estimate_pls(data = mobi,
                         measurement_model = mobi_mm,
                         structural_model  = mobi_sm)

# The same model with Mode B (regression) outer weights, as a second benchmark
mobi_mm_B <- constructs(
  composite("Image",        multi_items("IMAG", 1:5), weights = mode_B),
  composite("Expectation",  multi_items("CUEX", 1:3), weights = mode_B),
  composite("Quality",      multi_items("PERQ", 1:7), weights = mode_B),
  composite("Value",        multi_items("PERV", 1:2), weights = mode_B),
  composite("Satisfaction", multi_items("CUSA", 1:3), weights = mode_B),
  composite("Complaints",   single_item("CUSCO")),
  composite("Loyalty",      multi_items("CUSL", 1:3), weights = mode_B)
)

mobi_pls_B <- estimate_pls(data = mobi,
                           measurement_model = mobi_mm_B,
                           structural_model  = mobi_sm)

# 2. The SEM as a network: forward pass, loss and backward pass ----

# Describes the network: standardized data plus the two masks that say which
# connections exist. The masks are read off the estimated PLS model so that
# both estimators fit exactly the same specification.
sem_network <- function(pls_model) {
  items      <- rownames(pls_model$outer_weights)
  constructs <- colnames(pls_model$outer_weights)

  # mm_mask[item, construct] is TRUE if the item measures the construct
  mm_mask <- pls_model$outer_weights != 0

  # sm_mask[source, target] is TRUE if there is a path source -> target
  sm_mask <- matrix(FALSE, length(constructs), length(constructs),
                    dimnames = list(constructs, constructs))
  sm <- pls_model$smMatrix
  sm_mask[cbind(sm[, "source"], sm[, "target"])] <- TRUE

  list(X = scale(as.matrix(pls_model$data[, items])),
       mm_mask = mm_mask,
       sm_mask = sm_mask,
       endogenous = colnames(sm_mask)[colSums(sm_mask) > 0])
}

# Forward pass: parameters -> construct scores -> residuals -> loss
#   par$W : items x constructs outer weights
#   par$B : constructs x constructs path coefficients (B[source, target])
#   par$L : items x constructs loadings (used by the measurement loss only)
forward <- function(par, net, structural = 1, measurement = 1) {
  n <- nrow(net$X)
  raw    <- net$X %*% par$W                       # unstandardized composites
  sds    <- apply(raw, 2, stats::sd)
  scores <- sweep(raw, 2, sds, "/")               # standardized construct scores

  endo     <- net$endogenous
  resid_sm <- scores[, endo, drop = FALSE] - (scores %*% par$B)[, endo, drop = FALSE]
  resid_mm <- net$X - scores %*% t(par$L)

  loss_sm <- sum(resid_sm^2) / (n - 1)            # = sum(1 - R^2) at the best B
  loss_mm <- sum(resid_mm^2) / (n - 1)            # = sum(1 - loading^2) at the best L

  list(loss = structural * loss_sm + measurement * loss_mm,
       loss_sm = loss_sm, loss_mm = loss_mm,
       raw = raw, sds = sds, scores = scores,
       resid_sm = resid_sm, resid_mm = resid_mm)
}

# Backward pass: the chain rule applied layer by layer, from the loss back to
# the outer weights. Returns d(loss)/d(parameter) for every parameter.
backward <- function(par, net, fwd, structural = 1, measurement = 1) {
  n    <- nrow(net$X)
  endo <- net$endogenous

  # (a) loss -> residuals
  d_resid_sm <- 2 * structural  * fwd$resid_sm / (n - 1)
  d_resid_mm <- 2 * measurement * fwd$resid_mm / (n - 1)

  # (b) structural residual = score - predicted score
  d_pred <- matrix(0, n, ncol(fwd$scores), dimnames = dimnames(fwd$scores))
  d_pred[, endo] <- -d_resid_sm
  d_B <- t(fwd$scores) %*% d_pred                 # predicted = scores %*% B

  # (c) measurement residual = X - scores %*% t(L)
  d_L <- -t(d_resid_mm) %*% fwd$scores

  # (d) everything that flows back into the construct scores:
  #     as an outcome, as a predictor, and as the source of its indicators
  d_scores <- -d_pred + d_pred %*% t(par$B) - d_resid_mm %*% par$L

  # (e) through the standardization: score = raw / sd(raw)
  proj  <- colSums(fwd$scores * d_scores) / (n - 1)
  d_raw <- sweep(d_scores - sweep(fwd$scores, 2, proj, "*"), 2, fwd$sds, "/")

  # (f) raw composite = X %*% W
  d_W <- t(net$X) %*% d_raw

  # Masked connections do not exist, so they receive no gradient
  list(W = d_W * net$mm_mask, B = d_B * net$sm_mask, L = d_L * net$mm_mask)
}

# 3. Gradient descent ----

# Starting values: equal weights (as PLS does) or random positive weights;
# paths and loadings start at zero.
initial_parameters <- function(net, random = FALSE) {
  W <- net$mm_mask * 1
  if (random) W <- W * stats::runif(length(W), 0.1, 1)
  list(W = W, B = net$sm_mask * 0, L = net$mm_mask * 0)
}

# Orients each construct so its weights sum positive, and rescales the weights
# so they produce unit-variance scores (the form in which PLS reports them).
standardize_parameters <- function(par, net) {
  fwd   <- forward(par, net)
  signs <- sign(colSums(par$W))
  par$W <- sweep(par$W, 2, signs / fwd$sds, "*")
  par$L <- sweep(par$L, 2, signs, "*")
  par$B <- par$B * outer(signs, signs)
  par
}

# Trains the network by plain gradient descent:
#   parameter <- parameter - learning_rate * gradient
# `structural` and `measurement` weight the two loss terms. Training stops when
# the largest gradient falls below `tolerance` (the loss surface is flat).
estimate_backprop <- function(net, structural = 1, measurement = 1,
                              learning_rate = 0.05, max_epochs = 20000,
                              tolerance = 1e-7, random_start = FALSE) {
  par   <- initial_parameters(net, random = random_start)
  trace <- numeric(0)

  for (epoch in seq_len(max_epochs)) {
    fwd  <- forward(par, net, structural, measurement)
    grad <- backward(par, net, fwd, structural, measurement)
    trace[epoch] <- fwd$loss

    if (max(abs(unlist(grad))) < tolerance) break

    for (p in names(par)) par[[p]] <- par[[p]] - learning_rate * grad[[p]]
    # The loss does not depend on the length of a weight vector, so keep each
    # at unit-variance scale to stop the lengths drifting during training
    par$W <- sweep(par$W, 2, forward(par, net)$sds, "/")
  }

  par <- standardize_parameters(par, net)
  fwd <- forward(par, net, structural, measurement)
  endo <- net$endogenous

  list(outer_weights    = par$W,
       outer_loadings   = stats::cor(net$X, fwd$scores) * net$mm_mask,
       path_coef        = par$B,
       construct_scores = fwd$scores,
       rSquared         = 1 - colSums(fwd$resid_sm^2) / (nrow(net$X) - 1),
       loss = fwd$loss, loss_trace = trace, epochs = epoch,
       converged = epoch < max_epochs,
       max_gradient = max(abs(unlist(backward(par, net, fwd, structural, measurement)))))
}

mobi_net <- sem_network(mobi_pls)

# 4. Check the backward pass against numerical differentiation ----
# Before trusting gradient descent, confirm that the hand-written backward pass
# returns the true gradient: nudge each parameter by a tiny amount, see how the
# loss changes, and compare with what backpropagation says.
gradient_check <- function(net, h = 1e-6) {
  set.seed(123)
  par <- initial_parameters(net, random = TRUE)
  par$B[net$sm_mask] <- stats::runif(sum(net$sm_mask), -0.5, 0.5)
  par$L[net$mm_mask] <- stats::runif(sum(net$mm_mask), -0.5, 0.5)
  masks <- list(W = net$mm_mask, B = net$sm_mask, L = net$mm_mask)

  analytic <- backward(par, net, forward(par, net))
  sapply(names(par), function(p) {
    numeric_grad <- sapply(which(masks[[p]]), function(i) {
      up <- down <- par
      up[[p]][i]   <- up[[p]][i] + h
      down[[p]][i] <- down[[p]][i] - h
      (forward(up, net)$loss - forward(down, net)$loss) / (2 * h)
    })
    max(abs(numeric_grad - analytic[[p]][masks[[p]]]))
  })
}

# Largest difference between backprop and numerical gradients (should be ~0)
gradient_check(mobi_net)

# 5. Estimate the model by backprop + gradient descent ----

# Structural loss only: choose weights and paths to maximize the R^2 values
bp_structural <- estimate_backprop(mobi_net, structural = 1, measurement = 0)

# GSCA loss: also require each construct to reproduce its own indicators
bp_gsca <- estimate_backprop(mobi_net, structural = 1, measurement = 1)

# Did gradient descent converge, and how long did it take?
sapply(list(structural = bp_structural, gsca = bp_gsca),
       function(fit) c(epochs = fit$epochs, converged = fit$converged,
                       loss = fit$loss, max_gradient = fit$max_gradient))

# Does the answer depend on where gradient descent starts? Refit from 10
# random starting weights and report the spread of the final loss.
set.seed(123)
random_start_losses <- sapply(1:10, function(i) c(
  structural = estimate_backprop(mobi_net, 1, 0, random_start = TRUE)$loss,
  gsca       = estimate_backprop(mobi_net, 1, 1, random_start = TRUE)$loss))
apply(random_start_losses, 1, range)

# 6. Compare backprop with PLS ----
fits <- list(PLS_modeA     = mobi_pls,
             PLS_modeB     = mobi_pls_B,
             BP_structural = bp_structural,
             BP_gsca       = bp_gsca)

# Path coefficients, one row per structural path
path_names <- paste(mobi_pls$smMatrix[, "source"], "->", mobi_pls$smMatrix[, "target"])
path_index <- cbind(mobi_pls$smMatrix[, "source"], mobi_pls$smMatrix[, "target"])
path_table <- sapply(fits, function(fit) fit$path_coef[path_index])
rownames(path_table) <- path_names
round(path_table, 3)

# R^2 of the endogenous constructs
r2_table <- sapply(fits, function(fit) {
  if (is.matrix(fit$rSquared)) fit$rSquared["Rsq", mobi_net$endogenous]
  else fit$rSquared[mobi_net$endogenous]
})
round(rbind(r2_table, TOTAL = colSums(r2_table)), 3)

# Outer weights and loadings, one row per indicator
weight_table  <- sapply(fits, function(fit) fit$outer_weights[mobi_net$mm_mask])
loading_table <- sapply(fits, function(fit) fit$outer_loadings[mobi_net$mm_mask])
rownames(weight_table) <- rownames(loading_table) <-
  rownames(mobi_net$mm_mask)[row(mobi_net$mm_mask)[mobi_net$mm_mask]]
round(weight_table, 3)
round(loading_table, 3)

# How similar are the construct scores to those of PLS Mode A? (correlations)
round(sapply(fits, function(fit)
  diag(stats::cor(fit$construct_scores, mobi_pls$construct_scores))), 3)

# Score every solution on both loss functions. Each backprop solution should
# be the best on the criterion it was trained for; PLS optimizes neither.
loss_table <- sapply(fits, function(fit) {
  W <- fit$outer_weights
  scores <- mobi_net$X %*% W
  par <- list(W = W,
              B = fit$path_coef,
              L = stats::cor(mobi_net$X, scores) * mobi_net$mm_mask)
  fwd <- forward(par, mobi_net)
  c(structural_loss = fwd$loss_sm, measurement_loss = fwd$loss_mm,
    gsca_loss = fwd$loss_sm + fwd$loss_mm)
})
round(loss_table, 4)

# 7. Plots ----
old_par <- graphics::par(mfrow = c(1, 2))

# Learning curves: loss above its final value, by epoch
plot(bp_gsca$loss_trace - min(bp_gsca$loss_trace) + 1e-12, type = "l", log = "xy",
     xlab = "Epoch", ylab = "Loss minus final loss",
     main = "Gradient descent learning curves")
graphics::lines(bp_structural$loss_trace - min(bp_structural$loss_trace) + 1e-12, lty = 2)
graphics::legend("bottomleft", c("GSCA loss", "Structural loss"), lty = 1:2, bty = "n")

# Path coefficients: backprop against PLS Mode A
plot(path_table[, "PLS_modeA"], path_table[, "BP_gsca"], pch = 19,
     xlab = "PLS Mode A path coefficient", ylab = "Backprop path coefficient",
     main = "Paths: backprop vs PLS")
graphics::points(path_table[, "PLS_modeA"], path_table[, "BP_structural"], pch = 1)
graphics::abline(0, 1, lty = 3)
graphics::legend("topleft", c("GSCA loss", "Structural loss"), pch = c(19, 1), bty = "n")

graphics::par(old_par)
