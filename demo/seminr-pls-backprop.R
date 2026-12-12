# Estimating PLS path models by backpropagation and gradient descent, and
# comparing the estimates, predictions and overfitting with PLS and CB-SEM.
# Applied to the ECSI (mobi) model and to the corporate reputation model.
#
# A path model is written as a small "structured" neural network:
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
#
# The estimators are then compared on two questions: how different are the
# parameter estimates, and which estimator predicts best and overfits most.
# PLS (in several weighting modes), the two backprop fits and CB-SEM estimated
# by lavaan, plus a linear-regression benchmark, predict the indicators of the
# endogenous constructs in-sample and under repeated k-fold cross-validation.
# Prediction is evaluated at the indicator level and at the construct level,
# with a separate comparison for each outcome (endogenous construct).
#
# Finally every method is bootstrapped on the same resamples, to compare the
# standard errors of the estimates and the stability of each construct.
#
# Sections 1-5 define the machinery; sections 6 and 7 apply it to the two
# models. The whole demo takes several minutes; lower `nboot` to shorten it.

library(seminr)

# 1. The SEM as a network: forward pass, loss and backward pass ----

# Describes the network: standardized data plus the two masks that say which
# connections exist. The masks are read off the estimated PLS model so that
# every estimator fits exactly the same specification.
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
       endogenous = colnames(sm_mask)[colSums(sm_mask) > 0],
       smMatrix = sm,
       meanData = pls_model$meanData[items],
       sdData   = pls_model$sdData[items])
}

# Standard deviation of each composite (the indicators in net$X are centered)
composite_sds <- function(W, net) {
  sqrt(colSums((net$X %*% W)^2) / (nrow(net$X) - 1))
}

# Forward pass: parameters -> construct scores -> residuals -> loss
#   par$W : items x constructs outer weights
#   par$B : constructs x constructs path coefficients (B[source, target])
#   par$L : items x constructs loadings (used by the measurement loss only)
forward <- function(par, net, structural = 1, measurement = 1) {
  n <- nrow(net$X)
  raw    <- net$X %*% par$W                       # unstandardized composites
  sds    <- composite_sds(par$W, net)
  scores <- raw / rep(sds, each = n)              # standardized construct scores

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
  d_raw <- (d_scores - fwd$scores * rep(proj, each = n)) / rep(fwd$sds, each = n)

  # (f) raw composite = X %*% W
  d_W <- t(net$X) %*% d_raw

  # Masked connections do not exist, so they receive no gradient
  list(W = d_W * net$mm_mask, B = d_B * net$sm_mask, L = d_L * net$mm_mask)
}

# 2. Gradient descent ----

# Starting values: equal weights (as PLS does) or random positive weights;
# paths and loadings start at zero.
initial_parameters <- function(net, random = FALSE) {
  W <- net$mm_mask * 1
  if (random) W <- W * stats::runif(length(W), 0.1, 1)
  list(W = W, B = net$sm_mask * 0, L = net$mm_mask * 0)
}

# Orients each construct so its loadings sum positive, and rescales the weights
# so they produce unit-variance scores (the form in which PLS reports them).
standardize_parameters <- function(par, net) {
  signs <- sign(colSums(stats::cor(net$X, net$X %*% par$W) * net$mm_mask))
  par$W <- sweep(par$W, 2, signs / composite_sds(par$W, net), "*")
  par$L <- sweep(par$L, 2, signs, "*")
  par$B <- par$B * outer(signs, signs)
  par
}

# Trains the network by gradient descent with momentum:
#   velocity  <- momentum * velocity - learning_rate * gradient
#   parameter <- parameter + velocity
# momentum = 0 is plain gradient descent; 0.9 reaches the same solution in far
# fewer epochs when indicators are highly correlated (formative blocks).
# `structural` and `measurement` weight the two loss terms. Training stops when
# the largest gradient falls below `tolerance` (the loss surface is flat).
estimate_backprop <- function(net, structural = 1, measurement = 1,
                              learning_rate = 0.05, momentum = 0.9,
                              max_epochs = 20000, tolerance = 1e-7,
                              random_start = FALSE) {
  par      <- initial_parameters(net, random = random_start)
  velocity <- lapply(par, function(x) x * 0)
  trace    <- numeric(0)

  for (epoch in seq_len(max_epochs)) {
    fwd  <- forward(par, net, structural, measurement)
    grad <- backward(par, net, fwd, structural, measurement)
    trace[epoch] <- fwd$loss

    if (max(abs(unlist(grad))) < tolerance) break

    for (p in names(par)) {
      velocity[[p]] <- momentum * velocity[[p]] - learning_rate * grad[[p]]
      par[[p]] <- par[[p]] + velocity[[p]]
    }
    # The loss does not depend on the length of a weight vector, so keep each
    # at unit-variance scale to stop the lengths drifting during training
    par$W <- par$W / rep(composite_sds(par$W, net), each = nrow(par$W))
  }

  par <- standardize_parameters(par, net)
  fwd <- forward(par, net, structural, measurement)
  endo <- net$endogenous

  list(outer_weights    = par$W,
       outer_loadings   = stats::cor(net$X, fwd$scores) * net$mm_mask,
       path_coef        = par$B,
       construct_scores = fwd$scores,
       rSquared         = 1 - colSums(fwd$resid_sm^2) / (nrow(net$X) - 1),
       smMatrix = net$smMatrix, meanData = net$meanData, sdData = net$sdData,
       loss = fwd$loss, loss_trace = trace, epochs = epoch,
       converged = epoch < max_epochs,
       max_gradient = max(abs(unlist(backward(par, net, fwd, structural, measurement)))))
}

# 3. Estimating every method on one sample ----

# Fits PLS under each of the given measurement models, both backprop losses,
# CB-SEM (the first measurement model with all constructs made reflective) and
# keeps the data for the linear-regression benchmark.
estimate_all_methods <- function(data, measurement_models, structural_model,
                                 cbsem_arguments = list()) {
  pls <- lapply(measurement_models, function(measurement_model)
    suppressMessages(estimate_pls(data, measurement_model, structural_model)))
  net <- sem_network(pls[[1]])
  # seminr raises lavaan warnings (e.g. non-convergence) as errors
  cbsem <- tryCatch(suppressMessages(do.call(estimate_cbsem, c(
    list(data, as.reflective(measurement_models[[1]]), structural_model),
    cbsem_arguments))), error = function(e) NULL)
  c(pls,
    list(BP_structural = estimate_backprop(net, structural = 1, measurement = 0),
         BP_gsca       = estimate_backprop(net, structural = 1, measurement = 1),
         CBSEM = cbsem,
         LM    = list(train_data = data, net = net)))
}

is_composite <- function(fit) !is.null(fit$outer_weights)   # PLS and backprop

# Checks that backprop can be trusted on this model:
# - the hand-written backward pass against numerical differentiation (nudge
#   each parameter by a tiny amount and see how the loss changes);
# - whether gradient descent converged;
# - whether 10 random starting points all reach the same final loss.
check_backprop <- function(fits, h = 1e-6) {
  net   <- sem_network(fits[[1]])
  masks <- list(W = net$mm_mask, B = net$sm_mask, L = net$mm_mask)
  par   <- initial_parameters(net, random = TRUE)
  par$B[net$sm_mask] <- stats::runif(sum(net$sm_mask), -0.5, 0.5)
  par$L[net$mm_mask] <- stats::runif(sum(net$mm_mask), -0.5, 0.5)
  analytic <- backward(par, net, forward(par, net))
  gradient_error <- sapply(names(par), function(p) {
    numeric_gradient <- sapply(which(masks[[p]]), function(i) {
      up <- down <- par
      up[[p]][i]   <- up[[p]][i] + h
      down[[p]][i] <- down[[p]][i] - h
      (forward(up, net)$loss - forward(down, net)$loss) / (2 * h)
    })
    max(abs(numeric_gradient - analytic[[p]][masks[[p]]]))
  })

  bp <- fits[c("BP_structural", "BP_gsca")]
  random_start_loss <- sapply(1:10, function(i) c(
    BP_structural = estimate_backprop(net, 1, 0, random_start = TRUE)$loss,
    BP_gsca       = estimate_backprop(net, 1, 1, random_start = TRUE)$loss))

  list(max_gradient_error = gradient_error,
       convergence = sapply(bp, function(fit) c(
         epochs = fit$epochs, converged = fit$converged,
         loss = fit$loss, max_gradient = fit$max_gradient)),
       random_start_loss_range = apply(random_start_loss, 1, range))
}

# Collects the parameter estimates of all methods into comparison tables
compare_estimates <- function(fits) {
  net        <- sem_network(fits[[1]])
  composites <- fits[sapply(fits, is_composite)]
  cbsem      <- fits$CBSEM
  mask       <- net$mm_mask

  # Path coefficients, one row per structural path (CB-SEM: standardized)
  path_index <- cbind(net$smMatrix[, "source"], net$smMatrix[, "target"])
  paths <- sapply(composites, function(fit) fit$path_coef[path_index])
  if (!is.null(cbsem)) paths <- cbind(paths, CBSEM = cbsem$path_coef[path_index])
  rownames(paths) <- paste(path_index[, 1], "->", path_index[, 2])

  # R^2 of the endogenous constructs
  r_squared <- sapply(composites, function(fit) {
    if (is.matrix(fit$rSquared)) fit$rSquared["Rsq", net$endogenous]
    else fit$rSquared[net$endogenous]
  })
  if (!is.null(cbsem)) r_squared <- cbind(r_squared, CBSEM = lavaan::lavInspect(
    cbsem$lavaan_output, "r2")[net$endogenous])
  r_squared <- rbind(r_squared, TOTAL = colSums(r_squared))

  # Outer weights and loadings, one row per indicator
  # (CB-SEM has standardized factor loadings but no outer weights)
  weights  <- sapply(composites, function(fit) fit$outer_weights[mask])
  loadings <- sapply(composites, function(fit) fit$outer_loadings[mask])
  if (!is.null(cbsem)) loadings <- cbind(loadings, CBSEM = cbsem$factor_loadings[
    rownames(mask), colnames(mask)][mask])
  rownames(weights) <- rownames(loadings) <- rownames(mask)[row(mask)[mask]]

  # Correlation of each method's construct scores with those of the first method
  score_correlations <- sapply(composites, function(fit)
    diag(stats::cor(fit$construct_scores, composites[[1]]$construct_scores)))

  # Every composite solution scored on both loss functions. Each backprop
  # solution should be the best on the criterion it was trained for.
  losses <- sapply(composites, function(fit) {
    par <- list(W = fit$outer_weights, B = fit$path_coef,
                L = stats::cor(net$X, net$X %*% fit$outer_weights) * mask)
    fwd <- forward(par, net)
    c(structural_loss = fwd$loss_sm, measurement_loss = fwd$loss_mm,
      gsca_loss = fwd$loss_sm + fwd$loss_mm)
  })

  result <- list(mm_mask = mask,
                 paths = paths, r_squared = r_squared, weights = weights,
                 loadings = loadings, score_correlations = score_correlations,
                 losses = losses,
                 composite_correlations = stats::cor(composites[[1]]$construct_scores))
  if (!is.null(cbsem)) {
    # Correlations between the latent factors (corrected for measurement
    # error), and the global fit of the common-factor model
    result$cbsem_factor_correlations <- unclass(
      lavaan::lavInspect(cbsem$lavaan_output, "cor.lv"))
    result$cbsem_fit <- lavaan::fitMeasures(
      cbsem$lavaan_output, c("chisq.scaled", "df", "pvalue.scaled", "cfi.robust",
                             "tli.robust", "rmsea.robust", "srmr"))
  }
  result
}

# 4. Predictive performance and overfitting ----
# Every method predicts the indicators of the endogenous constructs, on their
# original scale, under seminr's two prediction techniques:
#   DA (direct antecedents)  : each construct is predicted from the observed
#                              indicators of the constructs pointing at it
#   EA (earliest antecedents): everything is predicted from the indicators of
#                              the exogenous constructs alone
# In-sample error  : fit on all cases, predict the same cases.
# Out-of-sample    : repeated k-fold cross-validation; each case is predicted
#                    by a model that never saw it.
# Overfit          : how much worse the out-of-sample error is than in-sample.
techniques <- list(DA = predict_DA, EA = predict_EA)

items_of <- function(net, constructs) {
  rownames(net$mm_mask)[rowSums(net$mm_mask[, constructs, drop = FALSE]) > 0]
}

# Composite-based fits (PLS and backprop) all predict the same way:
# indicators -> construct scores -> predicted scores -> predicted indicators.
# `actual` are the construct scores computed from a case's own indicators;
# `predicted` are the scores predicted from its antecedents.
predict_scores <- function(fit, test_data, technique) {
  items  <- rownames(fit$outer_weights)
  X      <- sweep(sweep(as.matrix(test_data[, items]), 2, fit$meanData[items]),
                  2, fit$sdData[items], "/")
  actual <- X %*% fit$outer_weights
  list(actual = actual,
       predicted = techniques[[technique]](fit$smMatrix, fit$path_coef, actual))
}

predict_composite <- function(fit, test_data, technique) {
  items     <- rownames(fit$outer_weights)
  predicted <- predict_scores(fit, test_data, technique)$predicted %*% t(fit$outer_loadings)
  sweep(sweep(predicted, 2, fit$sdData[items], "*"), 2, fit$meanData[items], "+")
}

# Linear-regression benchmark (as in PLSpredict): regress each endogenous
# indicator directly on the predictor indicators, ignoring the constructs
predict_lm <- function(fit, test_data, technique) {
  net       <- fit$net
  exogenous <- setdiff(colnames(net$sm_mask), net$endogenous)
  predicted <- as.matrix(test_data[, rownames(net$mm_mask)])
  for (construct in net$endogenous) {
    predictors <- if (technique == "DA") names(which(net$sm_mask[, construct])) else exogenous
    x <- items_of(net, predictors)
    y <- items_of(net, construct)
    coefs <- stats::lm.fit(cbind(1, as.matrix(fit$train_data[, x])),
                           as.matrix(fit$train_data[, y]))$coefficients
    predicted[, y] <- cbind(1, as.matrix(test_data[, x])) %*% coefs
  }
  predicted
}

# Prediction errors (actual - predicted) of one method for the given
# indicators; NA if the method has no usable fit.
# CB-SEM is predicted by seminr's predict() method for CB-SEM models.
prediction_errors <- function(fit, test_data, technique, items) {
  predicted <- tryCatch(
    if (is.null(fit)) NULL
    else if (inherits(fit, "cbsem_model"))
      predict(fit, test_data, techniques[[technique]])$predicted_items
    else if (is_composite(fit)) predict_composite(fit, test_data, technique)
    else predict_lm(fit, test_data, technique),
    error = function(e) NULL)
  if (is.null(predicted)) return(NA)
  as.matrix(test_data[, items]) - predicted[, items]
}

# Construct-level evaluation uses two different targets for each outcome
# (endogenous construct):
#
#   Scale score : the plain mean of the outcome's indicators, on their original
#                 scale. It is the same target for every method, so methods can
#                 be compared directly, including CB-SEM and the LM benchmark.
#                 A method's predicted scale score is the mean of its predicted
#                 indicators.
#   Own score   : the method's own weighted construct score. This is the
#                 quantity the structural model explains, so its in-sample
#                 value under DA is the model's R^2. Each method has a different
#                 target, and only composite methods (PLS, backprop) have one.
#
# Both are reported as predictive R^2: 1 - (squared prediction error) /
# (squared error of predicting the training-sample mean). Out-of-sample this is
# Q^2_predict: above 0 means the model beats the naive mean, and it can be
# negative. The gap between in-sample and out-of-sample R^2 is the overfit.
compare_predictions <- function(data, fits, measurement_models, structural_model,
                                folds = 10, reps = 3) {
  net        <- sem_network(fits[[1]])
  methods    <- names(fits)
  composites <- methods[sapply(fits, is_composite)]
  outcomes   <- net$endogenous
  items      <- items_of(net, outcomes)
  n          <- nrow(data)
  rmse       <- function(error) sqrt(mean(error^2, na.rm = TRUE))

  # seminr's own predict() and predict_composite() must agree for a PLS model
  predict_check <- max(abs(
    predict(fits[[1]], data, predict_DA)$predicted_items[, items] -
      predict_composite(fits[[1]], data, "DA")[, items]))

  # Indicator errors of every method, the naive (training mean) errors, and
  # the own-score actual values and errors of the composite methods, for the
  # cases in `test_data` predicted by the models in `method_fits`
  evaluate <- function(method_fits, train_data, test_data) {
    result <- list(
      items = array(NA, c(nrow(test_data), length(items), length(methods), 2),
                    dimnames = list(NULL, items, methods, names(techniques))),
      naive = sweep(as.matrix(test_data[, items]), 2, colMeans(train_data[, items])),
      own_actual = array(NA, c(nrow(test_data), length(outcomes), length(methods)),
                         dimnames = list(NULL, outcomes, methods)),
      own_error  = array(NA, c(nrow(test_data), length(outcomes), length(methods), 2),
                         dimnames = list(NULL, outcomes, methods, names(techniques))))
    for (method in methods) for (technique in names(techniques)) {
      result$items[, , method, technique] <-
        prediction_errors(method_fits[[method]], test_data, technique, items)
      if (method %in% composites) {
        scores <- predict_scores(method_fits[[method]], test_data, technique)
        result$own_actual[, , method] <- scores$actual[, outcomes]
        result$own_error[, , method, technique] <-
          (scores$actual - scores$predicted)[, outcomes]
      }
    }
    result
  }

  # In-sample: fit on all cases, predict the same cases
  in_sample <- evaluate(fits, data, data)

  # Out-of-sample: the same arrays with a last dimension for the repetition
  with_reps <- function(x) array(NA, c(dim(x), reps), dimnames = c(dimnames(x), list(NULL)))
  out_of_sample <- lapply(in_sample, with_reps)
  bp_converged  <- logical(0)
  for (rep in seq_len(reps)) {
    fold_of <- sample(rep(seq_len(folds), length.out = n))
    for (fold in seq_len(folds)) {
      test <- fold_of == fold
      # standard errors and test statistics are not needed for prediction
      fold_fits <- estimate_all_methods(
        data[!test, ], measurement_models, structural_model,
        cbsem_arguments = list(estimator = "ML", se = "none", test = "none"))
      bp_converged <- c(bp_converged, fold_fits$BP_structural$converged,
                        fold_fits$BP_gsca$converged)
      fold_result <- evaluate(fold_fits, data[!test, ], data[test, ])
      out_of_sample$items[test, , , , rep]     <- fold_result$items
      out_of_sample$naive[test, , rep]         <- fold_result$naive
      out_of_sample$own_actual[test, , , rep]  <- fold_result$own_actual
      out_of_sample$own_error[test, , , , rep] <- fold_result$own_error
    }
  }

  # A case is unscored in a repetition if any method could not predict it
  # (in practice: lavaan did not converge, or gave an inadmissible solution,
  # in that training sample). For a like-for-like comparison all methods are
  # scored only on the cases every method could predict. This favours the
  # failing method: its failures are dropped rather than penalised.
  rmse_all_cases <- t(apply(out_of_sample$items, c(3, 4), rmse))
  unscored <- apply(is.na(out_of_sample$items[, 1, , 1, , drop = FALSE]), c(1, 5), any)
  for (rep in seq_len(reps)) {
    out_of_sample$items[unscored[, rep], , , , rep]     <- NA
    out_of_sample$naive[unscored[, rep], , rep]         <- NA
    out_of_sample$own_actual[unscored[, rep], , , rep]  <- NA
    out_of_sample$own_error[unscored[, rep], , , , rep] <- NA
  }
  # In-sample statistics weight each case by the number of repetitions in
  # which it was scored out-of-sample, so both describe the same cases
  times_scored <- rowSums(!unscored)
  weighted_ss  <- function(error) colSums(times_scored * error^2)

  # --- Indicator level: RMSE over all endogenous indicators, and overfit ---
  rmse_table <- function(technique) {
    result <- data.frame(
      in_sample     = apply(in_sample$items[, , , technique], 3, function(error)
        sqrt(stats::weighted.mean(rowMeans(error^2), times_scored))),
      out_of_sample = apply(out_of_sample$items[, , , technique, ], 3, rmse))
    result$overfit_pct <- 100 * (result$out_of_sample / result$in_sample - 1)
    result
  }

  # Are the out-of-sample differences more than noise? A CVPAT-style paired
  # t-test of each method against the first: the loss of a case is its mean
  # squared prediction error over repetitions. A negative difference means
  # the method predicts better than the first method.
  paired_test <- function(case_loss) {
    t(apply(case_loss[, -1, drop = FALSE], 2, function(loss) {
      test <- stats::t.test(loss - case_loss[, 1])
      c(loss_difference = unname(test$estimate), t = unname(test$statistic),
        p_value = test$p.value)
    }))
  }
  loss_test <- function(technique) paired_test(
    apply(out_of_sample$items[, , , technique, ]^2, c(1, 3), mean, na.rm = TRUE))

  # --- Construct level: one row per outcome, one column per method ---
  # Error of the scale score = mean of the errors of the outcome's indicators
  to_scale_score <- function(item_errors) sapply(outcomes, function(outcome)
    rowMeans(item_errors[, items_of(net, outcome), drop = FALSE]))

  construct_tables <- function(technique) {
    # Scale score, in-sample
    naive_in <- weighted_ss(to_scale_score(in_sample$naive))
    scale_r2_in <- sapply(methods, function(method) 1 - weighted_ss(
      to_scale_score(in_sample$items[, , method, technique])) / naive_in)

    # Scale score, out-of-sample: squared errors [case, outcome, method, rep]
    scale_out <- array(NA, c(n, length(outcomes), length(methods), reps),
                       dimnames = list(NULL, outcomes, methods, NULL))
    naive_out <- array(NA, c(n, length(outcomes), reps))
    for (rep in seq_len(reps)) {
      naive_out[, , rep] <- to_scale_score(out_of_sample$naive[, , rep])^2
      for (method in methods) scale_out[, , method, rep] <-
          to_scale_score(out_of_sample$items[, , method, technique, rep])^2
    }
    scale_r2_out <- 1 - apply(scale_out, c(2, 3), sum, na.rm = TRUE) /
      apply(naive_out, 2, sum, na.rm = TRUE)

    # Paired test of each method against the first, separately for each outcome
    case_loss <- apply(scale_out, c(1, 2, 3), mean, na.rm = TRUE)
    p_values  <- t(sapply(outcomes, function(outcome)
      paired_test(case_loss[, outcome, ])[, "p_value"]))

    # Own score (composite methods only)
    own_r2_in <- sapply(composites, function(method)
      1 - weighted_ss(in_sample$own_error[, , method, technique]) /
        weighted_ss(in_sample$own_actual[, , method]))
    own_r2_out <- sapply(composites, function(method)
      1 - apply(out_of_sample$own_error[, , method, technique, ]^2, 2, sum, na.rm = TRUE) /
        apply(out_of_sample$own_actual[, , method, ]^2, 2, sum, na.rm = TRUE))

    list(scale_score_r2_in_sample     = scale_r2_in,
         scale_score_r2_out_of_sample = scale_r2_out,
         scale_score_r2_overfit       = scale_r2_in - scale_r2_out,
         scale_score_rmse_out_of_sample = sqrt(apply(scale_out, c(2, 3), mean, na.rm = TRUE)),
         scale_score_p_value_vs_first = p_values,
         own_score_r2_in_sample       = own_r2_in,
         own_score_r2_out_of_sample   = own_r2_out,
         own_score_r2_overfit         = own_r2_in - own_r2_out)
  }

  list(predict_check = predict_check,
       backprop_always_converged = all(bp_converged),
       share_unscored = mean(unscored),
       DA = rmse_table("DA"), EA = rmse_table("EA"),
       item_rmse_DA = apply(out_of_sample$items[, , , "DA", ], c(2, 3), rmse),
       loss_test_DA = loss_test("DA"), loss_test_EA = loss_test("EA"),
       rmse_all_cases = rmse_all_cases,
       constructs_DA = construct_tables("DA"), constructs_EA = construct_tables("EA"))
}

# Four panels: learning curves, backprop vs PLS paths, and in-sample against
# out-of-sample prediction error under each technique
plot_comparison <- function(fits, estimates, predictions, title) {
  old_par <- graphics::par(mfrow = c(2, 2), mar = c(7, 4, 3, 1), oma = c(0, 0, 2, 0))
  on.exit(graphics::par(old_par))

  # Learning curves: loss above its final value, by epoch
  curve_of <- function(fit) fit$loss_trace - min(fit$loss_trace) + 1e-12
  plot(curve_of(fits$BP_gsca), type = "l", log = "xy",
       xlim = c(1, max(fits$BP_gsca$epochs, fits$BP_structural$epochs)),
       xlab = "Epoch", ylab = "Loss minus final loss",
       main = "Gradient descent learning curves")
  graphics::lines(curve_of(fits$BP_structural), lty = 2)
  graphics::legend("bottomleft", c("GSCA loss", "Structural loss"), lty = 1:2, bty = "n")

  # Path coefficients: backprop against the first PLS model
  paths <- estimates$paths
  plot(paths[, 1], paths[, "BP_gsca"], pch = 19,
       ylim = range(paths[, c("BP_gsca", "BP_structural")]),
       xlab = paste(colnames(paths)[1], "path coefficient"),
       ylab = "Backprop path coefficient", main = "Paths: backprop vs PLS")
  graphics::points(paths[, 1], paths[, "BP_structural"], pch = 1)
  graphics::abline(0, 1, lty = 3)
  graphics::legend("topleft", c("GSCA loss", "Structural loss"), pch = c(19, 1), bty = "n")

  # The length of each vertical line is the overfit of that method.
  # (The axis does not start at zero, so that small differences are visible.)
  error_range <- range(predictions$DA[, 1:2], predictions$EA[, 1:2])
  for (technique in names(techniques)) {
    result <- predictions[[technique]]
    x <- seq_len(nrow(result))
    plot(x, result$out_of_sample, pch = 19, xaxt = "n", xlab = "",
         xlim = c(0.5, nrow(result) + 0.5),
         ylim = error_range + c(0, 0.15) * diff(error_range),
         ylab = "RMSE of endogenous indicators",
         main = paste("Prediction error:", technique))
    graphics::points(x, result$in_sample, pch = 1)
    graphics::segments(x, result$in_sample, x, result$out_of_sample)
    graphics::axis(1, at = x, labels = rownames(result), las = 2, cex.axis = 0.8)
    graphics::legend("top", c("Out-of-sample", "In-sample"), pch = c(19, 1),
                     horiz = TRUE, bty = "n")
  }
  graphics::mtext(title, outer = TRUE, font = 2)
}

# Construct-level comparison: out-of-sample R^2 of each outcome's scale score,
# shown as the difference from the first method so that small gaps are visible.
# Above the dotted line = predicts that outcome better than the first method.
plot_outcomes <- function(predictions, title) {
  old_par <- graphics::par(mfrow = c(1, 2), mar = c(7, 4, 3, 1), oma = c(0, 0, 2, 0))
  on.exit(graphics::par(old_par))
  for (technique in names(techniques)) {
    r2 <- predictions[[paste0("constructs_", technique)]]$scale_score_r2_out_of_sample
    difference <- r2[, -1, drop = FALSE] - r2[, 1]
    x <- seq_len(nrow(difference))
    graphics::matplot(x, difference, type = "p", col = "black",
                      pch = seq_len(ncol(difference)), xaxt = "n", xlab = "",
                      xlim = c(0.5, nrow(difference) + 0.5),
                      ylab = paste("Out-of-sample R^2 minus", colnames(r2)[1]),
                      main = paste("Outcome prediction:", technique))
    graphics::abline(h = 0, lty = 3)
    graphics::axis(1, at = x, labels = rownames(difference), las = 2, cex.axis = 0.8)
    graphics::legend("bottomleft", colnames(difference), pch = seq_len(ncol(difference)),
                     bty = "n", cex = 0.8)
  }
  graphics::mtext(title, outer = TRUE, font = 2)
}

# 5. Bootstrap standard errors ----
# Every method is re-estimated on the same bootstrap resamples (cases drawn
# with replacement), so their standard errors can be compared like for like.
# The standard error of a parameter is the standard deviation of its
# bootstrap estimates. The resamples are drawn first (so results do not depend
# on `cores`) and then estimated in parallel; forked parallelism is not
# available on Windows, where the resamples are estimated one after another.
bootstrap_methods <- function(data, fits, measurement_models, structural_model,
                              nboot = 200,
                              cores = min(4, parallel::detectCores())) {
  if (.Platform$OS.type == "windows") cores <- 1
  net  <- sem_network(fits[[1]])
  mask <- net$mm_mask
  path_index <- cbind(net$smMatrix[, "source"], net$smMatrix[, "target"])
  methods    <- setdiff(names(fits), "LM")     # LM has no model parameters
  composites <- methods[sapply(fits[methods], is_composite)]
  item_names <- rownames(mask)[row(mask)[mask]]
  path_names <- paste(path_index[, 1], "->", path_index[, 2])

  loadings_of <- function(fit) {
    if (is_composite(fit)) fit$outer_loadings[mask]
    else fit$factor_loadings[rownames(mask), colnames(mask)][mask]
  }
  estimates_of <- function(method_fits) list(
    paths    = sapply(methods, function(method) if (is.null(method_fits[[method]]))
      rep(NA, nrow(path_index)) else method_fits[[method]]$path_coef[path_index]),
    weights  = sapply(composites, function(method) method_fits[[method]]$outer_weights[mask]),
    loadings = sapply(methods, function(method) if (is.null(method_fits[[method]]))
      rep(NA, sum(mask)) else loadings_of(method_fits[[method]])))

  # Bootstrap estimates: [parameter, method, resample]
  original <- estimates_of(fits)
  resamples <- lapply(seq_len(nboot), function(b) sample(nrow(data), replace = TRUE))
  boot_estimates <- parallel::mclapply(resamples, function(rows) estimates_of(
    estimate_all_methods(
      data[rows, ], measurement_models, structural_model,
      cbsem_arguments = list(estimator = "ML", se = "none", test = "none"))),
    mc.cores = cores)
  boot <- lapply(original, function(x) array(NA, c(dim(x), nboot)))
  for (b in seq_len(nboot)) for (part in names(boot)) {
    boot[[part]][, , b] <- boot_estimates[[b]][[part]]
  }

  standard_error <- function(part, row_names) {
    se <- apply(boot[[part]], c(1, 2), stats::sd, na.rm = TRUE)
    dimnames(se) <- list(row_names, colnames(original[[part]]))
    se
  }
  rownames(original$paths) <- path_names
  path_se   <- standard_error("paths", path_names)
  weight_se <- standard_error("weights", item_names)

  # Average standard error of the weights of each construct's indicators:
  # how unstable is the definition of the construct itself?
  block <- colnames(mask)[col(mask)[mask]]
  construct_weight_se <- apply(weight_se, 2, function(se) tapply(se, block, mean))

  list(nboot = nboot,
       # share of resamples in which a method gave no usable model
       share_failed = stats::setNames(rowMeans(is.na(boot$paths[1, , ])), methods),
       path_se = path_se,
       path_t  = original$paths / path_se,
       # average size of a method's path standard errors relative to the first
       path_se_ratio = colMeans(path_se / path_se[, 1]),
       weight_se  = weight_se,
       loading_se = standard_error("loadings", item_names),
       construct_weight_se = construct_weight_se[colnames(mask), ])
}

# Measurement quality of each construct, to set beside its prediction results:
# number of indicators, average variance extracted (mean squared loading) in
# the first PLS model and in CB-SEM, and the bootstrap instability of its
# weights under each composite method.
construct_diagnostics <- function(estimates, bootstrap) {
  mask  <- estimates$mm_mask
  block <- colnames(mask)[col(mask)[mask]]
  ave   <- function(loadings) tapply(loadings^2, block, mean)[colnames(mask)]
  weight_se <- bootstrap$construct_weight_se
  colnames(weight_se) <- paste0("weight_se_", colnames(weight_se))
  cbind(indicators = colSums(mask),
        ave_pls    = ave(estimates$loadings[, 1]),
        ave_cbsem  = if ("CBSEM" %in% colnames(estimates$loadings))
          ave(estimates$loadings[, "CBSEM"]) else NA,
        weight_se)
}

# For every outcome and composite method: the overfit of the outcome's R^2
# (own score, DA), the bootstrap instability of the weights that define the
# outcome itself, and of the weights that define its direct antecedents.
# If overfit is a symptom of unstable weights, the columns should move together.
outcome_diagnostics <- function(fits, predictions, bootstrap) {
  net       <- sem_network(fits[[1]])
  overfit   <- predictions$constructs_DA$own_score_r2_overfit
  weight_se <- bootstrap$construct_weight_se
  result <- expand.grid(outcome = rownames(overfit), method = colnames(overfit),
                        stringsAsFactors = FALSE)
  index <- cbind(result$outcome, result$method)
  result$r2_overfit    <- overfit[index]
  result$own_weight_se <- weight_se[index]
  result$antecedent_weight_se <- mapply(function(outcome, method)
    mean(weight_se[net$sm_mask[, outcome], method]), result$outcome, result$method)
  result
}

# 6. ECSI model (mobi data) ----
mobi_modes <- function(weights) constructs(
  composite("Image",        multi_items("IMAG", 1:5), weights = weights),
  composite("Expectation",  multi_items("CUEX", 1:3), weights = weights),
  composite("Quality",      multi_items("PERQ", 1:7), weights = weights),
  composite("Value",        multi_items("PERV", 1:2), weights = weights),
  composite("Satisfaction", multi_items("CUSA", 1:3), weights = weights),
  composite("Complaints",   single_item("CUSCO")),
  composite("Loyalty",      multi_items("CUSL", 1:3), weights = weights)
)

# PLS is estimated with Mode A (correlation) and Mode B (regression) weights
mobi_mms <- list(PLS_modeA = mobi_modes(mode_A),
                 PLS_modeB = mobi_modes(mode_B))

mobi_sm <- relationships(
  paths(from = "Image",        to = c("Expectation", "Satisfaction", "Loyalty")),
  paths(from = "Expectation",  to = c("Quality", "Value", "Satisfaction")),
  paths(from = "Quality",      to = c("Value", "Satisfaction")),
  paths(from = "Value",        to = c("Satisfaction")),
  paths(from = "Satisfaction", to = c("Complaints", "Loyalty")),
  paths(from = "Complaints",   to = "Loyalty")
)

# Estimate all methods on the full sample
mobi_fits <- estimate_all_methods(mobi, mobi_mms, mobi_sm)

# Can backprop be trusted here? Gradient error should be ~0, gradient descent
# should have converged, and random starts should all reach the same loss.
set.seed(123)
check_backprop(mobi_fits)

# Compare the parameter estimates
mobi_estimates <- compare_estimates(mobi_fits)
round(mobi_estimates$paths, 3)
round(mobi_estimates$r_squared, 3)
round(mobi_estimates$weights, 3)
round(mobi_estimates$loadings, 3)
round(mobi_estimates$score_correlations, 3)
round(mobi_estimates$losses, 4)

# Why are the CB-SEM paths and R^2 so different? CB-SEM corrects the construct
# correlations for measurement error, and in ECSI the corrected correlations
# between several constructs approach 1, so their separate effects on an
# outcome can no longer be told apart (paths above 1, huge standard errors).
round(mobi_estimates$cbsem_factor_correlations, 2)
round(mobi_estimates$composite_correlations, 2)
round(mobi_estimates$cbsem_fit, 3)

# Compare prediction and overfit (about a minute: 30 training samples)
set.seed(123)
mobi_predictions <- compare_predictions(mobi, mobi_fits, mobi_mms, mobi_sm)

# Sanity checks: predict_composite() equals seminr's predict() (difference 0),
# backprop converged in every training sample, and the share of out-of-sample
# cases that had to be dropped because CB-SEM gave no usable model
mobi_predictions[c("predict_check", "backprop_always_converged", "share_unscored")]

# RMSE of the endogenous indicators and overfit, by technique
round(mobi_predictions$DA, 3)
round(mobi_predictions$EA, 3)

# Paired tests of each method against PLS Mode A (negative = predicts better)
round(mobi_predictions$loss_test_DA, 4)
round(mobi_predictions$loss_test_EA, 4)

# Out-of-sample RMSE of each indicator (DA)
round(mobi_predictions$item_rmse_DA, 3)

# Out-of-sample RMSE without dropping the cases CB-SEM could not predict
round(mobi_predictions$rmse_all_cases, 3)

plot_comparison(mobi_fits, mobi_estimates, mobi_predictions, "ECSI (mobi)")

# Construct-level evaluation, one row per outcome (see section 4 for the two
# targets). First the scale score, which is the same target for all methods:
# in-sample R^2, out-of-sample R^2, and their gap (the overfit), under DA.
round(mobi_predictions$constructs_DA$scale_score_r2_in_sample, 3)
round(mobi_predictions$constructs_DA$scale_score_r2_out_of_sample, 3)
round(mobi_predictions$constructs_DA$scale_score_r2_overfit, 3)

# p-values of the paired test of each method against PLS Mode A, per outcome
round(mobi_predictions$constructs_DA$scale_score_p_value_vs_first, 3)

# The same out-of-sample comparison when predicting from Image alone (EA)
round(mobi_predictions$constructs_EA$scale_score_r2_out_of_sample, 3)
round(mobi_predictions$constructs_EA$scale_score_p_value_vs_first, 3)

# Then each composite method's own construct score: the in-sample values are
# the model R^2; does the extra R^2 of some methods survive out of sample?
round(mobi_predictions$constructs_DA$own_score_r2_in_sample, 3)
round(mobi_predictions$constructs_DA$own_score_r2_out_of_sample, 3)
round(mobi_predictions$constructs_DA$own_score_r2_overfit, 3)

plot_outcomes(mobi_predictions, "ECSI (mobi)")

# Bootstrap all methods on the same 200 resamples
set.seed(123)
mobi_bootstrap <- bootstrap_methods(mobi, mobi_fits, mobi_mms, mobi_sm, nboot = 200)

# Share of resamples in which each method failed to give a model
mobi_bootstrap$share_failed

# Standard errors of the path coefficients, and each method's average
# standard error relative to the first method (above 1 = less precise)
round(mobi_bootstrap$path_se, 3)
round(mobi_bootstrap$path_se_ratio, 2)

# t-ratios: estimate / standard error (above about 1.96 = significant at 5%)
round(mobi_bootstrap$path_t, 2)

# Standard errors of the outer weights and loadings
round(mobi_bootstrap$weight_se, 3)
round(mobi_bootstrap$loading_se, 3)

# Measurement quality and weight instability of each construct, to read
# beside the construct-level prediction results above
round(construct_diagnostics(mobi_estimates, mobi_bootstrap), 3)

# Does an outcome overfit more where the weights behind it are less stable?
mobi_outcomes <- outcome_diagnostics(mobi_fits, mobi_predictions, mobi_bootstrap)
cbind(mobi_outcomes[1:2], round(mobi_outcomes[3:5], 3))
round(stats::cor(mobi_outcomes[3:5]), 2)

# 7. Corporate reputation model ----
# The four reputation drivers (QUAL, PERF, CSOR, ATTR) are formative; the
# published model estimates them with Mode B and the other constructs with
# Mode A. All-Mode-A and all-Mode-B versions are added for comparison.
corp_rep_modes <- function(driver_weights, outcome_weights) constructs(
  composite("QUAL", multi_items("qual_", 1:8), weights = driver_weights),
  composite("PERF", multi_items("perf_", 1:5), weights = driver_weights),
  composite("CSOR", multi_items("csor_", 1:5), weights = driver_weights),
  composite("ATTR", multi_items("attr_", 1:3), weights = driver_weights),
  composite("COMP", multi_items("comp_", 1:3), weights = outcome_weights),
  composite("LIKE", multi_items("like_", 1:3), weights = outcome_weights),
  composite("CUSA", single_item("cusa")),
  composite("CUSL", multi_items("cusl_", 1:3), weights = outcome_weights)
)

corp_rep_mms <- list(PLS_published = corp_rep_modes(mode_B, mode_A),
                     PLS_modeA     = corp_rep_modes(mode_A, mode_A),
                     PLS_modeB     = corp_rep_modes(mode_B, mode_B))

corp_rep_sm <- relationships(
  paths(from = c("QUAL", "PERF", "CSOR", "ATTR"), to = c("COMP", "LIKE")),
  paths(from = c("COMP", "LIKE"), to = c("CUSA", "CUSL")),
  paths(from = c("CUSA"),         to = c("CUSL"))
)

# Missing values are coded -99 (11 values, all in cusa and cusl_1-3). They are
# mean-replaced once, up front, so that every method sees identical data.
corp_rep <- mean_replacement(replace(corp_rep_data, corp_rep_data == -99, NA))

# Estimate all methods on the full sample. Note that CB-SEM treats all
# constructs, including the formative drivers, as reflective common factors.
corp_rep_fits <- estimate_all_methods(corp_rep, corp_rep_mms, corp_rep_sm)

set.seed(123)
check_backprop(corp_rep_fits)

# Compare the parameter estimates
corp_rep_estimates <- compare_estimates(corp_rep_fits)
round(corp_rep_estimates$paths, 3)
round(corp_rep_estimates$r_squared, 3)
round(corp_rep_estimates$weights, 3)
round(corp_rep_estimates$loadings, 3)
round(corp_rep_estimates$score_correlations, 3)
round(corp_rep_estimates$losses, 4)
round(corp_rep_estimates$cbsem_factor_correlations, 2)
round(corp_rep_estimates$composite_correlations, 2)
round(corp_rep_estimates$cbsem_fit, 3)

# Compare prediction and overfit
set.seed(123)
corp_rep_predictions <- compare_predictions(corp_rep, corp_rep_fits,
                                            corp_rep_mms, corp_rep_sm)
corp_rep_predictions[c("predict_check", "backprop_always_converged", "share_unscored")]

# RMSE of the endogenous indicators and overfit, by technique
round(corp_rep_predictions$DA, 3)
round(corp_rep_predictions$EA, 3)

# Paired tests of each method against the published PLS model
round(corp_rep_predictions$loss_test_DA, 4)
round(corp_rep_predictions$loss_test_EA, 4)

# Out-of-sample RMSE of each indicator (DA)
round(corp_rep_predictions$item_rmse_DA, 3)

# Out-of-sample RMSE on all cases (identical if no case was dropped)
round(corp_rep_predictions$rmse_all_cases, 3)

plot_comparison(corp_rep_fits, corp_rep_estimates, corp_rep_predictions,
                "Corporate reputation")

# Construct-level evaluation, one row per outcome (see section 4 for the two
# targets). First the scale score, which is the same target for all methods:
# in-sample R^2, out-of-sample R^2, and their gap (the overfit), under DA.
round(corp_rep_predictions$constructs_DA$scale_score_r2_in_sample, 3)
round(corp_rep_predictions$constructs_DA$scale_score_r2_out_of_sample, 3)
round(corp_rep_predictions$constructs_DA$scale_score_r2_overfit, 3)

# p-values of the paired test of each method against the published PLS model, per outcome
round(corp_rep_predictions$constructs_DA$scale_score_p_value_vs_first, 3)

# The same out-of-sample comparison when predicting from the four drivers alone (EA)
round(corp_rep_predictions$constructs_EA$scale_score_r2_out_of_sample, 3)
round(corp_rep_predictions$constructs_EA$scale_score_p_value_vs_first, 3)

# Then each composite method's own construct score: the in-sample values are
# the model R^2; does the extra R^2 of some methods survive out of sample?
round(corp_rep_predictions$constructs_DA$own_score_r2_in_sample, 3)
round(corp_rep_predictions$constructs_DA$own_score_r2_out_of_sample, 3)
round(corp_rep_predictions$constructs_DA$own_score_r2_overfit, 3)

plot_outcomes(corp_rep_predictions, "Corporate reputation")

# Bootstrap all methods on the same 200 resamples
set.seed(123)
corp_rep_bootstrap <- bootstrap_methods(corp_rep, corp_rep_fits, corp_rep_mms, corp_rep_sm, nboot = 200)

# Share of resamples in which each method failed to give a model
corp_rep_bootstrap$share_failed

# Standard errors of the path coefficients, and each method's average
# standard error relative to the first method (above 1 = less precise)
round(corp_rep_bootstrap$path_se, 3)
round(corp_rep_bootstrap$path_se_ratio, 2)

# t-ratios: estimate / standard error (above about 1.96 = significant at 5%)
round(corp_rep_bootstrap$path_t, 2)

# Standard errors of the outer weights and loadings
round(corp_rep_bootstrap$weight_se, 3)
round(corp_rep_bootstrap$loading_se, 3)

# Measurement quality and weight instability of each construct, to read
# beside the construct-level prediction results above
round(construct_diagnostics(corp_rep_estimates, corp_rep_bootstrap), 3)

# Does an outcome overfit more where the weights behind it are less stable?
corp_rep_outcomes <- outcome_diagnostics(corp_rep_fits, corp_rep_predictions, corp_rep_bootstrap)
cbind(corp_rep_outcomes[1:2], round(corp_rep_outcomes[3:5], 3))
round(stats::cor(corp_rep_outcomes[3:5]), 2)
