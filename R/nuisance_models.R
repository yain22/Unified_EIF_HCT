# Fit the nuisance regressions on one training sample and predict its evaluation sample.
nuisance_formula <- function(spec, W, argument) {
  if (is.character(spec) && length(spec) == 1L && !is.na(spec)) {
    if (tolower(spec) == "empirical") return(NULL)
    if (tolower(spec) == "glm") return(stats::as.formula("~ ."))
  }
  if (inherits(spec, "formula") && length(spec) == 2L &&
      all(all.vars(spec) %in% c(".", names(W)))) return(spec)
  stop(argument, " must be 'empirical', 'GLM', or a one-sided formula in W.",
       call. = FALSE)
}

nuisance_cells <- function(train, test) {
  W <- rbind(train, test)
  codes <- lapply(W, function(z) match(z, unique(z)))
  key <- do.call(paste, c(unname(codes), sep = ":"))
  list(train = key[seq_len(nrow(train))], test = key[nrow(train) + seq_len(nrow(test))])
}

fit_nuisance_models <- function(train, test, W_train, W_test, e_test, design,
                                os, ps) {
  outcome <- nuisance_formula(os, W_train, "os")
  source <- if (design != "RCT") nuisance_formula(ps, W_train, "ps")
  # With two profiles or one categorical predictor the log-link fit is saturated.
  saturated <- design == "HCT-U" &&
    (nrow(unique(rbind(W_train, W_test))) <= 2L ||
     (ncol(W_train) == 1L && !is.numeric(W_train[[1L]])))
  need_cells <- is.null(outcome) || (design != "RCT" && is.null(source)) ||
                saturated
  if (need_cells) cell <- nuisance_cells(W_train, W_test)
  treated <- train$A == 1
  internal <- if (design == "RCT") !treated else train$R == 1 & !treated
  external <- if (design != "RCT") train$R == 0

  fit <- function(y, rows, rhs, family, term) {
    if (!any(rows)) stop("No training records for ", term, ".", call. = FALSE)
    if (is.null(rhs)) {
      key <- cell$train[rows]
      values <- split(y, key)
      average <- vapply(values, mean, numeric(1))
      if (any(!cell$test %in% names(average)))
        stop("Missing training covariate profile for ", term, ".", call. = FALSE)
      return(list(prediction = unname(average[cell$test]), fitted = unname(average[key])))
    }
    frame <- W_train[rows, , drop = FALSE]
    response <- make.unique(c(names(frame), ".aipw_response"))[ncol(frame) + 1L]
    frame[[response]] <- y
    formula <- stats::as.formula(call("~", as.name(response), rhs[[2L]]), env = environment(rhs))
    fitted <- if (family$family == "gaussian") {
      stats::lm(formula, data = frame, na.action = stats::na.fail)
    } else {
      stats::glm(formula, data = frame, family = family, na.action = stats::na.fail,
                 control = stats::glm.control(epsilon = 1e-10, maxit = 100L))
    }
    if (family$family == "binomial" && all((y - .5) * fitted$linear.predictors > 0))
      stop("Complete separation in the training participation regression.", call. = FALSE)
    if (family$family == "binomial") {
      X <- stats::model.matrix(fitted)
      if (nrow(unique(X)) == fitted$rank) {
        # In a saturated model, a one-source cell has no finite logit.
        key <- nuisance_cells(as.data.frame(X), as.data.frame(X[FALSE, , drop = FALSE]))$train
        if (any(vapply(split(y, key), function(a) length(unique(a)) == 1L, logical(1))))
          stop("Separation in a saturated training participation regression. Check source support.",
               call. = FALSE)
      }
      # Quasi-separation can yield finite logits and extreme inverse odds.
      prob <- stats::fitted(fitted)
      if (any(pmin(prob, 1 - prob) <= sqrt(.Machine$double.eps)))
        stop("Training participation probabilities are too close to zero or one. ",
             "Check for separation and insufficient overlap.", call. = FALSE)
    }
    if (fitted$rank < length(stats::coef(fitted)) || any(!is.finite(stats::coef(fitted))) ||
        identical(fitted$converged, FALSE) || isTRUE(fitted$boundary))
      stop("The training regression for ", term, " is rank deficient or failed to converge.",
           call. = FALSE)
    prediction <- if (inherits(fitted, "glm")) {
      stats::predict(fitted, newdata = W_test, type = "response")
    } else {
      stats::predict(fitted, newdata = W_test)
    }
    if (any(!is.finite(prediction))) stop("Nonfinite predictions for ", term, ".", call. = FALSE)
    list(prediction = as.numeric(prediction), fitted = as.numeric(stats::fitted(fitted)))
  }

  mu <- function(rows, name) fit(train$Y[rows], rows, outcome, stats::gaussian(), name)
  answer <- data.frame(row.names = seq_len(nrow(test)))
  if (design != "ECT") {
    answer$e <- e_test
    answer$m1 <- mu(treated, "m1")$prediction
  }
  if (design != "RCT") {
    if (!any(train$R == 0) || !any(train$R == 1))
      stop("Trial-participation fitting needs both sources in the training sample.", call. = FALSE)
    p <- fit(train$R, rep(TRUE,nrow(train)), source, stats::binomial(), "p")
    if (any(p$prediction <= 0 | p$prediction >= 1))
      stop("Participation predictions must be strictly between zero and one. ",
           "Supply nuisance predictions for structural support boundaries.", call. = FALSE)
    answer$p <- p$prediction
  }
  if (design == "RCT") {
    answer$m10 <- mu(internal, "m10")$prediction
    return(answer)
  }
  if (design == "ECT") {
    answer$m0 <- mu(external, "m0")$prediction
    return(answer)
  }

  # An exact regression fit can leave roundoff-sized residuals. Check the
  # source or saturated cell before treating its mean square as a variance.
  residual_squares <- function(y, fitted, term) {
    error <- y - fitted
    if (!length(error) || !any(abs(error) > 64 * .Machine$double.eps * max(abs(y), abs(fitted))))
      stop(term, " needs positive finite training variance.", call. = FALSE)
    error^2
  }
  if (design == "HCT-R") {
    pooled <- mu(!treated, "mP")
    answer$mP <- pooled$prediction
    v10 <- mean(residual_squares(train$Y[internal], pooled$fitted[internal[!treated]], "v10"))
    v0 <- mean(residual_squares(train$Y[external], pooled$fitted[external[!treated]], "v0"))
    if (any(!is.finite(c(v10, v0)) | c(v10, v0) <= 0))
      stop("Each control source needs a positive finite mean squared residual.", call. = FALSE)
    answer$r_R <- v10 / v0
    return(answer)
  }

  m10 <- mu(internal, "m10")
  m0 <- mu(external, "m0")
  answer$m10 <- m10$prediction
  answer$m0 <- m0$prediction
  control_variance <- function(rows, fitted_mean, name) {
    y <- train$Y[rows]
    squared <- residual_squares(y, fitted_mean, name)
    if (saturated) {
      for (j in split(seq_along(y), cell$train[rows]))
        residual_squares(y[j], fitted_mean[j], name)
    }
    rhs <- if (!saturated) ~ .
    estimate <- fit(squared, rows, rhs, stats::quasi(link = "log", variance = "mu^2"),
                    name)$prediction
    if (any(!is.finite(estimate) | estimate <= 0))
      stop(name, " needs positive finite training variance on every evaluated profile.",
           call. = FALSE)
    estimate
  }
  answer$v10 <- control_variance(internal, m10$fitted, "v10")
  answer$v0 <- control_variance(external, m0$fitted, "v0")
  answer
}
