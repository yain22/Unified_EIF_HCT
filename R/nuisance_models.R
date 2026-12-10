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
                                os, ps, variance_model) {
  hybrid <- design %in% c("HCT-R", "HCT-U")
  outcome <- nuisance_formula(os, W_train, "os")
  source <- if (design != "RCT") nuisance_formula(ps, W_train, "ps")
  variance <- if (hybrid) nuisance_formula(variance_model, W_train, "variance_model")
  need_cells <- is.null(outcome) || (design != "RCT" && is.null(source)) ||
                (hybrid && is.null(variance))
  if (need_cells) cell <- nuisance_cells(W_train, W_test)
  treated <- train$A == 1
  internal <- if (design == "RCT") !treated else train$R == 1 & !treated
  external <- if (design != "RCT") train$R == 0

  # For modeled variances, retain the fitted means and leverages in the training group.
  fit <- function(y, rows, rhs, family, term) {
    if (!any(rows)) stop("No training records for ", term, ".", call. = FALSE)
    if (is.null(rhs)) {
      key <- cell$train[rows]
      values <- split(y, key)
      average <- vapply(values, mean, numeric(1))
      if (any(!cell$test %in% names(average)))
        stop("Missing training covariate profile for ", term, ".", call. = FALSE)
      return(list(prediction = unname(average[cell$test]), fitted = unname(average[key]),
                  leverage = 1 / unname(lengths(values)[key])))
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
    list(prediction = as.numeric(prediction), fitted = as.numeric(stats::fitted(fitted)),
         leverage = as.numeric(stats::hatvalues(fitted)))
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

  if (design == "HCT-R") {
    pooled <- mu(!treated, "mP")
    answer$mP <- pooled$prediction
  } else {
    m10 <- mu(internal, "m10")
    m0 <- mu(external, "m0")
    answer$m10 <- m10$prediction
    answer$m0 <- m0$prediction
  }
  control_variance <- function(rows, name) {
    if (is.null(variance)) {
      v <- vapply(split(train$Y[rows],cell$train[rows]), stats::var, numeric(1))
      estimate <- unname(v[cell$test])
    } else {
      if (design == "HCT-R") {
        indices <- rows[!treated]
        mean_fit <- pooled$fitted[indices]
        leverage <- pooled$leverage[indices]
      } else {
        group_fit <- if (name == "v10") m10 else m0
        mean_fit <- group_fit$fitted
        leverage <- group_fit$leverage
      }
      if (any(!is.finite(leverage) | leverage >= 1 - 1e-10))
        stop("Unit leverage in the training control mean for ", name, ".", call. = FALSE)
      squared <- (train$Y[rows] - mean_fit)^2 / (1 - leverage)
      if (!any(squared > 0)) stop("Zero training residual variance for ", name, ".", call. = FALSE)
      quasi_gamma <- stats::quasi(link = "log", variance = "mu^2")
      estimate <- fit(squared, rows, variance, quasi_gamma, name)$prediction
    }
    if (any(!is.finite(estimate) | estimate <= 0))
      stop(name, " needs positive finite training variance on every evaluated profile.",
           call. = FALSE)
    estimate
  }
  v10 <- control_variance(internal, "v10")
  v0 <- control_variance(external, "v0")
  if (design == "HCT-R") {
    answer$rho <- v10 / v0
  } else {
    answer$v10 <- v10
    answer$v0 <- v0
  }
  answer
}
