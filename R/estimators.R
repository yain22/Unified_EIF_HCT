check_data <- function(data, observations) {
  if (!is.data.frame(data) || nrow(data) < 2L)
    stop("Supply a participant data frame with at least two rows.", call. = FALSE)
  if (anyDuplicated(names(data)))
    stop("Column names in data must be unique.", call. = FALSE)
  if (!all(observations %in% names(data)))
    stop("A required participant column is missing. See ?aipw_hct.", call. = FALSE)
  if (!is.numeric(data$Y) || !is.null(dim(data$Y)) || any(!is.finite(data$Y)))
    stop("Supply finite numeric outcomes.", call. = FALSE)
  for (indicator in intersect(c("A", "R"), names(data))) {
    value <- data[[indicator]]
    if (!(is.numeric(value) || is.logical(value)) || !is.null(dim(value)) ||
        !all(value %in% 0:1))
      stop("A and R must be binary indicators.", call. = FALSE)
  }
  if ("R" %in% names(data) && (!sum(data$R) || any(data$A > data$R)))
    stop("The sample needs trial records and external records must be controls.", call. = FALSE)
}

check_inputs <- function(data, nuisance, observations, predictions) {
  check_data(data, observations)
  if (!is.data.frame(nuisance) || nrow(data) != nrow(nuisance))
    stop("Supply two data frames with the same, positive number of rows.", call. = FALSE)
  if (anyDuplicated(names(nuisance)))
    stop("Column names in nuisance must be unique.", call. = FALSE)
  if (!all(predictions %in% names(nuisance)))
    stop("A required nuisance column is missing. See ?aipw_hct.", call. = FALSE)
  numeric_vector <- function(x) is.numeric(x) && is.null(dim(x))
  if (!all(vapply(nuisance[predictions], numeric_vector, logical(1))))
    stop("Supply numeric nuisance prediction columns.", call. = FALSE)
}

check_source <- function(p, trial) {
  if (any(!is.finite(p) | p < 0 | p > 1) ||
      any((trial & p == 0) | (!trial & p == 1)))
    stop("The source probabilities must agree with the observed source support.", call. = FALSE)
}

finish_score <- function(terms, trial, lambda = NULL) {
  q <- mean(trial)
  estimate <- sum(terms) / sum(trial)
  terms[, 1L] <- terms[, 1L] - trial * estimate
  terms <- terms / q
  influence <- rowSums(terms)
  if (any(!is.finite(influence)) || !is.finite(estimate))
    stop("Nonfinite score. Inspect overlap and the nuisance predictions.", call. = FALSE)
  se <- stats::sd(influence) / sqrt(length(influence))
  half <- stats::qnorm(.975) * se
  result <- list(estimate = estimate, se = se,
                 influence = influence, components = as.data.frame(terms))
  if (!is.null(lambda)) result$lambda <- lambda
  result$summary <- c(estimate = estimate, se = se, lower = estimate - half, upper = estimate + half)
  result
}

aipw_rct <- function(data, nuisance = NULL, W = NULL, fold = NULL, e = NULL, strata = NULL, cross_fitting = TRUE,
                     os = "empirical") {
  nuisance <- resolve_nuisance(data, nuisance, W, fold, e, "RCT", strata, cross_fitting, os)
  check_inputs(data, nuisance, c("A", "Y"), c("e", "m1", "m10"))
  if ("R" %in% names(data) && any(data$R != 1))
    stop("Supply only randomized trial records to aipw_rct().", call. = FALSE)
  e <- nuisance$e
  if (any(!is.finite(e) | e <= 0 | e >= 1) ||
      any(!is.finite(nuisance$m1) | !is.finite(nuisance$m10)))
    stop("RCT requires 0 < e < 1 and finite conditional means.", call. = FALSE)
  treated <- data$A == 1
  terms <- cbind(standardization = nuisance$m1 - nuisance$m10,
                 treated = treated * (data$Y - nuisance$m1) / e,
                 internal_control = -(1 - treated) * (data$Y - nuisance$m10) / (1 - e))
  finish_score(terms, rep(TRUE, nrow(data)))
}

aipw_ect <- function(data, nuisance = NULL, W = NULL, fold = NULL, strata = NULL, cross_fitting = TRUE,
                     os = "empirical", ps = "empirical") {
  nuisance <- resolve_nuisance(data, nuisance, W, fold, NULL, "ECT", strata, cross_fitting, os, ps)
  check_inputs(data, nuisance, c("R", "A", "Y"), c("p", "m0"))
  if (any(data$A != data$R))
    stop("ECT requires treated trial records and untreated external controls.", call. = FALSE)
  trial <- data$R == 1
  p <- nuisance$p
  check_source(p, trial)
  if (any(p[trial] == 1))
    stop("Every ECT trial profile needs external control support.", call. = FALSE)
  if (any(!is.finite(nuisance$m0[p > 0])))
    stop("ECT requires a finite external control mean on trial support.", call. = FALSE)
  terms <- matrix(0, nrow(data), 2L, dimnames = list(NULL, c("trial", "external_control")))
  terms[trial, 1L] <- data$Y[trial] - nuisance$m0[trial]
  shared_external <- !trial & p > 0
  terms[shared_external, 2L] <- -p[shared_external] / (1 - p[shared_external]) *
    (data$Y[shared_external] - nuisance$m0[shared_external])
  finish_score(terms, trial)
}

aipw_hct <- function(data, nuisance = NULL, W = NULL, fold = NULL, e = NULL,
                     control_mean = c("unrestricted", "restricted"), strata = NULL, cross_fitting = TRUE,
                     os = "empirical", ps = "empirical") {
  control_mean <- match.arg(control_mean)
  if (control_mean == "restricted") return(aipw_r(data, nuisance, W, fold, e, strata, cross_fitting, os, ps))
  aipw_u(data, nuisance, W, fold, e, strata, cross_fitting, os, ps)
}

# Restricted common-control-mean score, with a positive working variance ratio.
aipw_r <- function(data, nuisance = NULL, W = NULL, fold = NULL, e = NULL, strata = NULL, cross_fitting = TRUE,
                   os = "empirical", ps = "empirical") {
  nuisance <- resolve_nuisance(data, nuisance, W, fold, e, "HCT-R", strata, cross_fitting, os, ps)
  if (is.data.frame(nuisance) && !"r_R" %in% names(nuisance) && "rho" %in% names(nuisance))
    nuisance$r_R <- nuisance$rho
  check_inputs(data, nuisance, c("R", "A", "Y"), c("p", "e", "m1", "mP", "r_R"))
  trial <- data$R == 1
  treated <- trial & data$A == 1
  internal <- trial & data$A == 0
  p <- nuisance$p
  e <- nuisance$e
  check_source(p, trial)
  shared <- p > 0 & p < 1
  external <- !trial & shared
  if (any(!is.finite(nuisance$m1[trial])) ||
      any(!is.finite(nuisance$mP[trial | shared])))
    stop("HCT-R requires finite treated and common control means on their support.", call. = FALSE)
  shares <- share_probabilities(p, e, nuisance$r_R, 1)
  terms <- matrix(0, nrow(data), 4L, dimnames = list(NULL, c(
    "standardization", "treated", "internal_control", "external_control")))
  terms[trial, 1L] <- nuisance$m1[trial] - nuisance$mP[trial]
  terms[treated, 2L] <- (data$Y[treated] - nuisance$m1[treated]) / e[treated]
  terms[internal, 3L] <- -shares$internal[internal] /
    (1 - e[internal]) * (data$Y[internal] - nuisance$mP[internal])
  terms[external, 4L] <- -p[external] / (1 - p[external]) *
    shares$external[external] * (data$Y[external] - nuisance$mP[external])
  finish_score(terms, trial, shares$internal)
}

aipw_u <- function(data, nuisance = NULL, W = NULL, fold = NULL, e = NULL, strata = NULL, cross_fitting = TRUE,
                   os = "empirical", ps = "empirical") {
  nuisance <- resolve_nuisance(data, nuisance, W, fold, e, "HCT-U", strata, cross_fitting, os, ps)
  check_inputs(data, nuisance, c("R", "A", "Y"), c("p", "e", "m1", "m10", "m0", "v10", "v0"))
  trial <- data$R == 1
  treated <- trial & data$A == 1
  internal <- trial & data$A == 0
  p <- nuisance$p
  e <- nuisance$e
  check_source(p, trial)
  shared <- p > 0 & p < 1
  external <- !trial & shared
  shared_trial <- trial & shared
  shared_internal <- internal & shared
  m1 <- nuisance$m1
  m10 <- nuisance$m10
  m0 <- nuisance$m0
  if (any(!is.finite(m1[trial])) || any(!is.finite(m10[trial | shared])) ||
      any(!is.finite(m0[shared])))
    stop("A required HCT conditional mean is missing or nonfinite.", call. = FALSE)
  shares <- share_probabilities(p, e, nuisance$v10, nuisance$v0)
  lambda <- shares$internal
  complement <- shares$external
  delta <- m10 - m0
  derivative <- delta * lambda * complement
  odds <- p[external] / (1 - p[external])

  terms <- matrix(0, nrow(data), 7L, dimnames = list(NULL, c(
    "standardization", "treated", "internal_control", "external_control",
    "source_probability", "internal_variance", "external_variance")))
  terms[trial, 1L] <- m1[trial] - m10[trial]
  # Center at the more heavily weighted control mean to avoid cancellation.
  from_internal <- shared_trial & lambda > .5
  from_external <- shared_trial & lambda <= .5
  terms[from_internal, 1L] <- terms[from_internal, 1L] +
    complement[from_internal] * delta[from_internal]
  terms[from_external, 1L] <- m1[from_external] - m0[from_external] -
    lambda[from_external] * delta[from_external]
  terms[treated, 2L] <- (data$Y[treated] - m1[treated]) / e[treated]
  residual_internal <- data$Y[internal] - m10[internal]
  residual_external <- data$Y[external] - m0[external]
  terms[internal, 3L] <- -lambda[internal] * residual_internal / (1 - e[internal])
  terms[external, 4L] <- -odds * complement[external] * residual_external

  # Source and variance derivatives of the internal control share.
  terms[shared_trial, 5L] <- -derivative[shared_trial]
  terms[external, 5L] <- odds * derivative[external]
  # A zero derivative removes the variance term even for very small variances.
  active_i <- shared_internal & derivative != 0
  active_e <- external & derivative != 0
  terms[active_i, 6L] <- derivative[active_i] / (1 - e[active_i]) *
    ((data$Y[active_i] - m10[active_i])^2 / nuisance$v10[active_i] - 1)
  terms[active_e, 7L] <- -p[active_e] / (1 - p[active_e]) * derivative[active_e] *
    ((data$Y[active_e] - m0[active_e])^2 / nuisance$v0[active_e] - 1)

  finish_score(terms, trial, lambda)
}
