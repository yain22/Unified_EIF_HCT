# Primary six-month CGM analysis with analytic standard errors by default.
# From the package root: Rscript replication/clinical/refit.R cohort.rds
# An explicit final 0 returns point estimates; B >= 2 requests B bootstrap draws.
library(UnifiedEIFHCT)

clinical_fields <- c("R", "A", "Y", "hba1c0", "age", "duration", "male", "pump")

read_cohort <- function(path) {
  if (grepl("\\.csv$", path, ignore.case = TRUE)) {
    d <- read.csv(path)
  } else {
    z <- readRDS(path)
    if (!is.null(z$spec$target_month) && !isTRUE(z$spec$target_month == 6))
      stop("Supply a six-month cohort with week-26 trial outcomes.")
    rows <- lapply(z[c("trial", "external_primary")], function(x) {
      if (!"R" %in% names(x) && "S" %in% names(x)) x$R <- x$S
      x[clinical_fields]
    })
    d <- do.call(rbind, rows)
  }
  d <- d[clinical_fields]
  if (!all(vapply(d, is.numeric, logical(1))) || any(!is.finite(as.matrix(d))) ||
      !all(d$R %in% 0:1 & d$A %in% 0:1 & d$A <= d$R) ||
      !all(d$male %in% 0:1 & d$pump %in% 0:1))
    stop("The prepared cohort must contain complete numeric fields and binary indicators.")
  d
}

# Conditional variance fit on HC2 training residuals. Solve the log-link
# quasi-Gamma score by damped Newton on its convex objective.
fit_variance <- function(x, fit, x_new, rows = rep(TRUE, nrow(x))) {
  leverage <- rowSums(qr.Q(fit$qr)^2)
  if (any(leverage >= 1 - 1e-10)) stop("Unit leverage in the control mean fit.")
  response <- fit$residuals^2 / (1 - leverage)
  response <- response[rows]
  x <- x[rows, , drop = FALSE]
  center <- colMeans(x)
  spread <- apply(x, 2L, sd)
  center[1L] <- 0
  spread[1L] <- 1
  z <- sweep(sweep(x, 2L, center), 2L, spread, "/")
  beta <- c(log(mean(response)), rep(0, ncol(x) - 1L))
  for (iter in seq_len(100L)) {
    eta <- drop(z %*% beta)
    ratio <- response * exp(-eta)
    gradient <- drop(crossprod(z, 1 - ratio))
    if (max(abs(gradient)) / nrow(z) < 1e-10) break
    step <- solve(crossprod(z, z * ratio), gradient)
    loss <- sum(eta + ratio)
    slope <- sum(step * gradient)
    rate <- 1
    repeat {
      trial_eta <- drop(z %*% (beta - rate * step))
      trial_loss <- sum(trial_eta + response * exp(-trial_eta))
      if (is.finite(trial_loss) &&
          trial_loss <= loss - 1e-4 * rate * slope + 1e-12 * max(1, abs(loss))) break
      rate <- rate / 2
      if (rate < 2^-35) stop("Conditional variance fit failed to descend.")
    }
    beta <- beta - rate * step
  }
  fitted_ratio <- response * exp(-drop(z %*% beta))
  if (max(abs(crossprod(z, 1 - fitted_ratio))) / nrow(z) >= 1e-10)
    stop("Conditional variance fit did not converge.")
  z_new <- sweep(sweep(x_new, 2L, center), 2L, spread, "/")
  exp(drop(z_new %*% beta))
}

source_probability <- function(x, R) {
  fit <- glm.fit(x, R, family = binomial(), control = glm.control(epsilon = 1e-10, maxit = 100L))
  if (!fit$converged || fit$rank < ncol(x) || fit$boundary ||
      any(fit$fitted.values <= 0 | fit$fitted.values >= 1))
    stop("Source logistic regression failed or reached the boundary.")
  fit$fitted.values
}

clinical_estimates <- function(d) {
  trial <- d$R == 1
  active <- trial & d$A == 1
  internal <- trial & d$A == 0
  external <- !trial
  shared <- d$age >= 8 & d$duration >= 1 & d$hba1c0 < 10
  if (any(!shared & external)) stop("Registry records must satisfy baseline eligibility.")
  x <- model.matrix(~ hba1c0 + age + duration + male + pump, d)
  outcome <- function(rows) {
    fit <- lm.fit(x[rows, , drop = FALSE], d$Y[rows])
    if (fit$rank < ncol(x)) stop("A group outcome regression is rank deficient.")
    fit
  }
  treated_fit <- outcome(active)
  internal_fit <- outcome(internal)
  external_fit <- outcome(external)
  n <- nrow(d)
  nu <- data.frame(p = rep(1, n), e = .5, m1 = drop(x %*% treated_fit$coefficients),
                   m10 = drop(x %*% internal_fit$coefficients), m0 = NA_real_,
                   v10 = NA_real_, v0 = NA_real_)
  xs <- x[shared, , drop = FALSE]
  nu$p[shared] <- source_probability(xs, d$R[shared])
  nu$m0[shared] <- drop(xs %*% external_fit$coefficients)
  nu$v10[shared] <- fit_variance(x[internal, , drop = FALSE], internal_fit, xs)
  nu$v0[shared] <- fit_variance(x[external, , drop = FALSE], external_fit, xs)
  hct <- aipw_u(d, nu)$estimate
  augmented <- aipw_rct(d[trial, ], nu[trial, ])$estimate

  ect <- shared & (active | external)
  ect_nu <- nu[ect, c("p", "m0")]
  ect_p <- source_probability(x[ect, , drop = FALSE], d$R[ect])
  ect_nu$p <- pmin(.99, pmax(.01, ect_p))
  single_arm <- aipw_ect(d[ect, ], ect_nu)$estimate

  # Use the pooled control mean and its HC2 leverages for both variance fits.
  pooled_rows <- shared & !active
  pooled <- outcome(pooled_rows)
  mP <- nu$m10
  mP[shared] <- drop(xs %*% pooled$coefficients)
  pr <- nu$p
  pr[shared] <- pmin(1 - 1e-6, pmax(1e-6, pr[shared]))
  residual <- d$Y - mP
  xp <- x[pooled_rows, , drop = FALSE]
  v_internal <- fit_variance(xp, pooled, xs, internal[pooled_rows])
  v_external <- fit_variance(xp, pooled, xs, external[pooled_rows])
  ratio <- rep(1, n)
  ratio[shared] <- v_internal / v_external
  denominator <- pr * (1 - .5) + (1 - pr) * ratio
  control_weight <- pr * (internal + ratio * external) / denominator
  common <- sum(trial * (nu$m1 - mP) + active * (d$Y - nu$m1) / .5 -
                  control_weight * residual) / sum(trial)

  anova <- mean(d$Y[active]) - mean(d$Y[internal])
  ancova <- lm.fit(cbind(x[trial, , drop = FALSE], A = d$A[trial]), d$Y[trial])
  c(ANOVA = anova, ANCOVA = unname(ancova$coefficients["A"]),
    "Augmented trial contrast" = augmented, AIPW = single_arm,
    "AIPW-R" = common, "AIPW-U" = hct)
}

refit_cgm <- function(d, B = NULL, return_covariance = FALSE) {
  if (is.null(B)) {
    if (return_covariance) stop("Specify B >= 2 to request bootstrap covariance.")
    if (!exists("analytic_cgm", mode = "function"))
      source("replication/clinical/analytic-se.R")
    return(analytic_cgm(d))
  }
  if (length(B) != 1L || !is.finite(B) || B != floor(B) || !(B == 0 || B >= 2))
    stop("Use 0 or an integer of at least 2 for the number of bootstrap samples.")
  estimate <- clinical_estimates(d)
  result <- data.frame(design = c("RCT", "RCT", "RCT", "ECT", "HCT", "HCT"),
                       estimator = names(estimate), estimate = unname(estimate))
  if (!B) return(result)
  group <- factor(ifelse(d$R == 0, "E", ifelse(d$A == 1, "T", "C")),
                  levels = c("T", "C", "E"))
  set.seed(9302026L)
  fold <- integer(nrow(d))
  for (g in levels(group)) {
    ids <- which(group == g)
    fold[ids] <- sample(rep(1:5, length.out = length(ids)))
  }
  strata <- split(seq_len(nrow(d)), interaction(group, fold, drop = TRUE))
  draws <- vapply(seq_len(B), function(b) {
    set.seed(19302026L + 37L * b)
    ids <- unlist(lapply(strata, function(i) sample(i, length(i), replace = TRUE)),
                  use.names = FALSE)
    clinical_estimates(d[ids, , drop = FALSE])
  }, numeric(length(estimate)))
  result$bootstrap_se <- apply(draws, 1L, sd)
  if (return_covariance) {
    rownames(draws) <- names(estimate)
    attr(result, "bootstrap_covariance") <- cov(t(draws))
  }
  result
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  if (!length(args) || length(args) > 2L) stop("Usage: refit.R cohort.rds [bootstrap_reps]")
  B <- if (length(args) == 2L) as.numeric(args[2L]) else NULL
  if (is.null(B)) {
    script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
    source(file.path(dirname(normalizePath(script)), "analytic-se.R"))
  }
  print(refit_cgm(read_cohort(args[1L]), B), row.names = FALSE, digits = 10)
}
