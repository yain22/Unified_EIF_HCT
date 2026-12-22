# Primary six-month CGM analysis with pooled influence-function SEs.
# From the package root: Rscript replication/clinical/refit.R cohort.rds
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

# Conditional variance fit on squared training residuals. Solve the log-link
# quasi-Gamma score by damped Newton on its convex objective.
fit_variance <- function(x, response) {
  if (!any(response > 0)) stop("The training control variance must be positive.")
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
  raw <- beta / spread
  raw[1L] <- raw[1L] - sum(center * raw)
  raw
}

clinical_folds <- function(d, seed = 9302026L, K = 5L) {
  stopifnot(length(K) == 1L, is.finite(K), K == as.integer(K), K >= 2L)
  # Assign the common split before applying any design-specific exclusions.
  # Match the study split even when the caller uses a different RNG.
  withr::with_seed(seed, {
    group <- factor(ifelse(d$R == 0, "E", ifelse(d$A == 1, "T", "C")),
                    levels = c("T", "C", "E"))
    fold <- integer(nrow(d))
    for (ids in split(seq_len(nrow(d)), group)) {
      if (length(ids) < 2L*K) stop("Each group needs at least two records per fold.")
      fold[ids] <- sample(rep(seq_len(K), length.out = length(ids)))
    }
    fold
  }, .rng_kind = "Mersenne-Twister", .rng_sample_kind = "Rejection")
}

clinical_design <- function(d) {
  x <- model.matrix(~ hba1c0 + age + duration + male + pump, d)
  # Center and rescale baseline values before fitting the regressions.
  x[, "hba1c0"] <- x[, "hba1c0"] - 7
  x[, "age"] <- (x[, "age"] - 25) / 10
  x[, "duration"] <- (x[, "duration"] - 10) / 10
  x
}

clinical_groups <- function(d) {
  shared <- with(d, age >= 8 & duration >= 1 & hba1c0 < 10)
  if (any(!shared & d$R == 0)) stop("Registry records must satisfy baseline eligibility.")
  data.frame(treated = d$A == 1, internal = d$R == 1 & d$A == 0,
             external = d$R == 0, shared = shared, pooled = shared & d$A == 0,
             ect = shared & (d$A == 1 | d$R == 0))
}

source_probability <- function(x, R, coefficients = FALSE) {
  fit <- glm.fit(x, R, family = binomial(), control = glm.control(epsilon = 1e-10, maxit = 100L))
  # Held-out clipping cannot resolve separation in the training sample.
  if (all((R - .5) * fit$linear.predictors > 0))
    stop("Complete separation in the training participation regression.", call. = FALSE)
  if (!fit$converged || fit$rank < ncol(x) || fit$boundary || any(!is.finite(fit$coefficients)))
    stop("Source logistic regression failed or reached the boundary.", call. = FALSE)
  p <- fit$fitted.values
  if (any(pmin(p, 1 - p) <= sqrt(.Machine$double.eps)))
    stop("Training participation probabilities are too close to zero or one. ",
         "Check for separation and insufficient overlap.", call. = FALSE)
  if (coefficients) fit$coefficients else p
}

clinical_training_fit <- function(d) {
  x <- clinical_design(d)
  g <- clinical_groups(d)
  rows <- list(m1 = g$treated, m10 = g$internal, m0 = g$external, mP = g$pooled)
  means <- lapply(rows, function(i) {
    fit <- lm.fit(x[i, , drop = FALSE], d$Y[i])
    if (fit$rank < ncol(x)) stop("A training-fold outcome regression is rank deficient.")
    fit
  })
  beta <- vapply(means, stats::coef, numeric(ncol(x)))
  source <- function(i) source_probability(x[i, , drop = FALSE], d$R[i], coefficients = TRUE)
  # Trial-only profiles use the internal control mean in both training and evaluation.
  pooled_mean <- drop(x %*% beta[,"mP"])
  pooled_mean[!g$shared] <- drop(x[!g$shared,,drop=FALSE] %*% beta[,"m10"])
  pooled_squared <- (d$Y - pooled_mean)^2
  constant_variance <- function(group) {
    mse <- mean(pooled_squared[group])
    if (!is.finite(mse) || mse <= 0) stop("The training control variance must be positive.")
    c(log(mse), rep(0, ncol(x)-1L))
  }
  beta <- cbind(beta, p = source(g$shared), pE = source(g$ect),
                v10 = fit_variance(x[g$internal,,drop=FALSE], means$m10$residuals^2),
                v0 = fit_variance(x[g$external,,drop=FALSE], means$m0$residuals^2),
                vP10 = constant_variance(g$internal), vP0 = constant_variance(g$external))
  list(beta = beta)
}

clinical_predictions <- function(d, beta) {
  g <- clinical_groups(d)
  f <- as.data.frame(clinical_design(d) %*% beta)
  f$p <- ifelse(g$shared, stats::plogis(f$p), 1)
  f$pE <- ifelse(g$ect, stats::plogis(f$pE), NA_real_)
  f$p_used <- ifelse(g$shared, pmin(.99, pmax(.01, f$p)), 1)
  f$pE_used <- pmin(.99, pmax(.01, f$pE))
  f$mP[!g$shared] <- f$m10[!g$shared]
  for (name in c("v10", "v0", "vP10", "vP0")) f[[name]] <- exp(f[[name]])
  f
}

clinical_crossfit <- function(d, fold) {
  K <- length(unique(fold))
  if (length(fold) != nrow(d) || K < 2L || !setequal(fold, seq_len(K)))
    stop("Supply one integer fold label per participant, ranging from 1 to K.")
  fits <- predicted <- vector("list", K)
  for (k in seq_len(K)) {
    test <- fold == k
    fits[[k]] <- clinical_training_fit(d[!test, , drop = FALSE])
    predicted[[k]] <- clinical_predictions(d[test, , drop = FALSE], fits[[k]]$beta)
  }
  indices <- order(fold, method = "radix")
  nuisance <- do.call(rbind, predicted)[order(indices), , drop = FALSE]
  nuisance$fold <- fold
  rownames(nuisance) <- NULL
  list(nuisance = nuisance, fits = fits)
}

clinical_nuisance <- function(d, fold = clinical_folds(d)) {
  clinical_crossfit(d, fold)$nuisance
}

refit_cgm <- function(d, include_comparators = FALSE) {
  if (!exists("analytic_cgm", mode = "function"))
    source("replication/clinical/analytic-se.R")
  analytic_cgm(d, include_comparators = include_comparators)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  if (length(args) != 1L) stop("Usage: refit.R cohort.rds")
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
  source(file.path(dirname(normalizePath(script)), "analytic-se.R"))
  print(refit_cgm(read_cohort(args[1L])), row.names = FALSE, digits = 10)
}
