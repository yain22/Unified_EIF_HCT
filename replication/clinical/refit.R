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
fit_variance <- function(x, fit, x_new, rows = rep(TRUE, nrow(x)), coefficients = FALSE) {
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
  if (coefficients) {
    raw <- beta / spread
    raw[1L] <- raw[1L] - sum(center * raw)
    return(raw)
  }
  z_new <- sweep(sweep(x_new, 2L, center), 2L, spread, "/")
  exp(drop(z_new %*% beta))
}

clinical_folds <- function(d, seed = 9302026L) {
  # Assign the common split before applying any design-specific exclusions.
  saved <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit(if (is.null(saved)) rm(".Random.seed", envir = .GlobalEnv) else
    assign(".Random.seed", saved, envir = .GlobalEnv))
  set.seed(seed)
  group <- factor(ifelse(d$R == 0, "E", ifelse(d$A == 1, "T", "C")),
                  levels = c("T", "C", "E"))
  fold <- integer(nrow(d))
  for (ids in split(seq_len(nrow(d)), group)) {
    fold[ids] <- sample(rep(1:2, length.out = length(ids)))
  }
  fold
}

clinical_design <- function(d) {
  x <- model.matrix(~ hba1c0 + age + duration + male + pump, d)
  # Fixed units improve conditioning of the stacked Jacobian.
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
  if (!fit$converged || fit$rank < ncol(x) || fit$boundary ||
      any(fit$fitted.values <= 0 | fit$fitted.values >= 1))
    stop("Source logistic regression failed or reached the boundary.")
  if (coefficients) fit$coefficients else fit$fitted.values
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
  variance <- function(name, group) {
    i <- rows[[name]]
    fit_variance(x[i, , drop = FALSE], means[[name]], rows = group[i], coefficients = TRUE)
  }
  beta <- cbind(beta, p = source(g$shared), pE = source(g$ect),
                v10 = variance("m10", g$internal), v0 = variance("m0", g$external),
                vP10 = variance("mP", g$internal), vP0 = variance("mP", g$external))
  leverage <- matrix(0, nrow(d), length(means), dimnames = list(NULL, names(means)))
  for (name in names(means)) {
    leverage[rows[[name]], name] <- rowSums(qr.Q(means[[name]]$qr)^2)
  }
  list(beta = beta, leverage = leverage)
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
  if (length(fold) != nrow(d) || anyNA(fold) || !setequal(fold,c(1,2)))
    stop("Supply one label (1 or 2) per participant.")
  fits <- vector("list", 2L)
  predicted <- vector("list", 2L)
  for (k in 1:2) {
    test <- fold == k
    fits[[k]] <- clinical_training_fit(d[!test, , drop = FALSE])
    predicted[[k]] <- clinical_predictions(d[test, , drop = FALSE], fits[[k]]$beta)
  }
  indices <- c(which(fold == 1L), which(fold == 2L))
  nuisance <- do.call(rbind, predicted)[order(indices), , drop = FALSE]
  nuisance$fold <- fold
  rownames(nuisance) <- NULL
  list(nuisance = nuisance, fits = fits)
}

clinical_nuisance <- function(d, fold = clinical_folds(d)) {
  clinical_crossfit(d, fold)$nuisance
}

# Recover each uncentered numerator from the package's estimating equation.
clinical_numerators <- function(d, nu, e) {
  g <- clinical_groups(d)
  trial <- d$R == 1L
  n <- nrow(d)
  u <- nu
  u$p <- nu$p_used
  u$e <- rep(e, n)
  r <- u
  r$rho <- nu$vP10 / nu$vP0
  ext <- data.frame(p = nu$pE_used[g$ect], m0 = nu$m0[g$ect])
  arm <- aipw_rct(d[trial, , drop = FALSE], u[trial, , drop = FALSE])
  ect <- aipw_ect(d[g$ect, , drop = FALSE], ext)
  restricted <- aipw_hct(d, r, control_mean = "restricted")
  unrestricted <- aipw_hct(d, u, control_mean = "unrestricted")
  h <- matrix(0, n, 4L, dimnames = list(NULL,c("RCT-AIPW","AIPW","AIPW-R","AIPW-U")))
  h[trial,1L] <- arm$influence + arm$estimate
  h[g$ect,2L] <- mean(trial[g$ect]) * ect$influence + trial[g$ect] * ect$estimate
  h[,3L] <- mean(trial) * restricted$influence + trial * restricted$estimate
  h[,4L] <- mean(trial) * unrestricted$influence + trial * unrestricted$estimate
  h
}

clinical_estimates <- function(d, fold = clinical_folds(d), e = .5) {
  nu <- clinical_nuisance(d, fold)
  h <- clinical_numerators(d, nu, e)
  trial <- d$R == 1
  denominator <- c(sum(trial), sum(clinical_groups(d)$ect & trial), sum(trial), sum(trial))
  anova <- mean(d$Y[d$A == 1]) - mean(d$Y[trial & d$A == 0])
  ancova <- lm.fit(cbind(clinical_design(d)[trial, , drop = FALSE], A = d$A[trial]), d$Y[trial])
  c(ANOVA = anova, ANCOVA = unname(ancova$coefficients["A"]), colSums(h) / denominator)
}

refit_cgm <- function(d, B = NULL, return_covariance = FALSE, include_comparators = FALSE) {
  if (is.null(B)) {
    if (return_covariance) stop("Specify B >= 2 to request bootstrap covariance.")
    if (!exists("analytic_cgm", mode = "function"))
      source("replication/clinical/analytic-se.R")
    return(analytic_cgm(d, include_comparators = include_comparators))
  }
  if (length(B) != 1L || !is.finite(B) || B != floor(B) || !(B == 0 || B >= 2))
    stop("Use 0 or an integer of at least 2 for the number of bootstrap samples.")
  fold <- clinical_folds(d)
  estimate <- clinical_estimates(d, fold)
  result <- data.frame(design = c("RCT", "RCT", "RCT", "ECT", "HCT", "HCT"),
                       estimator = names(estimate), estimate = unname(estimate))
  if (!B) return(result)
  group <- factor(ifelse(d$R == 0, "E", ifelse(d$A == 1, "T", "C")),
                  levels = c("T", "C", "E"))
  strata <- split(seq_len(nrow(d)), interaction(group, fold, drop = TRUE))
  draws <- vapply(seq_len(B), function(b) {
    set.seed(19302026L + 37L * b)
    ids <- unlist(lapply(strata, function(i) sample(i, length(i), replace = TRUE)),
                  use.names = FALSE)
    clinical_estimates(d[ids, , drop = FALSE], fold[ids])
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
