# Analytic standard errors for the four cross-fitted CGM comparisons.
# Each participant contributes a held-out target numerator and nuisance scores
# for the model trained on that participant's fold. Center within group and fold.
if (!exists("clinical_crossfit", mode = "function"))
  source("replication/clinical/refit.R")

training_equations <- function(d, fit) {
  x <- clinical_design(d)
  g <- clinical_groups(d)
  beta <- fit$beta
  predictor <- x %*% beta
  h <- fit$leverage
  k <- ncol(x)
  index <- split(seq_along(beta), rep(seq_len(ncol(beta)), each = k))
  names(index) <- colnames(beta)
  score <- matrix(0, nrow(d), length(beta))
  derivative <- matrix(0, length(beta), length(beta))

  # Raw score sums keep the training and evaluation fold sizes explicit.
  for (name in c("m1","m10","m0","mP")) {
    rows <- g[[switch(name, m1="treated", m10="internal", m0="external", mP="pooled")]]
    j <- index[[name]]
    score[,j] <- x * (rows * (d$Y - predictor[,name]))
    derivative[j,j] <- -crossprod(x[rows,,drop=FALSE])
  }
  for (name in c("p","pE")) {
    rows <- if (name == "p") g$shared else g$ect
    p <- stats::plogis(predictor[,name])
    j <- index[[name]]
    score[,j] <- x * (rows * (d$R - p))
    derivative[j,j] <- -crossprod(x, x * (rows * p * (1-p)))
  }
  for (name in c("v10","v0","vP10","vP0")) {
    mean_name <- switch(name, v10="m10", v0="m0", vP10="mP", vP0="mP")
    rows <- switch(name, v10=g$internal, v0=g$external,
                   vP10=g$internal & g$shared, vP0=g$external)
    j <- index[[name]]
    residual <- d$Y[rows] - predictor[rows,mean_name]
    weight <- exp(-predictor[rows,name]) / (1 - h[rows,mean_name])
    scaled <- residual^2 * weight
    z <- x[rows,,drop=FALSE]
    score[rows,j] <- z * (scaled - 1)
    derivative[j,j] <- -crossprod(z, z * scaled)
    # HC2 training leverages are held at their fitted values in the Jacobian.
    derivative[j,index[[mean_name]]] <- -2 * crossprod(z, z * (residual * weight))
  }
  list(score=score, derivative=derivative)
}

heldout_gradient <- function(d, beta, e) {
  # Differentiate the actual held-out numerator, including the source bounds.
  total <- function(b) colSums(clinical_numerators(d, clinical_predictions(d,b), e))
  step <- .Machine$double.eps^(1/3) * pmax(1, abs(beta))
  gradient <- matrix(0,length(beta),4L)
  for (j in seq_along(beta)) {
    upper <- lower <- beta
    upper[j] <- upper[j] + step[j]
    lower[j] <- lower[j] - step[j]
    gradient[j,] <- (total(upper) - total(lower)) / (2 * step[j])
  }
  gradient
}

analytic_cgm <- function(d, fold = clinical_folds(d), e = .5, include_comparators = FALSE) {
  fitted <- clinical_crossfit(d, fold)
  numerator <- clinical_numerators(d, fitted$nuisance, e)
  g <- clinical_groups(d)
  trial <- d$R == 1
  counts <- c(sum(trial), sum(g$ect & trial), sum(trial), sum(trial))
  point <- colSums(numerator) / counts
  group <- ifelse(g$treated, "T", ifelse(g$internal, "C", "E"))
  cell <- interaction(group, fold, drop=TRUE)

  # Linearize H_test(beta_train) at each training fit. A training record
  # contributes -score_train (D_train')^{-1} grad sum(H_test).
  standardized <- cbind(trial, trial & g$ect, trial, trial)
  adjusted <- numerator - sweep(standardized, 2L, point, "*")
  for (k in 1:2) {
    test <- fold == k
    training <- training_equations(d[!test,,drop=FALSE], fitted$fits[[k]])
    gradient <- heldout_gradient(d[test,,drop=FALSE], fitted$fits[[k]]$beta, e)
    correction <- solve(t(training$derivative), gradient)
    adjusted[!test,] <- adjusted[!test,,drop=FALSE] - training$score %*% correction
  }

  fixed_se <- function(j, included) {
    parts <- split(adjusted[included,j], droplevels(cell[included]))
    if (any(lengths(parts) < 2L)) stop("Each design group needs two records per fold.")
    sqrt(sum(lengths(parts) * vapply(parts, stats::var, numeric(1)))) / counts[j]
  }
  all_records <- rep(TRUE,nrow(d))
  se <- c(fixed_se(1L, trial), fixed_se(2L, g$ect),
          fixed_se(3L, all_records), fixed_se(4L, all_records))
  result <- data.frame(design=c("RCT","ECT","HCT","HCT"),
      estimator=c("AIPW","AIPW","AIPW-R","AIPW-U"),
      estimate=unname(point), analytic_se=se,
      variance_method=c("Cross-fitted joint sandwich: 2 fixed randomized arms",
                        "Cross-fitted joint sandwich: 2 fixed eligible groups",
                        rep("Cross-fitted joint sandwich: 3 fixed groups",2L)))
  if (include_comparators) {
    a <- d$A[trial]
    arm_fit <- function(design, method) {
      fit <- lm.fit(design, d$Y[trial])
      if (fit$rank < ncol(design)) stop("Trial regression is rank deficient.")
      leverage <- rowSums(qr.Q(fit$qr)^2)
      weight <- drop(design %*% solve(crossprod(design))[,ncol(design)])
      data.frame(design="RCT", estimator=method,
                 estimate=unname(fit$coefficients[ncol(design)]),
                 analytic_se=sqrt(sum(weight^2 * fit$residuals^2 / (1-leverage))),
                 variance_method="HC2")
    }
    result <- rbind(result, arm_fit(cbind(1, a), "ANOVA"),
                    arm_fit(cbind(clinical_design(d)[trial,,drop=FALSE], a), "ANCOVA"))
  }
  result$lower <- result$estimate - qnorm(.975) * result$analytic_se
  result$upper <- result$estimate + qnorm(.975) * result$analytic_se
  result[c("design","estimator","estimate","analytic_se","lower","upper","variance_method")]
}
