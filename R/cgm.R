# Installed CGM workflow. Source records remain private; functions return no IDs.
prepare_cgm_cohort <- function(trial_source, registry_source) {
  cohort <- rbind(trial_cohort(trial_source), registry_cohort(registry_source))
  rownames(cohort) <- NULL
  check_cgm_cohort(cohort)
}

analyze_cgm <- function(cohort, include_comparators = FALSE) {
  analytic_cgm(check_cgm_cohort(cohort), include_comparators = include_comparators)
}

check_cgm_cohort <- function(cohort) {
  fields <- c("R", "A", "Y", "hba1c0", "age", "duration", "male", "pump")
  if (!is.data.frame(cohort) || !nrow(cohort) || !all(fields %in% names(cohort)))
    stop("Supply an analysis data frame with R, A, Y, hba1c0, age, duration, male and pump.", call. = FALSE)
  cohort <- cohort[fields]
  if (!all(vapply(cohort, is.numeric, logical(1))) || any(!is.finite(as.matrix(cohort))) ||
      !all(cohort$R %in% 0:1 & cohort$A %in% 0:1 & cohort$A <= cohort$R) ||
      !all(cohort$male %in% 0:1 & cohort$pump %in% 0:1))
    stop("The analysis fields must be complete numeric values with binary indicators.", call. = FALSE)
  cohort
}

read_jaeb_table <- function(source, filename, registry = FALSE) {
  if (!is.character(source) || length(source) != 1L || is.na(source))
    stop("Supply one archive or extracted directory for each study.", call. = FALSE)
  choose_table <- function(members) {
    candidates <- members[basename(members) == filename]
    if (registry) {
      longitudinal <- candidates[grepl("Registry - Longitudinal/Data Tables/", candidates, fixed = TRUE)]
      if (length(longitudinal)) candidates <- longitudinal
    }
    if (length(candidates) != 1L) stop("Expected one input table named ", filename, call. = FALSE)
    candidates
  }
  if (dir.exists(source)) {
    member <- choose_table(list.files(source, recursive = TRUE, full.names = TRUE))
    con <- file(member, open = "rt")
  } else if (file.exists(source) && grepl("\\.zip$", source, ignore.case = TRUE)) {
    member <- choose_table(unzip(source, list = TRUE)$Name)
    con <- unz(source, member, open = "rt")
  } else if (file.exists(source) &&
             grepl("\\.(tar|tar\\.gz|tgz|tar\\.bz2|tbz2|tar\\.xz|txz)$", source, ignore.case = TRUE)) {
    member <- choose_table(untar(source, list = TRUE))
    if (grepl("(^[/\\\\]|^[A-Za-z]:|(^|[/\\\\])\\.\\.([/\\\\]|$))", member))
      stop("Unsafe archive member path.", call. = FALSE)
    scratch <- tempfile("cgm-study-", tmpdir = tempdir())
    dir.create(scratch)
    scratch <- normalizePath(scratch, winslash = "/", mustWork = TRUE)
    temporary_root <- normalizePath(tempdir(), winslash = "/", mustWork = TRUE)
    if (!identical(dirname(scratch), temporary_root) || !startsWith(basename(scratch), "cgm-study-"))
      stop("Could not create a study temporary directory.", call. = FALSE)
    on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
    untar(source, files = member, exdir = scratch)
    con <- file(file.path(scratch, member), open = "rt")
  } else {
    stop("Supply an existing study directory, ZIP, tar, tar.gz, tar.bz2 or tar.xz archive.", call. = FALSE)
  }
  on.exit(close(con), add = TRUE, after = FALSE)
  if (registry) {
    read.delim(con, sep = "|", quote = "", comment.char = "", colClasses = "character",
               na.strings = c("", "NA"), check.names = FALSE)
  } else {
    read.csv(con, colClasses = "character", na.strings = "", check.names = FALSE)
  }
}


numeric_field <- function(x) {
  x <- trimws(x)
  x[is.na(x) | tolower(x) %in% c("", "na", "n/a", "nan", "unknown")] <- NA_character_
  y <- as.numeric(x)
  if (any(!is.na(x) & !is.finite(y))) stop("Unexpected coding in numeric source field.")
  y
}

trial_cohort <- function(source) {
  p <- read_jaeb_table(source, "tblAPtSummary.csv")
  l <- read_jaeb_table(source, "tblALabHbA1c.csv")
  p[] <- lapply(p, trimws)
  l[] <- lapply(l, trimws)
  stopifnot(!anyNA(p$PtID), !anyDuplicated(p$PtID), !anyDuplicated(l[c("PtID", "Visit")]),
            all(p$TxGroup %in% c("RT-CGM", "Control")), all(p$Gender %in% c("M", "F")),
            all(p$InsulinModality %in% c("Pump", "Injections")))
  measurement <- function(visit) {
    selected <- l[l$Visit == visit, ]
    numeric_field(selected$LabA1cResult[match(p$PtID, selected$PtID)])
  }
  baseline <- measurement("Randomization")
  followup <- measurement("Phase 1: 26 week")
  d <- data.frame(R = 1L, A = as.integer(p$TxGroup == "RT-CGM"), Y = followup - baseline,
                  hba1c0 = baseline, age = numeric_field(p$AgeAsOfRandDt),
                  duration = numeric_field(p$DavDiabetes), male = as.integer(p$Gender == "M"),
                  pump = as.integer(p$InsulinModality == "Pump"))
  d[complete.cases(d), ]
}

registry_cohort <- function(source) {
  visits <- unique(read_jaeb_table(source, "VisitsLong.txt", registry = TRUE))
  labs <- read_jaeb_table(source, "Hba1cLong.txt", registry = TRUE)
  visit <- data.frame(id = trimws(visits$PtID), visit = trimws(visits$Visit),
                      index = numeric_field(visits$ExamDtMnC), age = numeric_field(visits$age),
                      duration = numeric_field(visits$diabDur),
                      sex = tolower(trimws(visits$Pt_Gender)),
                      regimen = tolower(trimws(visits$Pt_InsulinDeliveryMethod)),
                      cgm = tolower(trimws(visits$CGMUsed)))
  if (anyDuplicated(visit[c("id", "visit", "index")]))
    stop("Conflicting registry visits share one participant, visit label and index time.")
  pump_types <- c("insulin pump", "pump and injections/pens")
  keep <- !is.na(visit$id) & !is.na(visit$visit) & is.finite(visit$index) &
    visit$age >= 8 & visit$duration >= 1 & visit$cgm == "no" &
    visit$regimen %in% c(pump_types, "injections/pens")
  visit <- visit[which(keep), , drop = FALSE]

  assay_order <- c("lab", "dca", "afinion", "other poc", "unknown")
  assay <- tolower(trimws(labs$Method))
  assay[is.na(assay) | assay == ""] <- "unknown"
  if (any(!assay %in% assay_order)) stop("Unrecognized registry HbA1c assay.")
  lab <- unique(data.frame(id = trimws(labs$PtID), month = numeric_field(labs$HbA1cImputeDtMnC),
                           assay = match(assay, assay_order), value = numeric_field(labs$HbA1c)))
  lab <- lab[complete.cases(lab), ]
  if (any(lab$value <= 0 | lab$value > 30)) stop("Check registry HbA1c units.")
  # Average distinct values at the same patient, month and assay.
  lab <- aggregate(value ~ id + month + assay, data = lab, FUN = mean)

  nearest <- function(v, lower, upper, target) {
    keys <- data.frame(id = v$id, index = v$index, row = seq_len(nrow(v)))
    candidates <- merge(keys, lab, by = "id", sort = FALSE)
    candidates$delay <- candidates$month - candidates$index
    keep <- candidates$delay >= lower & candidates$delay <= upper
    candidates <- candidates[which(keep), , drop = FALSE]
    ix <- order(candidates$row, abs(candidates$delay - target), candidates$month, candidates$assay)
    selected <- candidates[ix, ]
    selected$value[match(keys$row, selected$row)]
  }
  visit$hba1c0 <- nearest(visit, -3, 0, 0)
  visit <- visit[which(is.finite(visit$hba1c0) & visit$hba1c0 < 10), , drop = FALSE]
  visit <- visit[order(visit$id, visit$index, visit$visit, method = "radix"), ]
  # Do not pick an arbitrary visit when the time is tied and the model fields differ.
  comparable <- unique(visit[c("id", "index", "age", "duration", "sex", "regimen", "hba1c0")])
  if (anyDuplicated(comparable[c("id", "index")])) stop("Conflicting covariates at tied index visits.")
  visit <- visit[!duplicated(visit$id), ]
  visit$followup <- nearest(visit, 5, 7, 6)
  keep <- is.finite(visit$followup) & visit$sex %in% c("m", "male", "f", "female")
  visit <- visit[which(keep), , drop = FALSE]
  data.frame(R = 0L, A = 0L, Y = visit$followup - visit$hba1c0, hba1c0 = visit$hba1c0,
             age = visit$age, duration = visit$duration, male = as.integer(visit$sex %in% c("m", "male")),
             pump = as.integer(visit$regimen %in% pump_types))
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
  r$r_R <- nu$vP10 / nu$vP0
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

clinical_free_parameters <- function(beta) {
  free <- matrix(TRUE, nrow(beta), ncol(beta), dimnames = dimnames(beta))
  free[-1L,c("vP10","vP0")] <- FALSE
  which(free)
}

training_equations <- function(d, fit) {
  x <- clinical_design(d)
  g <- clinical_groups(d)
  beta <- fit$beta
  predictor <- x %*% beta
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
  for (name in c("v10","v0")) {
    mean_name <- if (name == "v10") "m10" else "m0"
    rows <- if (name == "v10") g$internal else g$external
    j <- index[[name]]
    residual <- d$Y[rows] - predictor[rows,mean_name]
    weight <- exp(-predictor[rows,name])
    scaled <- residual^2 * weight
    z <- x[rows,,drop=FALSE]
    score[rows,j] <- z * (scaled - 1)
    derivative[j,j] <- -crossprod(z, z * scaled)
    derivative[j,index[[mean_name]]] <- -2 * crossprod(z, z * (residual * weight))
  }
  for (name in c("vP10","vP0")) {
    j <- index[[name]][1L]
    rows <- if (name == "vP10") g$internal else g$external
    weight <- exp(-beta[1L,name])
    for (mean_name in c("mP","m10")) {
      used <- rows & if (mean_name == "mP") g$shared else !g$shared
      residual <- d$Y[used] - predictor[used,mean_name]
      score[used,j] <- residual^2 * weight - 1
      derivative[j,j] <- derivative[j,j] - sum(residual^2 * weight)
      derivative[j,index[[mean_name]]] <- -2 * crossprod(residual * weight, x[used,,drop=FALSE])
    }
  }
  keep <- clinical_free_parameters(beta)
  list(score=score[,keep,drop=FALSE], derivative=derivative[keep,keep,drop=FALSE])
}

heldout_gradient <- function(d, beta, e) {
  # Differentiate the actual held-out numerator, including the source bounds.
  total <- function(b) colSums(clinical_numerators(d, clinical_predictions(d,b), e))
  step <- .Machine$double.eps^(1/3) * pmax(1, abs(beta))
  gradient <- matrix(0,length(beta),4L)
  keep <- clinical_free_parameters(beta)
  for (j in keep) {
    upper <- lower <- beta
    upper[j] <- upper[j] + step[j]
    lower[j] <- lower[j] - step[j]
    gradient[j,] <- (total(upper) - total(lower)) / (2 * step[j])
  }
  gradient[keep,,drop=FALSE]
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
