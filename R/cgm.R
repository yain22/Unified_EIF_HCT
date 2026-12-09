# Installed CGM workflow. Source records remain private; functions return no IDs.
prepare_cgm_cohort <- function(trial_source, registry_source) {
  cohort <- rbind(trial_cohort(trial_source), registry_cohort(registry_source))
  rownames(cohort) <- NULL
  check_cgm_cohort(cohort)
}

analyze_cgm <- function(cohort) {
  analytic_cgm(check_cgm_cohort(cohort))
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


analytic_cgm <- function(d) {
  point <- clinical_estimates(d)
  N <- nrow(d)  # n_HCT: total prepared cohort; the HCT trial count is sum(R).
  R <- as.numeric(d$R == 1)
  T <- R * d$A
  C <- R - T
  E <- 1 - R
  shared <- d$age >= 8 & d$duration >= 1 & d$hba1c0 < 10
  group <- ifelse(T == 1, "T", ifelse(C == 1, "C", "E"))
  y <- d$Y
  q <- mean(R)
  e <- .5
  a <- 1 - e

  # Centering/scaling changes only the coefficient coordinates, not the fits.
  x <- model.matrix(~ hba1c0 + age + duration + male + pump, d)
  center <- colMeans(x)
  spread <- apply(x, 2L, sd)
  center[1L] <- 0
  spread[1L] <- 1
  if (any(!is.finite(spread) | spread <= 0)) stop("A covariate has no variation.")
  x <- sweep(sweep(x, 2L, center), 2L, spread, "/")
  k <- ncol(x)
  fixed_se <- function(u, groups) {
    pieces <- split(u, groups)
    if (any(lengths(pieces) < 2L)) stop("Each sampling group needs at least two records.")
    sqrt(sum(vapply(pieces, function(z) length(z) * var(z), numeric(1)))) / length(u)
  }

  # The two randomized comparisons use the displayed finite-sample HC2 formula.
  hc2 <- function(design) {
    fit <- lm.fit(design, y[R == 1])
    if (fit$rank != ncol(design)) stop("Trial regression is rank deficient.")
    leverage <- rowSums(qr.Q(fit$qr)^2)
    weight <- drop(design %*% solve(crossprod(design))[, ncol(design)])
    if (any(leverage >= 1)) stop("Unit leverage in trial regression.")
    sqrt(sum(weight^2 * fit$residuals^2 / (1 - leverage)))
  }
  se_anova <- hc2(cbind(1, A = d$A[R == 1]))
  se_ancova <- hc2(cbind(x[R == 1, , drop = FALSE], A = d$A[R == 1]))

  # Outcome and source regressions are the same as in clinical_estimates().
  rows <- list(bT = T == 1, bC = C == 1, bE = E == 1,
               bP = shared & T == 0)
  fits <- lapply(rows, function(i) lm.fit(x[i, , drop = FALSE], y[i]))
  if (any(vapply(fits, function(f) f$rank != k, logical(1))))
    stop("A control or treatment regression is rank deficient.")
  means <- lapply(fits, function(f) drop(x %*% f$coefficients))
  rT <- y - means$bT
  rC <- y - means$bC
  rE <- y - means$bE
  hC <- hE <- numeric(N)
  hC[C == 1] <- rowSums(qr.Q(fits$bC$qr)^2)
  hE[E == 1] <- rowSums(qr.Q(fits$bE$qr)^2)
  vC <- fit_variance(x[C == 1, , drop = FALSE], fits$bC, x)
  vE <- fit_variance(x[E == 1, , drop = FALSE], fits$bE, x)
  p <- rep(1, N)
  p[shared] <- source_probability(x[shared, , drop = FALSE], R[shared])
  w <- numeric(N)
  w[shared] <- p[shared] / (1 - p[shared])
  nuisance <- data.frame(p = p, e = e, m1 = means$bT, m10 = means$bC,
                         m0 = means$bE, v10 = vC, v0 = vE)
  fitted_u <- aipw_u(d, nuisance)

  # Stack all HCT nuisance equations; unused blocks have zero target derivative.
  blocks <- c("bT", "bC", "bE", "eta", "gC", "gE", "bP")
  index <- split(seq_len(k * length(blocks)), rep(blocks, each = k))
  RC <- rC^2 / vC
  RE <- rE^2 / vE
  equations <- cbind(x * (T * rT), x * (C * rC), x * (E * rE),
                     x * (shared * (R - p)),
                     x * (C * (RC / (1 - hC) - 1)),
                     x * (E * (RE / (1 - hE) - 1)),
                     x * (rows$bP * (y - means$bP)))
  J <- matrix(0, ncol(equations), ncol(equations))
  weights <- list(bT = T, bC = C, bE = E, eta = shared * p * (1 - p),
                  gC = C * RC / (1 - hC), gE = E * RE / (1 - hE),
                  bP = as.numeric(rows$bP))
  for (name in blocks) {
    j <- index[[name]]
    J[j, j] <- -crossprod(x, x * weights[[name]]) / N
  }
  J[index$gC, index$bC] <-
    -2 * crossprod(x, x * (C * rC / ((1 - hC) * vC))) / N
  J[index$gE, index$bE] <-
    -2 * crossprod(x, x * (E * rE / ((1 - hE) * vE))) / N

  # Analytic derivatives of the seven-term AIPW-U numerator.
  L <- fitted_u$lambda
  H <- L * (1 - L)
  D <- means$bC - means$bE
  B <- -R + C / a * (RC - 1) + E * w * (2 - RE)
  dL <- -R * D - C / a * rC + E * w * rE
  gradient_u <- list(
    bT = R - T / e,
    bC = L * (-R + C / a) + H * B - 2 * D * H * C / a * rC / vC,
    bE = (1 - L) * (-R + E * w) - H * B + 2 * D * H * E * w * rE / vE,
    eta = shared * (H * dL - E * (1 - L) * w * rE +
                    D * H * ((1 - 2 * L) * B + E * w * (2 - RE))),
    gC = -H * dL + D * H * (-(1 - 2 * L) * B - C / a * RC),
    gE = H * dL + D * H * ((1 - 2 * L) * B + E * w * RE),
    bP = rep(0, N))
  derivative_u <- unlist(lapply(gradient_u, function(z) colMeans(x * z)), use.names = FALSE)
  adjustment_u <- solve(t(J), derivative_u)
  influence_u <- fitted_u$influence - drop(equations %*% adjustment_u) / q
  se_u <- fixed_se(influence_u, group)

  # Restricted fit with source-specific variance regressions about the common mean.
  pr <- p
  pr[shared] <- pmin(1 - 1e-6, pmax(1e-6, p[shared]))
  dp <- shared * p * (1 - p) * (p > 1e-6 & p < 1 - 1e-6)
  mP <- means$bC
  mP[shared] <- means$bP[shared]
  rP <- y - mP
  shared_C <- C * shared
  xp <- x[rows$bP, , drop = FALSE]
  v_internal <- v_external <- rep(1, N)
  xs <- x[shared, , drop = FALSE]
  v_internal[shared] <- fit_variance(xp, fits$bP, xs, C[rows$bP] == 1)
  v_external[shared] <- fit_variance(xp, fits$bP, xs, E[rows$bP] == 1)
  ratio <- v_internal / v_external
  den <- a * pr + (1 - pr) * ratio
  source_factor <- C + E * ratio
  control_weight <- pr * source_factor / den
  numerator_r <- R * (means$bT - mP) + T / e * rT - control_weight * rP
  dw_dp <- source_factor * ratio / den^2
  dw_dr <- pr * (E * a * pr - C * (1 - pr)) / den^2
  gradient_log_ratio <- -rP * dw_dr * ratio
  derivative_r <- c(colMeans(x * (R - T / e)),
                    colMeans(x * ((!shared) * (control_weight - R))),
                    colMeans(x * (-rP * dw_dp * dp)),
                    colMeans(x * (shared * (control_weight - R))),
                    colMeans(x * gradient_log_ratio), -colMeans(x * gradient_log_ratio))
  keep <- unlist(index[c("bT", "bC", "eta", "bP")], use.names = FALSE)
  hP <- numeric(N)
  hP[rows$bP] <- rowSums(qr.Q(fits$bP$qr)^2)
  qc <- shared_C * rP^2 / ((1 - hP) * v_internal)
  qe_r <- E * rP^2 / ((1 - hP) * v_external)
  equations_r <- cbind(equations[, keep], x * (qc - shared_C), x * (qe_r - E))
  J_r <- matrix(0, ncol(equations_r), ncol(equations_r))
  j <- seq_along(keep)
  jP <- 3L * k + seq_len(k)
  jvi <- length(keep) + seq_len(k)
  jve <- length(keep) + k + seq_len(k)
  J_r[j, j] <- J[keep, keep]
  J_r[jvi, jvi] <- -crossprod(x, x * qc) / N
  J_r[jve, jve] <- -crossprod(x, x * qe_r) / N
  J_r[jvi, jP] <- -2 * crossprod(x, x * (shared_C * rP / ((1 - hP) * v_internal))) / N
  J_r[jve, jP] <- -2 * crossprod(x, x * (E * rP / ((1 - hP) * v_external))) / N
  adjustment_r <- solve(t(J_r), derivative_r)
  influence_r <- (numerator_r - R * point["AIPW-R"] -
                    drop(equations_r %*% adjustment_r)) / q
  se_r <- fixed_se(influence_r, group)

  # The ECT is a separate two-group experiment with its own source regression.
  ect <- shared & (T == 1 | E == 1)
  xe <- x[ect, , drop = FALSE]
  Re <- R[ect]
  Ee <- 1 - Re
  ne <- sum(ect)  # n_ECT: eligible treated plus external records; trial count is sum(Re).
  qe <- mean(Re)
  pe_raw <- source_probability(xe, Re)
  pe <- pmin(.99, pmax(.01, pe_raw))
  we <- pe / (1 - pe)
  re <- rE[ect]
  equations_e <- cbind(xe * (Ee * re), xe * (Re - pe_raw))
  J_e <- matrix(0, 2L * k, 2L * k)
  j_mean <- seq_len(k)
  j_source <- k + seq_len(k)
  J_e[j_mean, j_mean] <- -crossprod(xe, xe * Ee) / ne
  J_e[j_source, j_source] <- -crossprod(xe, xe * (pe_raw * (1 - pe_raw))) / ne
  dpe <- pe_raw * (1 - pe_raw) * (pe_raw > .01 & pe_raw < .99)
  derivative_e <- c(colMeans(xe * (-Re + Ee * we)),
                     colMeans(xe * (-Ee * re * dpe / (1 - pe)^2)))
  adjustment_e <- solve(t(J_e), derivative_e)
  numerator_e <- (Re - Ee * we) * re
  influence_e <- (numerator_e - Re * point["AIPW"] -
                    drop(equations_e %*% adjustment_e)) / qe
  se_e <- fixed_se(influence_e, Re)

  methods <- c("ANOVA", "ANCOVA", "AIPW", "AIPW-R", "AIPW-U")
  result <- data.frame(design = c("RCT", "RCT", "ECT", "HCT", "HCT"),
                       estimator = methods, estimate = unname(point[methods]),
                       analytic_se = c(se_anova, se_ancova, se_e, se_r, se_u),
                       variance_method = c("HC2", "HC2", "Joint sandwich: 2 fixed eligible groups",
                                           "Joint sandwich: 3 fixed groups",
                                           "Joint sandwich: 3 fixed groups"))
  result$lower <- result$estimate - qnorm(.975) * result$analytic_se
  result$upper <- result$estimate + qnorm(.975) * result$analytic_se
  result[c("design", "estimator", "estimate", "analytic_se", "lower", "upper", "variance_method")]
}
