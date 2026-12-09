# Analytic inference for the five primary CGM comparisons.
# Run from the package root after preparing the eight-column cohort d:
# source("replication/clinical/analytic-se.R"); analytic_cgm(d)
# RCT: OLS HC2. HCT: joint sandwich conditional on the three observed group
# counts. ECT: its eligible sample, conditional on treated/external counts.
# The sandwich includes the full-sample nuisance fits. Training leverages are
# held at their fitted values in the Jacobian, as in the simulation analysis.
# Regularity requires nonsingular estimating equations and no limiting fitted
# probability exactly at a clipping boundary. Intervals concern the procedure's
# population root; its target interpretation needs the stated model assumptions.
if (!exists("clinical_estimates", mode = "function"))
  source("replication/clinical/refit.R")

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
  ye <- y[ect]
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
