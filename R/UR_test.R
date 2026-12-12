# Paired Wald test of the HCT common control mean under iid mixture sampling.
UR_test <- function(data, nuisance = NULL, W = NULL, fold = NULL, e = NULL,
                    os = "empirical", ps = "empirical", conf.level = 0.95) {
  check_data(data, c("R", "A", "Y"))
  if (nrow(data) < 2L)
    stop("The paired test needs at least two observations.", call. = FALSE)
  if (!is.numeric(conf.level) || length(conf.level) != 1L || !is.finite(conf.level) ||
      conf.level <= 0 || conf.level >= 1)
    stop("conf.level must be a number strictly between zero and one.", call. = FALSE)

  if (is.null(nuisance) && is.null(fold)) {
    fold <- "fold"
    if (!fold %in% names(data))
      data[[fold]] <- evaluation_folds(data, NULL, "HCT-U")
  }
  unrestricted <- aipw_hct(data, nuisance = nuisance, W = W, fold = fold, e = e,
                           control_mean = "unrestricted", os = os, ps = ps)
  restricted <- aipw_hct(data, nuisance = nuisance, W = W, fold = fold, e = e,
                         control_mean = "restricted", os = os, ps = ps)
  difference <- unrestricted$estimate - restricted$estimate
  paired <- unrestricted$influence - restricted$influence
  se <- stats::sd(paired) / sqrt(nrow(data))
  result <- c(difference = difference, se = se, lower = NA_real_, upper = NA_real_,
              z = NA_real_, p.value = NA_real_)

  # Both shares are NA at external-only profiles and one at trial-only profiles.
  # A pooled and a separate fit can differ by sampling noise at one profile
  # even though their limiting null shares must coincide.
  if (is.null(nuisance) && nrow(unique(baseline_values(data, W, fold))) == 1L) {
    warning("Only one baseline profile. The limiting null shares coincide for these fits. Wald inference is unavailable.",
            call. = FALSE)
    return(result)
  }
  tol <- 64 * .Machine$double.eps
  if (!any(abs(unrestricted$lambda - restricted$lambda) > tol, na.rm = TRUE)) {
    warning("The fitted internal-control shares coincide. Wald inference is unavailable.",
            call. = FALSE)
    return(result)
  }
  scale <- max(unrestricted$se, restricted$se)
  if (!is.finite(se) || se <= tol * scale) {
    warning("The paired standard error is zero at numerical precision or nonfinite. Wald inference is unavailable.",
            call. = FALSE)
    return(result)
  }
  half <- stats::qnorm((1 - conf.level) / 2, lower.tail = FALSE) * se
  z <- difference / se
  result[c("lower", "upper", "z", "p.value")] <-
    c(difference - half, difference + half, z, 2 * stats::pnorm(-abs(z)))
  result
}
