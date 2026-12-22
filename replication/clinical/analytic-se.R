# Each design uses the held-out influence contributions for its own sample.
if (!exists("clinical_nuisance", mode = "function"))
  source("replication/clinical/refit.R")

analytic_cgm <- function(d, fold = clinical_folds(d), e = .5, include_comparators = FALSE) {
  nu <- clinical_nuisance(d, fold)
  nu$p <- nu$p_used
  nu$e <- e
  nu$r_R <- nu$vP10 / nu$vP0
  r <- aipw_hct(d, nuisance = nu, control_mean = "restricted")
  u <- aipw_hct(d, nuisance = nu, control_mean = "unrestricted")

  trial <- d$R == 1
  eligible <- clinical_groups(d)$ect
  ext <- data.frame(p = nu$pE_used[eligible], m0 = nu$m0[eligible])
  arm <- aipw_rct(d[trial, , drop = FALSE], nuisance = nu[trial, , drop = FALSE])
  ect <- aipw_ect(d[eligible, , drop = FALSE], nuisance = ext)
  result <- data.frame(design = c("RCT", "ECT", "HCT", "HCT"),
      estimator = c("AIPW", "AIPW", "AIPW-R", "AIPW-U"),
      estimate = c(arm$estimate, ect$estimate, r$estimate, u$estimate),
      analytic_se = c(arm$se, ect$se, r$se, u$se),
      variance_method = "Influence function")
  if (include_comparators) {
    a <- d$A[trial]
    arm_fit <- function(design, method) {
      fit <- lm.fit(design, d$Y[trial])
      if (fit$rank < ncol(design)) stop("Trial regression is rank deficient.")
      # Under constant randomization the treatment residual is A - pi in the population.
      pi_hat <- mean(a)
      phi <- (a - pi_hat) * fit$residuals / (pi_hat * (1 - pi_hat))
      data.frame(design="RCT", estimator=method,
                 estimate=unname(fit$coefficients[ncol(design)]),
                 analytic_se=stats::sd(phi) / sqrt(length(phi)),
                 variance_method="Influence function")
    }
    result <- rbind(result, arm_fit(cbind(1, a), "ANOVA"),
                    arm_fit(cbind(clinical_design(d)[trial,,drop=FALSE], a), "ANCOVA"))
  }
  result$lower <- result$estimate - qnorm(.975) * result$analytic_se
  result$upper <- result$estimate + qnorm(.975) * result$analytic_se
  result[c("design","estimator","estimate","analytic_se","lower","upper","variance_method")]
}

# Section 7. The additional comparisons use full shared-sample fits.
clinical_six <- function(d) {
  if (!exists("gao_cgm", mode = "function"))
    source("replication/gao-comparators.R")
  aipw <- analytic_cgm(d)
  extra <- gao_cgm(d)
  extra$design <- "HCT-R"
  extra$variance_method <- c("Working ACW", "Working, selection treated as fixed")
  rbind(aipw, extra[names(aipw)])
}

# Run Rscript replication/clinical/analytic-se.R cohort.csv [result.csv] at the archive root.
if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  if (!length(args) || length(args) > 2L) stop("Supply a prepared cohort and optional output CSV.")
  d <- read_cohort(args[1L])
  result <- clinical_six(d)
  if (length(args) == 2L) utils::write.csv(result, args[2L], row.names=FALSE)
  print(result, row.names=FALSE, digits=7)
}
