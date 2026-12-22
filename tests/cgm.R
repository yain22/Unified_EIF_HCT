library(UnifiedEIFHCT)

expect_cgm_error <- function(expr, text) {
  err <- tryCatch(expr, error = identity)
  stopifnot(inherits(err, "error"), grepl(text, conditionMessage(err), fixed = TRUE))
}

# Entirely synthetic study tables exercise screening and measurement choices.
local({
  scratch <- tempfile("cgm-example-")
  dir.create(scratch)
  scratch <- normalizePath(scratch, winslash = "/", mustWork = TRUE)
  stopifnot(identical(dirname(scratch), normalizePath(tempdir(), winslash = "/", mustWork = TRUE)),
            startsWith(basename(scratch), "cgm-example-"))
  previous <- getwd()
  on.exit({setwd(previous); unlink(scratch, recursive = TRUE)}, add = TRUE)
  setwd(scratch)
  dir.create("trial")
  registry <- "Registry - Longitudinal/Data Tables"
  dir.create(registry, recursive = TRUE)
  summary <- data.frame(PtID = paste0("synthetic-trial-",1:4),
    TxGroup = c("RT-CGM","Control","RT-CGM","Control"),
    Gender = c("M","F","F","M"), InsulinModality = c("Pump","Injections","Pump","Injections"),
    AgeAsOfRandDt = c(20,30,40,50), DavDiabetes = c(5,10,15,20))
  labs <- data.frame(PtID = rep(summary$PtID,2),
    Visit = rep(c("Randomization","Phase 1: 26 week"),each=4),
    LabA1cResult = c(8,8.2,7.5,9,7.6,8.1,7.0,NA))
  write.csv(summary,"trial/tblAPtSummary.csv",row.names=FALSE)
  write.csv(labs,"trial/tblALabHbA1c.csv",row.names=FALSE)
  visits <- data.frame(PtID=c("synthetic-a","synthetic-b","synthetic-c","synthetic-d","synthetic-d"),
    Visit=c("one","one","one","one","two"), ExamDtMnC=c(0,0,0,0,12),
    age=30,diabDur=10,Pt_Gender="F",Pt_InsulinDeliveryMethod="insulin pump",
    CGMUsed=c("no","no","yes","no","no"))
  registry_labs <- data.frame(
    PtID=c(rep("synthetic-a",4),"synthetic-b","synthetic-c",rep("synthetic-d",3)),
    HbA1cImputeDtMnC=c(0,6,6,6,0,0,0,12,18),
    Method=c("lab","lab","lab","dca",rep("lab",5)),
    HbA1c=c(7.5,6.8,7.0,8.5,10.2,7,7,7.1,6.9))
  write.table(visits,file.path(registry,"VisitsLong.txt"),sep="|",row.names=FALSE,quote=FALSE)
  write.table(registry_labs,file.path(registry,"Hba1cLong.txt"),sep="|",row.names=FALSE,quote=FALSE)
  cohort <- prepare_cgm_cohort("trial", "Registry - Longitudinal")
  stopifnot(nrow(cohort)==4L, sum(cohort$R==1)==3L, sum(cohort$R==0)==1L,
            identical(names(cohort),c("R","A","Y","hba1c0","age","duration","male","pump")),
            abs(cohort$Y[cohort$R==0] + .6)<1e-12)
  # The later index of synthetic-d is not substituted for its first eligible index.
  utils::tar("studies.tar.gz",files=c("trial","Registry - Longitudinal"),
             compression="gzip",tar="internal")
  stopifnot(identical(cohort,prepare_cgm_cohort("studies.tar.gz","studies.tar.gz")))

  # A similarly named field can describe a different measurement.
  names(labs)[3L] <- "LabA1cResultAlternative"
  write.csv(labs, "trial/tblALabHbA1c.csv", row.names = FALSE)
  expect_cgm_error(prepare_cgm_cohort("trial", registry), "LabA1cResult")
  names(visits)[8L] <- "CGMUsedPreviously"
  write.table(visits, file.path(registry, "VisitsLong.txt"), sep = "|",
              row.names = FALSE, quote = FALSE)
  expect_cgm_error(prepare_cgm_cohort("studies.tar.gz", registry), "CGMUsed")
  names(registry_labs)[4L] <- "HbA1cTrend"
  write.table(registry_labs, file.path(registry, "Hba1cLong.txt"), sep = "|",
              row.names = FALSE, quote = FALSE)
  names(visits)[8L] <- "CGMUsed"
  write.table(visits, file.path(registry, "VisitsLong.txt"), sep = "|",
              row.names = FALSE, quote = FALSE)
  expect_cgm_error(prepare_cgm_cohort("studies.tar.gz", registry), "HbA1c")
  summary <- cbind(summary, Gender = summary$Gender)
  write.csv(summary, "trial/tblAPtSummary.csv", row.names = FALSE)
  expect_cgm_error(prepare_cgm_cohort("trial", registry), "Gender")
})

# Use two trial-only profiles to check design-specific eligibility.
set.seed(20416)
n <- 600
cohort <- data.frame(R=rep(c(1,1,0),each=n/3),A=rep(c(1,0,0),each=n/3),
                     Y=rnorm(n),hba1c0=runif(n,6,9),age=runif(n,10,60),
                     duration=runif(n,2,9),male=rbinom(n,1,.5),pump=rbinom(n,1,.6))
cohort$Y <- cohort$Y - .3*cohort$A + .1*(cohort$hba1c0-7)
cohort$age[c(1, 201)] <- 7
result <- analyze_cgm(cohort)

expect_cgm_error(analyze_cgm(cohort, hybrid_contrast = NA), "hybrid_contrast")
expect_cgm_error(analyze_cgm(cohort, TRUE, TRUE), "separate calls")
for (invalid in list(NULL, 0, 1, NA_real_, Inf, c(.2, .8), "0.5", matrix(.5)))
  expect_cgm_error(analyze_cgm(cohort, e = invalid), "probability")
# Both analyses must use identical splits and preserve the caller's RNG stream.
expanded <- withr::with_seed(42L, {
  before <- RNGkind()
  fit <- analyze_cgm(cohort, include_comparators = TRUE)
  stopifnot(identical(before, RNGkind()),
            identical(runif(3), withr::with_seed(42L, runif(3))))
  fit
}, .rng_kind = "L'Ecuyer-CMRG")
stopifnot(identical(result,expanded[1:4,]))
treated <- cohort$Y[cohort$A==1]
control <- cohort$Y[cohort$R==1 & cohort$A==0]
stopifnot(identical(result$estimator,c("AIPW","AIPW","AIPW-R","AIPW-U")),
          identical(expanded$estimator[5:6],c("ANOVA","ANCOVA")),
          abs(expanded$estimate[5]-(mean(treated)-mean(control)))<1e-12,
          all(is.finite(as.matrix(result[c("estimate","analytic_se","lower","upper")]))),
          all(result$analytic_se>0))

# Check both randomized regressions via arm-specific residual sums of squares.
trial <- cohort$R == 1
active <- cohort$A == 1
shared <- with(cohort, age >= 8 & duration >= 1 & hba1c0 < 10)
eligible <- shared & (active | !trial)
x <- model.matrix(~ hba1c0 + age + duration + male + pump, cohort)
ancova <- lm(Y ~ A + hba1c0 + age + duration + male + pump, data = cohort[trial, ])
arm <- cohort$A[trial]
n_trial <- length(arm)
residual_variance <- function(u) {
  v <- split(u, arm)
  n_trial / (n_trial - 1) * sum(vapply(v, function(x) sum(x^2) / length(x)^2, 0.0))
}
anova_fit <- lm(Y ~ A, data = cohort[trial, ])
expected <- c(residual_variance(resid(anova_fit)), residual_variance(resid(ancova)))
stopifnot(all(expanded$variance_method == "Influence function"),
          abs(expanded$estimate[6] - coef(ancova)["A"]) < 1e-12,
          max(abs(expanded$analytic_se[5:6]^2 - expected)) < 1e-12)

# Reconstruct the five common folds before applying the ECT eligibility rule.
set.seed(9302026L)
fold <- integer(n)
for (ids in list(which(active), which(trial & !active), which(!trial)))
  fold[ids] <- sample(rep(1:5, length.out = length(ids)))

nu <- data.frame(p = numeric(n), m1 = 0, mP = 0, r_R = 0, m10 = 0, m0 = 0,
                 v10 = 0, v0 = 0)
pE <- numeric(n)
y <- cohort$Y
for (k in 1:5) {
  test <- fold == k
  train <- !test
  controls <- train & !active
  pooled <- controls & shared
  mP <- lm.fit(x[pooled, ], y[pooled])
  fitted_pool <- drop(x %*% coef(mP))
  for (source in c("10", "0")) {
    group <- controls & (trial == (source == "10"))
    fit <- lm.fit(x[group, ], y[group])
    variance <- glm.fit(x[group, ], fit$residuals^2, family = Gamma(link = "log"),
                        control = glm.control(epsilon = 1e-14, maxit = 100L))
    nu[[paste0("m", source)]][test] <- drop(x[test, ] %*% coef(fit))
    nu[[paste0("v", source)]][test] <- exp(drop(x[test, ] %*% coef(variance)))
    if (source == "10")
      fitted_pool[!shared] <- drop(x[!shared, ] %*% coef(fit))
  }
  squared <- (y - fitted_pool)^2
  nu$r_R[test] <- mean(squared[controls & trial]) / mean(squared[!trial & train])
  nu$mP[test] <- fitted_pool[test]
  treated_fit <- lm.fit(x[train & active, ], y[train & active])
  nu$m1[test] <- drop(x[test, ] %*% coef(treated_fit))
  predict_source <- function(use) {
    fit <- glm.fit(x[use, ], cohort$R[use], family = binomial(),
                   control = glm.control(epsilon = 1e-10, maxit = 100L))
    pmin(.99, pmax(.01, plogis(drop(x[test, ] %*% coef(fit)))))
  }
  nu$p[test] <- ifelse(shared[test], predict_source(train & shared), 1)
  pE[test] <- predict_source(train & eligible)
}
stopifnot(length(unique(nu$r_R)) == 5L, sum(eligible) == 399L)

# Each SE uses all records in its own design, including eligible external controls.
hE <- ifelse(trial, 1, -pE / (1 - pE)) * (y - nu$m0)
thetaE <- sum(hE[eligible]) / sum(trial & eligible)
phiE <- (hE[eligible] - trial[eligible] * thetaE) / mean(trial[eligible])
for (allocation in c(0.5, 229/442)) {
  nu$e <- allocation
  hA <- with(nu, m1 - m10 + active * (y - m1) / e - (!active) * (y - m10) / (1 - e))
  r <- aipw_hct(cohort, nu, control_mean = "restricted")
  u <- aipw_hct(cohort, nu, control_mean = "unrestricted")
  estimates <- c(mean(hA[trial]), thetaE, r$estimate, u$estimate)
  contributions <- list(hA[trial] - estimates[1], phiE, r$influence, u$influence)
  se <- vapply(contributions, sd, numeric(1)) / sqrt(lengths(contributions))
  fits <- analyze_cgm(cohort, e = allocation)
  stopifnot(all(fits$variance_method == "Influence function"),
            max(abs(fits$estimate - estimates)) < 1e-7,
            max(abs(fits$analytic_se - se)) < 1e-7,
            max(abs(fits$lower - (estimates - qnorm(.975) * se))) < 1e-7,
            max(abs(fits$upper - (estimates + qnorm(.975) * se))) < 1e-7)

  # Difference the two held-out contributions participant by participant.
  paired <- analyze_cgm(cohort, hybrid_contrast = TRUE, e = allocation)
  gap <- fits$estimate[4] - fits$estimate[3]
  se <- fits$analytic_se[3:4]
  stopifnot(abs(paired$paired_se - sd(u$influence - r$influence) / sqrt(n)) < 1e-7,
            abs(paired$covariance_UR - cov(u$influence, r$influence) / n) < 1e-8,
            nrow(paired) == 1L, paired$allocation == allocation,
            abs(paired$difference - gap) < 1e-12,
            max(abs(c(paired$se_R, paired$se_U) - se)) < 1e-12,
            abs(paired$paired_se^2 - (sum(se^2) - 2 * paired$covariance_UR)) < 1e-12,
            abs(paired$z - gap / paired$paired_se) < 1e-10,
            abs(paired$p_value - 2 * pnorm(-abs(paired$z))) < 1e-12,
            max(abs(c(paired$lower, paired$upper) -
                    (gap + qnorm(c(.025, .975)) * paired$paired_se))) < 1e-12)
}

bad <- cohort
bad$male[1] <- 2
stopifnot(inherits(try(analyze_cgm(bad),silent=TRUE),"try-error"),
          inherits(try(analyze_cgm(cohort[-8]),silent=TRUE),"try-error"))
duplicate <- cbind(cohort, Y = cohort$Y + 1)
expect_cgm_error(analyze_cgm(duplicate), "exactly once")
matrix_y <- cohort
matrix_y$Y <- cbind(cohort$Y, -cohort$Y)
expect_cgm_error(analyze_cgm(matrix_y), "numeric")
expect_cgm_error(analyze_cgm(cohort[trial, ]), "external controls")
expect_cgm_error(analyze_cgm(cohort[1:409, ]), "two records per fold")
for (flag in list(2, NA, NULL, c(TRUE, FALSE), "yes", matrix(TRUE)))
  expect_cgm_error(analyze_cgm(cohort, include_comparators = flag), "include_comparators")

# Both sources occur at age 25, but the younger and older groups separate.
bad <- cohort
bad$age <- 25 + (2 * bad$R - 1) * 10 * (bad$hba1c0 > 7)
expect_cgm_error(analyze_cgm(bad), "separation and insufficient overlap")
bad$age <- 17 + 16 * bad$R + (cohort$age - 35) / 50
expect_cgm_error(suppressWarnings(analyze_cgm(bad)), "Complete separation")
