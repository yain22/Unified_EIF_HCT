library(UnifiedEIFHCT)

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
})

# Installed analytic workflow: independently check ANOVA's estimate and HC2 SE.
set.seed(20416)
n <- 600
cohort <- data.frame(R=rep(c(1,1,0),each=n/3),A=rep(c(1,0,0),each=n/3),
                     Y=rnorm(n),hba1c0=runif(n,6,9),age=runif(n,10,60),
                     duration=runif(n,2,9),male=rbinom(n,1,.5),pump=rbinom(n,1,.6))
cohort$Y <- cohort$Y - .3*cohort$A + .1*(cohort$hba1c0-7)
result <- analyze_cgm(cohort)
treated <- cohort$Y[cohort$A==1]
control <- cohort$Y[cohort$R==1 & cohort$A==0]
stopifnot(identical(result$estimator,c("ANOVA","ANCOVA","AIPW","AIPW-R","AIPW-U")),
          abs(result$estimate[1]-(mean(treated)-mean(control)))<1e-12,
          abs(result$analytic_se[1]^2-var(treated)/length(treated)-var(control)/length(control))<1e-12,
          all(is.finite(as.matrix(result[c("estimate","analytic_se","lower","upper")]))),
          all(result$analytic_se>0))

# Recover the restricted estimate independently using the pooled mean and
# source-specific Gamma fits. All synthetic baseline profiles are eligible.
x <- model.matrix(~ hba1c0 + age + duration + male + pump, cohort)
active <- cohort$A == 1
pooled <- !active
internal <- cohort$R[pooled] == 1
mean_fit <- lm.fit(x[pooled, ], cohort$Y[pooled])
squared <- mean_fit$residuals^2 / (1 - rowSums(qr.Q(mean_fit$qr)^2))
variance <- function(rows) {
  fit <- glm.fit(x[pooled, ][rows, ], squared[rows], family = Gamma(link = "log"),
                 control = glm.control(epsilon = 1e-12))
  exp(drop(x %*% coef(fit)))
}
nu <- data.frame(p = glm.fit(x, cohort$R, family = binomial())$fitted.values, e = .5,
                 m1 = drop(x %*% coef(lm.fit(x[active, ], cohort$Y[active]))),
                 mP = drop(x %*% coef(mean_fit)), rho = variance(internal)/variance(!internal))
stopifnot(diff(range(nu$rho)) > 0.01,
          abs(aipw_r(cohort, nu)$estimate - result$estimate[4]) < 1e-7)
bad <- cohort
bad$male[1] <- 2
stopifnot(inherits(try(analyze_cgm(bad),silent=TRUE),"try-error"),
          inherits(try(analyze_cgm(cohort[-8]),silent=TRUE),"try-error"))
