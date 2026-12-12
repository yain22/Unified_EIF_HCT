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
expanded <- analyze_cgm(cohort, include_comparators=TRUE)
stopifnot(identical(result,expanded[1:4,]))
treated <- cohort$Y[cohort$A==1]
control <- cohort$Y[cohort$R==1 & cohort$A==0]
stopifnot(identical(result$estimator,c("AIPW","AIPW","AIPW-R","AIPW-U")),
          identical(expanded$estimator[5:6],c("ANOVA","ANCOVA")),
          abs(expanded$estimate[5]-(mean(treated)-mean(control)))<1e-12,
          abs(expanded$analytic_se[5]^2-var(treated)/length(treated)-var(control)/length(control))<1e-12,
          all(is.finite(as.matrix(result[c("estimate","analytic_se","lower","upper")]))),
          all(result$analytic_se>0))

# Independently reconstruct both held-out HCT scores and their training variances.
set.seed(9302026L)
fold <- integer(n)
for (ids in list(which(cohort$A == 1), which(cohort$R == 1 & cohort$A == 0),
                 which(cohort$R == 0))) {
  fold[ids] <- sample(rep(1:2, length.out=length(ids)))
}
x <- model.matrix(~ hba1c0 + age + duration + male + pump, cohort)
active <- cohort$A == 1
nu <- data.frame(p=numeric(n), e=.5, m1=numeric(n), mP=numeric(n), r_R=numeric(n),
                 m10=numeric(n), m0=numeric(n), v10=numeric(n), v0=numeric(n))
for (k in 1:2) {
  test <- fold == k
  train <- !test
  controls <- train & !active
  mP <- lm.fit(x[controls, ],cohort$Y[controls])
  squared <- mP$residuals^2
  internal <- cohort$R[controls] == 1
  nu$r_R[test] <- mean(squared[internal]) / mean(squared[!internal])
  for (source in c("10","0")) {
    group <- controls & cohort$R == as.integer(source == "10")
    mean_fit <- lm.fit(x[group,], cohort$Y[group])
    variance_fit <- glm.fit(x[group,], mean_fit$residuals^2, family=Gamma(link="log"),
                            control=glm.control(epsilon=1e-14, maxit=100L))
    nu[[paste0("m",source)]][test] <- drop(x[test,] %*% coef(mean_fit))
    nu[[paste0("v",source)]][test] <- exp(drop(x[test,] %*% coef(variance_fit)))
  }
  pr <- glm.fit(x[train, ],cohort$R[train],family=binomial())
  nu$p[test] <- pmin(.99,pmax(.01,plogis(drop(x[test, ] %*% coef(pr)))))
  nu$m1[test] <- drop(x[test, ] %*% coef(lm.fit(x[train & active, ],cohort$Y[train & active])))
  nu$mP[test] <- drop(x[test, ] %*% coef(mP))
}
stopifnot(length(unique(nu$r_R)) == 2L,
          abs(aipw_hct(cohort,nu,control_mean="restricted")$estimate - result$estimate[3]) < 1e-7,
          abs(aipw_hct(cohort,nu,control_mean="unrestricted")$estimate - result$estimate[4]) < 1e-7)
# Independently check the held-out randomized contrast and its fixed-count sandwich.
trial <- cohort$R==1
y <- cohort$Y
h <- (2*cohort$A-1)*2*y
training_term <- numeric(n)
for (k in 1:2) {
  test <- trial & fold==k
  for (a in 0:1) {
    train <- trial & fold!=k & cohort$A==a
    fit <- lm.fit(x[train, ],y[train])
    w <- (2*a-1)*(1-2*(cohort$A[test]==a))
    h[test] <- h[test]+w*drop(x[test, ] %*% coef(fit))
    gradient <- crossprod(x[test, ],w)
    slope <- solve(crossprod(x[train, ]),gradient)
    training_term[train] <- fit$residuals*drop(x[train, ] %*% slope)
  }
}
s <- split((h+training_term)[trial],interaction(fold[trial],cohort$A[trial]))
stopifnot(abs(mean(h[trial])-result$estimate[1])<1e-10,
          abs(sqrt(sum(lengths(s)*vapply(s,var,numeric(1))))/sum(trial)-result$analytic_se[1])<1e-8)
bad <- cohort
bad$male[1] <- 2
stopifnot(inherits(try(analyze_cgm(bad),silent=TRUE),"try-error"),
          inherits(try(analyze_cgm(cohort[-8]),silent=TRUE),"try-error"))
