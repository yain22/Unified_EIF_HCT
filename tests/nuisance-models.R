library(UnifiedEIFHCT)

# Compare the built-in regressions with explicit training-fold predictions.
set.seed(187L)
n <- 480L
d <- data.frame(group = rep(1:3,each = n/3L), x = rnorm(n),
                z = rep(0:1, length.out = n))
d$fold <- rep(rep(1:2, each = 7L), length.out = n)
d$R <- as.integer(d$group < 3L)
d$A <- as.integer(d$group == 1L)
d$Y <- d$x + d$A * (.4 + d$x^2/2) + .2*d$z +
       (1 + .6*(d$group == 3L)) * rnorm(n)
W <- d[c("x","z")]
e <- ifelse(d$z==0,.45,.6)
nu <- data.frame(e=e, p=0, m1=0, m10=0, m0=0, mP=0, rho=0, v10=0, v0=0)
ext_nu <- data.frame(p=numeric(n),m0=numeric(n))
ect <- d$A==1 | d$R==0
for (k in 1:2) {
  test <- d$fold==k
  train <- d[!test,]
  test_data <- d[test,]
  participation <- glm(R ~ x + z,data=train,family=binomial())
  nu$p[test] <- predict(participation,test_data,type="response")
  ect_participation <- glm(R ~ x + z,data=subset(train,A==1 | R==0),family=binomial())
  ext_nu$p[test] <- predict(ect_participation,test_data,type="response")
  tr <- subset(train,A==1)
  controls <- subset(train,A==0)
  int <- subset(controls,R==1)
  ext <- subset(controls,R==0)
  m1 <- lm(Y ~ x + I(x^2) + z,data=tr)
  m10 <- lm(Y ~ x + I(x^2) + z,data=int)
  m0 <- lm(Y ~ x + I(x^2) + z,data=ext)
  pooled <- lm(Y ~ x + I(x^2) + z,data=controls)
  nu$m1[test] <- predict(m1,test_data)
  nu$m10[test] <- predict(m10,test_data)
  nu$m0[test] <- ext_nu$m0[test] <- predict(m0,test_data)
  nu$mP[test] <- predict(pooled,test_data)
  variance <- function(df, fit, rows) {
    df$square <- residuals(fit)^2 / (1 - hatvalues(fit))
    v <- glm(square ~ x+z,data=df[rows,],family=quasi("log","mu^2"),
             control=glm.control(epsilon=1e-10,maxit=100L))
    predict(v,test_data,type="response")
  }
  nu$v10[test] <- variance(int,m10,rep(TRUE,nrow(int)))
  nu$v0[test] <- variance(ext,m0,rep(TRUE,nrow(ext)))
  nu$rho[test] <- variance(controls,pooled,controls$R==1) /
                  variance(controls,pooled,controls$R==0)
}
spec <- ~ x + I(x^2) + z
compare <- function(actual, expected)
  stopifnot(isTRUE(all.equal(actual$components,expected$components,tolerance=1e-8)))
for (model in c("unrestricted","restricted")) {
  estimated <- aipw_hct(d,W=W,e=e,control_mean=model,os=spec,ps="GLM",variance_model=~x+z)
  compare(estimated,aipw_hct(d,nuisance=nu,control_mean=model))
}
compare(aipw_ect(d[ect,],W=W[ect,],os=spec,ps="GLM"),
        aipw_ect(d[ect,],nuisance=ext_nu[ect,]))
trial <- d$R==1
compare(aipw_rct(d[trial,],W=W[trial,],e=e[trial],os=spec),
        aipw_rct(d[trial,],nuisance=nu[trial,]))

# On the worked binary covariate these GLMs are saturated.
data("hybrid_trial")
for (model in c("unrestricted","restricted")) {
  empirical <- aipw_hct(hybrid_trial,W=hybrid_trial$x,e=.5,control_mean=model)
  mixed <- aipw_hct(hybrid_trial,W=hybrid_trial$x,e=.5,control_mean=model,
                    os="GLM",ps="GLM",variance_model="empirical")
  compare(mixed,empirical)
}
