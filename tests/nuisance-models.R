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
  variance <- function(df, fit) {
    df$square <- residuals(fit)^2
    v <- glm(square ~ x+z,data=df,family=quasi("log","mu^2"),
             control=glm.control(epsilon=1e-10,maxit=100L))
    predict(v,test_data,type="response")
  }
  nu$v10[test] <- variance(int,m10)
  nu$v0[test] <- variance(ext,m0)
  pooled_squares <- residuals(pooled)^2
  nu$rho[test] <- mean(pooled_squares[controls$R == 1]) /
                  mean(pooled_squares[controls$R == 0])
}
spec <- ~ x + I(x^2) + z
compare <- function(actual, expected)
  stopifnot(isTRUE(all.equal(actual$components,expected$components,tolerance=1e-8)))
for (model in c("unrestricted","restricted")) {
  estimated <- aipw_hct(d,W=W,e=e,control_mean=model,os=spec,ps="GLM")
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
                    os="GLM",ps="GLM")
  compare(mixed,empirical)
}

# Check each binary-covariate fold against the ratios of mean squared residuals.
predict_fold <- getFromNamespace("fit_strata", "UnifiedEIFHCT")
u <- predict_fold(hybrid_trial, "x", "fold", .5, "HCT-U")
r <- predict_fold(hybrid_trial, "x", "fold", .5, "HCT-R")
for (k in unique(hybrid_trial$fold)) {
  held <- hybrid_trial$fold == k
  controls <- subset(hybrid_trial[!held, ], A == 0)
  squares <- (controls$Y - ave(controls$Y, controls$x))^2
  ratio <- mean(squares[controls$R == 1]) / mean(squares[controls$R == 0])
  stopifnot(max(abs(r$r_R[held] - ratio)) < 1e-12)
  for (x in unique(controls$x)) {
    at_x <- held & hybrid_trial$x == x
    values <- split(controls$Y[controls$x == x], controls$R[controls$x == x])
    mse <- vapply(values, function(y) mean((y - mean(y))^2), numeric(1))
    stopifnot(max(abs(u$v10[at_x] - mse["1"])) < 1e-12,
              max(abs(u$v0[at_x] - mse["0"])) < 1e-12)
  }
}

# Balanced groups with a mean gap and an omitted, independent baseline term z.
d <- expand.grid(x = 0:1, group = 1:3, z = c(-1, 1), error = c(-1, 1), fold = 1:2)
d$R <- as.integer(d$group != 3)
d$A <- as.integer(d$group == 1)
gap <- 2 * d$x - 1
v <- with(d, ifelse(group == 2, 1 + 3*x, 4 - 3*x))
d$Y <- with(d, 1 + x + A - (1 - R)*gap + z + sqrt(v)*error)
u <- predict_fold(d, "x", "fold", .5, "HCT-U", os = "GLM", ps = "GLM")
r <- predict_fold(d, "x", "fold", .5, "HCT-R", os = "GLM", ps = "GLM")
for (g in 2:3) for (x in 0:1) {
  rows <- d$group == g & d$x == x
  separate <- d$Y[rows] - (if (g == 2) u$m10[rows] else u$m0[rows])
  pooled <- d$Y[rows] - r$mP[rows]
  expected <- (if (g == 2) 1 else -1) * (2*x - 1)/2
  stopifnot(abs(mean(separate)) < 1e-10, abs(mean(pooled) - expected) < 1e-10,
            all(abs(mean(separate^2) - (v[rows] + 1)) < 1e-10),
            abs(mean(pooled^2) - mean(separate^2) - expected^2) < 1e-10)
}
stopifnot(max(abs(r$r_R - 1)) < 1e-10,
          abs(aipw_u(d, u)$estimate - aipw_r(d, r)$estimate - 3/14) < 1e-10)
