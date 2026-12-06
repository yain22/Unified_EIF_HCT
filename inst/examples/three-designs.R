library(UnifiedEIFHCT)

# One binary covariate, a known 1:1 randomization, and two control means.
set.seed(10423)
n <- 1800
x <- rbinom(n, 1, 0.5)
r <- rbinom(n, 1, plogis(0.3 - 0.5 * x))
a <- r * rbinom(n, 1, 0.5)
mu <- ifelse(a == 1, 2 + x, ifelse(r == 1, 1 + x, 0.5 + 0.5 * x))
d <- data.frame(R = r, A = a, Y = rnorm(n, mu, ifelse(r == 0, 1.5, 1)), x = x)
fold <- sample(rep(1:2, length.out = n))
eta <- data.frame(p = rep(NA_real_, n), e = 0.5, m1 = NA_real_, m10 = NA_real_,
                  m0 = NA_real_, v10 = NA_real_, v0 = NA_real_)
p_ect <- rep(NA_real_, n)
ect_rows <- d$R == d$A

# On each held-out fold, use cell means and variances from the other fold.
# Source probabilities refer to the records retained under each design.
for (k in 1:2) {
  for (level in 0:1) {
    train <- d[fold != k & x == level, ]
    predict_rows <- fold == k & x == level
    treatment <- train$Y[train$A == 1]
    internal <- train$Y[train$R == 1 & train$A == 0]
    external <- train$Y[train$R == 0]
    eta[predict_rows, c("p", "m1", "m10", "m0", "v10", "v0")] <-
      as.list(c(mean(train$R), mean(treatment), mean(internal), mean(external),
                var(internal), var(external)))
    p_ect[predict_rows] <- mean(train$R[train$R == train$A])
  }
}
hct <- aipw_u(d, eta)
rct <- aipw_rct(d[r == 1, ], eta[r == 1, ])
ect_eta <- data.frame(p = p_ect[ect_rows], m0 = eta$m0[ect_rows])
ect <- aipw_ect(d[ect_rows, ], ect_eta)
results <- list(RCT = rct, ECT = ect, HCT = hct)
print(t(vapply(results, function(fit) c(estimate = fit$estimate, se = fit$se),
               numeric(2))))
