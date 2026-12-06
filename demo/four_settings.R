library(UnifiedEIFHCT)

# Load the simulated observations and their prespecified fold assignments.
data("hybrid_trial", package = "UnifiedEIFHCT")
d <- hybrid_trial
with(d, table(R, A))

# Estimate the nuisance functions within a single covariate cell.
cell_fit <- function(z) {
  treated <- z$Y[z$A == 1]
  internal <- z$Y[z$R == 1 & z$A == 0]
  external <- z$Y[z$R == 0]
  data.frame(e = 0.5, p = mean(z$R), m1 = mean(treated),
             m10 = mean(internal), m0 = mean(external),
             v10 = var(internal), v0 = var(external),
             mP = mean(z$Y[z$A == 0]), rho = var(internal) / var(external),
             pE = mean(z$R[z$A == z$R]))
}

# Predict each record from the other fold.
eta <- data.frame(row.names = seq_len(nrow(d)))
for (k in 1:2) {
  train <- d[d$fold != k, ]
  test <- which(d$fold == k)
  cells <- do.call(rbind, lapply(split(train, train$x), cell_fit))
  eta[test, names(cells)] <- cells[as.character(d$x[test]), ]
}

# Restrict records and source probabilities for each design.
# Total analyzed sizes: n_HCT = nrow(d), n_RCT = sum(trial), n_ECT = sum(ect).
# The HCT/RCT trial count is sum(trial); the ECT trial count is sum(d$A).
trial <- d$R == 1
ect <- d$A == d$R
eta_E <- data.frame(p = eta$pE[ect], m0 = eta$m0[ect])
fits <- list("HCT-R" = aipw_r(d, eta),
             "HCT-U" = aipw_u(d, eta),
             RCT = aipw_rct(d[trial, ], eta[trial, ]),
             ECT = aipw_ect(d[ect, ], eta_E))

wald <- function(fit) {
  half <- qnorm(0.975) * fit$se
  c(estimate = fit$estimate, se = fit$se,
    lower = fit$estimate - half, upper = fit$estimate + half)
}
print(round(t(vapply(fits, wald, numeric(4))), 3))
