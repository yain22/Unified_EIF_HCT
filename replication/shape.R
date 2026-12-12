# Table of N-scaled iid variances for a fixed share and a precision share.
p <- pi_R <- 1/2
e <- 2/3
lambda <- p * (1 - e) / (p * (1 - e) + 1 - p)
c_weight <- 0.2 * lambda * (1 - lambda)
prob <- c(active = p * e, internal = p * (1 - e), external = 1 - p)

# The standardization term is zero with constant covariates.
trial <- function(z) (z/e - c_weight)/pi_R
internal <- function(z) (-lambda*z/(1-e) - c_weight +
                           c_weight*(z^2-1)/(1-e))/pi_R
external <- function(z) (p/(1-p)) * (-(1-lambda)*z +
                                       c_weight - c_weight*(z^2-1))/pi_R
normal_second <- function(score) {
  integrate(function(z) score(z)^2 * dnorm(z), -Inf, Inf)$value
}
exp_second <- function(sign) {
  integrate(function(x) external(sign * (x-1))^2 * dexp(x), 0, Inf)$value
}
fixed <- sum(prob * (c(1/e, -lambda/(1-e),
                         -p*(1-lambda)/(1-p))/pi_R)^2)
full <- prob["active"] * normal_second(trial) +
  prob["internal"] * normal_second(internal) +
  prob["external"] * c(normal_second(external), exp_second(1), exp_second(-1))
result <- data.frame(external_residual = c("Normal", "Exp(1) - 1", "1 - Exp(1)"),
                     fixed_share = unname(fixed), full_EIF = unname(full))
stopifnot(max(abs(full - c(4.528125, 4.77, 4.32))) < 1e-8)
print(result, row.names = FALSE)
