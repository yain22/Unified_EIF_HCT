library(UnifiedEIFHCT)

# An exactly enumerable law with two covariate levels, unequal control means
# and non-symmetric outcome distributions within each group.
z <- expand.grid(y_index = 1:3, group = c("T", "I", "E"), x = 0:1,
                 stringsAsFactors = FALSE)
treated <- z$group == "T"
internal <- z$group == "I"
external <- z$group == "E"
trial <- !external
z$y <- c(-1, 0, 2)[z$y_index] * (1 + 0.5 * internal) +
  2 * treated - 0.4 * external + z$x * (0.8 * internal - 0.2 * external)
counts <- c(1, 2, 1)[z$y_index] * ifelse(external & z$x == 1, 2, 1)
id <- rep(seq_len(nrow(z)), counts)
baseline <- counts / sum(counts)
strata <- interaction(z$x, z$group)
by_group <- function(v) ave(v, strata, FUN = sum)
by_x <- function(v) ave(v, z$x, FUN = sum)
source_mass <- by_x(baseline * trial)
x_mass <- by_x(baseline)
p <- source_mass / x_mass
e <- by_x(baseline * treated) / source_mass
conditional <- baseline / by_group(baseline)

# Evaluate the parameter directly under a joint law; no estimator code enters.
parameters <- function(w) {
  trial_mass <- by_x(w * trial)
  pi <- trial_mass / by_x(w)
  prop <- by_x(w * treated) / trial_mass
  moment <- function(g, y) by_x(w * g * y) / by_x(w * g)
  m1 <- moment(treated, z$y)
  mi <- moment(internal, z$y)
  me <- moment(external, z$y)
  vi <- moment(internal, (z$y - mi)^2)
  ve <- moment(external, (z$y - me)^2)
  li <- pi * (1 - prop) * ve / (pi * (1 - prop) * ve + (1 - pi) * vi)
  target <- sum(w * trial * (m1 - li * mi - (1 - li) * me)) / sum(w * trial)
  list(target = target, eta = data.frame(p = pi, e = prop, m1 = m1,
                                         m10 = mi, m0 = me, v10 = vi, v0 = ve))
}
observed <- data.frame(R = as.integer(trial), A = as.integer(treated), Y = z$y)
eta <- parameters(baseline)$eta
fit <- aipw_hct(observed[id, ], eta[id, ], control_mean = "unrestricted")
stopifnot(abs(fit$estimate - parameters(baseline)$target) < 1e-12)

# Perturb the covariate distribution, source membership, and each of the three
# conditional outcome laws separately. The known randomization law stays fixed.
law <- function(t, path) {
  x_weights <- x_mass * exp(t * z$x * (path == "covariate"))
  x_weights <- x_weights / sum(x_weights[!duplicated(z$x)])
  pt <- plogis(qlogis(p) + t * (1 - 2 * z$x) * (path == "source"))
  group_mass <- ifelse(treated, pt * e, ifelse(internal, pt * (1 - e), 1 - pt))
  tilt <- (z$y + 0.2 * z$y^2) * (z$group == path)
  conditional_t <- conditional * exp(t * tilt)
  x_weights * group_mass * conditional_t / by_group(conditional_t)
}
for (path in c("covariate", "source", "T", "I", "E")) {
  h <- 1e-5
  plus <- law(h, path)
  minus <- law(-h, path)
  score <- (log(plus) - log(minus)) / (2 * h)
  finite_derivative <- (parameters(plus)$target - parameters(minus)$target) / (2 * h)
  stopifnot(abs(mean(fit$influence * score[id]) - finite_derivative) < 1e-8)
}

# Retain the observation law appropriate to each design and renormalize its
# mass before differentiating. The ECT source odds then use only treated
# trial participants and external controls.
rct_index <- id[trial[id]]
ect_mask <- treated | external
ect_index <- id[ect_mask[id]]
ect_eta <- function(w) {
  data.frame(p = by_x(w * treated) / by_x(w * ect_mask),
             m0 = by_x(w * external * z$y) / by_x(w * external))
}
rct_fit <- aipw_rct(observed[rct_index, ], eta[rct_index, ])
ect_fit <- aipw_ect(observed[ect_index, ], ect_eta(baseline)[ect_index, ])
reduced_targets <- function(w) {
  conditional_mean <- function(g) by_x(w * g * z$y) / by_x(w * g)
  m1 <- conditional_mean(treated)
  mi <- conditional_mean(internal)
  me <- conditional_mean(external)
  c(rct = sum(w * trial * (m1 - mi)) / sum(w * trial),
    ect = sum(w * treated * (m1 - me)) / sum(w * treated))
}
for (path in c("covariate", "source", "T", "I", "E")) {
  h <- 1e-5
  plus <- law(h, path)
  minus <- law(-h, path)
  derivatives <- (reduced_targets(plus) - reduced_targets(minus)) / (2 * h)
  design_score <- function(mask, index) {
    (log(plus[index] / sum(plus[mask])) -
       log(minus[index] / sum(minus[mask]))) / (2 * h)
  }
  stopifnot(abs(derivatives["rct"] -
              mean(rct_fit$influence * design_score(trial, rct_index))) < 1e-8,
            abs(derivatives["ect"] -
              mean(ect_fit$influence * design_score(ect_mask, ect_index))) < 1e-8)
}
