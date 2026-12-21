library(UnifiedEIFHCT)

# Each row has equal mass. The second profile has twice as many external controls.
z <- expand.grid(value = c(-2, -1, 3), group = c("T", "I", "E"), x = 1:5)
z <- rbind(z, z[z$x == 2 & z$group == "E", ])
x <- z$x
treated <- z$group == "T"
internal <- z$group == "I"
external <- z$group == "E"
trial <- !external
p <- ave(as.numeric(trial), x)
e <- 1/2
cell <- interaction(x, z$group)
large <- (x == 3 & treated) | (x == 4 & internal) | (x == 5 & external)
residual <- z$value * (1 + external + 3 * large)
y <- residual + treated * x/5

# Apply one cutoff to the source and all outcome laws. Each arm excludes
# one profile when its conditional second moment exceeds 25.
inside <- function(y) ave(ave(y^2, cell), x, FUN = max) <= 25
keep <- inside(y)
stopifnot(all(keep == (x <= 2)))

moments <- function(y, w) {
  avg <- function(g, v) ave(w * g * v, x, FUN = sum) / ave(w * g, x, FUN = sum)
  mi <- avg(internal, y)
  me <- avg(external, y)
  data.frame(p = p, e = e, m1 = avg(treated, y), m10 = mi, m0 = me,
             v10 = avg(internal, (y - mi)^2), v0 = avg(external, (y - me)^2))
}

# Differentiate the target directly, recomputing both precisions on each path.
check_path <- function(fit, y, outcome, source = 0, covariate = 0) {
  target <- function(t) {
    pt <- plogis(qlogis(p) + t * source)
    m <- moments(y, 1 + t * outcome)
    wi <- pt * (1 - e) / m$v10
    we <- (1 - pt) / m$v0
    control <- (wi * m$m10 + we * m$m0) / (wi + we)
    weighted.mean(m$m1 - control, pt * (1 + t * covariate))
  }
  score <- covariate + (trial - p) * source + outcome
  h <- 1e-5
  derivative <- (target(h) - target(-h)) / (2 * h)
  stopifnot(max(abs(ave(outcome, cell))) < 1e-12,
            abs(target(0) - fit$estimate) < 1e-12,
            abs(derivative - mean(fit$influence * score)) < 1e-8)
  invisible(derivative)
}

# Unequal means. Only the covariate law changes outside the cutoff.
data <- data.frame(R = trial, A = treated, Y = y - 0.5 * external)
stopifnot(all(inside(data$Y) == keep))
fit <- aipw_u(data, moments(data$Y, 1))
check_path(fit, data$Y, keep * residual/4, keep * (x - 1.5), x - mean(x))

# Equal means. A localized external tilt changes the hybrid contrast.
data$Y <- y
eta <- moments(y, 1)
fit_u <- aipw_u(data, eta)
tilt <- tanh(residual)
external_score <- keep * external * (tilt - ave(tilt, cell))
stopifnot(check_path(fit_u, y, external_score) < 0)

# Clip and recenter the two control scores, then match their mean derivatives.
eta$mP <- eta$m10
eta$r_R <- eta$v10 / eta$v0
fit_r <- aipw_r(data, eta)
stopifnot(all(eta$v10 != eta$v0), max(abs(fit_r$influence - fit_u$influence)) < 1e-12)
d <- p * (1 - e) + (1 - p) * eta$r_R
b <- -p * (internal + eta$r_R * external) * residual / (mean(trial) * d)
u <- pmin(1, pmax(-1, b))
u <- u - ave(u, cell)
a <- -ave(residual * u, cell)
a_min <- ave(ifelse(treated, Inf, a), x, FUN = min)
pair <- u
pair[!treated] <- u[!treated] * a_min[!treated] / a[!treated]
shift <- ave(residual * pair, cell)
stopifnot(any(!treated & a - a_min > 1e-4), all(a_min > 0),
          max(abs(shift[!treated] + a_min[!treated])) < 1e-12,
          check_path(fit_r, y, pair) > 0)
