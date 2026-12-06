# Refit AIPW-U at one hybrid contrast for both trial enrollments.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Supply the number of repetitions per enrollment (2 through 5000).")
B <- as.integer(args[1L])
stopifnot(!is.na(B), B >= 2L, B <= 5000L)
source("R/precision_share.R")
source("R/fit_strata.R")
source("R/estimators.R")
source("replication/simulation/joint-sandwich.R")
target <- .15

simulate_one <- function(b, nt, nc, ne, a) {
  nr <- nt + nc
  set.seed(52461004L + 100000L * (nr == 500L) + b)
  xe <- matrix(rnorm(ne * 10L), ncol = 10L)
  err_e <- rnorm(ne)
  xt <- matrix(rnorm(nt * 10L), ncol = 10L)
  xc <- matrix(rnorm(nc * 10L), ncol = 10L)
  err_t <- rnorm(nt)
  err_c <- rnorm(nc)
  x <- rbind(xt, xc, xe)
  x1 <- x[, 1]
  x5 <- x[, 1:5]
  f <- .5 + (.6 / sqrt(5)) * rowSums(x5) + (.25 / sqrt(5)) * rowSums(x5^2)
  d <- setNames(as.data.frame(x), paste0("X", 1:10))
  d$R <- rep(c(1L, 0L), c(nr, ne))
  d$A <- rep(c(1L, 0L), c(nt, nc + ne))
  error <- c(err_t, exp(.2 * xc[, 1]) * err_c, exp(-.2 * xe[, 1]) * err_e)
  d$Y <- f + error - (1 - d$R) * x1 - (1 - d$R) * a

  group <- factor(rep(c("T", "C", "E"), c(nt, nc, ne)), levels = c("T", "C", "E"))
  fitted <- fit_hybrid_sandwich(d, group)
  data.frame(estimate = unname(fitted$estimate), se = unname(fitted$se))
}

for (nr in c(250L, 500L)) {
  nt <- if (nr == 250L) 167L else 333L
  nc <- nr - nt
  ne <- 2L * nr
  external <- function(z) plogis(log(ne / nc) + .8 * z)
  k0 <- integrate(function(z) external(z) * dnorm(z), -Inf, Inf, rel.tol = 1e-12)$value
  k1 <- integrate(function(z) z * external(z) * dnorm(z), -Inf, Inf, rel.tol = 1e-12)$value
  a <- (target - k1) / k0
  draws <- do.call(rbind, lapply(seq_len(B), simulate_one, nt = nt, nc = nc, ne = ne, a = a))
  half_width <- qnorm(.975) * draws$se
  result <- data.frame(n_RCT = nr, n_HCT = nr + ne, repetitions = B,
                       bias = mean(draws$estimate) - target,
                       empirical_SD = sd(draws$estimate), mean_SE = mean(draws$se),
                       coverage = mean(abs(draws$estimate - target) <= half_width))
  print(result, row.names = FALSE)
}
