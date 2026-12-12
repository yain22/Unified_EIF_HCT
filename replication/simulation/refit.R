# Refit the original two enrollments, or run the four additional allocations.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) || length(args) > 3L)
  stop("Usage: Rscript replication/simulation/refit.R repetitions [original|additional [workers]]")
B <- as.integer(args[1L])
scenario_set <- if (length(args) >= 2L) args[2L] else "original"
additional <- identical(scenario_set, "additional")
workers <- if (length(args) == 3L) as.integer(args[3L]) else 1L
stopifnot(!is.na(B), B >= 2L, B <= 5000L, is.finite(workers), workers >= 1L,
          scenario_set %in% c("original", "additional"))
source("R/precision_share.R")
source("R/fit_strata.R")
source("R/estimators.R")
source("replication/simulation/joint-sandwich.R")
target <- .15

simulate_one <- function(b, nt, nc, ne, a, seed_base) {
  nr <- nt + nc
  set.seed(seed_base + b)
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

if (additional) {
  grid <- data.frame(nt = c(125L,250L,250L,333L), nc = c(125L,250L,250L,167L),
                     ne = c(500L,1000L,2000L,2000L), seed_base = 52661004L + 100000L * (0:3))
} else {
  grid <- data.frame(nt = c(167L,333L), nc = c(83L,167L), ne = c(500L,1000L),
                     seed_base = c(52461004L,52561004L))
}
if (workers > 1L) {
  cluster <- parallel::makeCluster(workers)
  parallel::clusterEvalQ(cluster, {
    source("R/precision_share.R")
    source("R/fit_strata.R")
    source("R/estimators.R")
    source("replication/simulation/joint-sandwich.R")
    NULL
  })
}
result <- vector("list", nrow(grid))
for (i in seq_len(nrow(grid))) {
  nt <- grid$nt[i]
  nc <- grid$nc[i]
  ne <- grid$ne[i]
  nr <- nt + nc
  external <- function(z) plogis(log(ne / nc) + .8 * z)
  k0 <- integrate(function(z) external(z) * dnorm(z), -Inf, Inf, rel.tol = 1e-12)$value
  k1 <- integrate(function(z) z * external(z) * dnorm(z), -Inf, Inf, rel.tol = 1e-12)$value
  a <- (target - k1) / k0
  inputs <- list(X = seq_len(B), fun = simulate_one, nt = nt, nc = nc,
                 ne = ne, a = a, seed_base = grid$seed_base[i])
  if (workers > 1L) {
    draws <- do.call(parallel::parLapply, c(list(cl = cluster), inputs))
  } else {
    names(inputs)[2L] <- "FUN"
    draws <- do.call(lapply, inputs)
  }
  draws <- do.call(rbind, draws)
  stopifnot(nrow(draws) == B, all(is.finite(draws$estimate)), all(is.finite(draws$se)), all(draws$se > 0))
  half_width <- qnorm(.975) * draws$se
  covered <- sum(abs(draws$estimate - target) <= half_width)
  result[[i]] <- data.frame(n_RCT = nr, n_treated = nt, n_internal = nc, n_external = ne,
                            n_HCT = nr + ne, intercept = a, target = target,
                            repetitions = B, bias = mean(draws$estimate) - target,
                            empirical_SD = sd(draws$estimate), mean_SE = mean(draws$se),
                            covered_target = covered, coverage = covered / B,
                            coverage_MCSE = sqrt((covered/B) * (1 - covered/B)/B))
  print(result[[i]], row.names = FALSE)
}
if (workers > 1L) parallel::stopCluster(cluster)
if (additional && B == 1000L)
  write.csv(do.call(rbind, result), "replication/simulation/fixed-target-additional.csv", row.names = FALSE)
if (!additional && B == 5000L) {
  path <- "replication/simulation/fixed-target-aggregates.csv"
  aggregates <- read.csv(path)
  updated <- do.call(rbind, result)
  rows <- which(aggregates$nuisance == "Estimated")
  updated <- updated[match(aggregates$n_RCT[rows], updated$n_RCT), ]
  stopifnot(length(rows) == nrow(grid), all(updated$repetitions == B),
            all(aggregates$n_external[rows] == updated$n_external))
  aggregates$mean_estimate[rows] <- updated$target + updated$bias
  aggregates$empirical_variance[rows] <- updated$empirical_SD^2
  aggregates$mean_interval_width[rows] <- 2 * qnorm(.975) * updated$mean_SE
  aggregates$covered_target[rows] <- updated$covered_target
  write.csv(aggregates, path, row.names = FALSE)
}
