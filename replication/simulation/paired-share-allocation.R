# Effect of trial-to-external sample-size ratio and treatment allocation on test size.
# Run Rscript paired-share-allocation.R [workers] alongside the other simulation scripts.

allocation_trial <- function(N, p, e) {
  x <- sample.int(2L, N, replace = TRUE) - 1L
  group <- sample.int(3L, N, replace = TRUE, prob = c(p * e, p * (1-e), 1-p))
  treated <- group == 1L
  internal <- group == 2L
  external <- group == 3L
  variance <- ifelse(internal, 1 + 3*x, ifelse(external, 4 - 3*x, 1))
  y <- 1 + x + treated + sqrt(variance) * rnorm(N)
  data.frame(x = x, R = as.integer(!external), A = as.integer(treated),
             Y = y, fold = rep(1:2, each = N/2))
}

known_allocation_estimate <- function(d, p, e) {
  # Conditional control variances are (1,4) at x=0 and (4,1) at x=1.
  # The two sources have the same X distribution, so the scalar ratio is one.
  q <- p / (1-p)
  r_x <- (1 + 3*d$x) / (4 - 3*d$x)
  lambda_R <- q * (1-e) / (q * (1-e) + 1)
  lambda_star <- q * (1-e) / (q * (1-e) + r_x)
  internal <- d$R == 1L & d$A == 0L
  external <- d$R == 0L
  h <- (lambda_R - lambda_star) * (internal/(1-e) - external*q) * (d$Y - 1 - d$x)
  D <- sum(h) / sum(d$R)
  influence <- (h - d$R * D) / mean(d$R)
  c(D = D, se = sd(influence) / sqrt(nrow(d)))
}

allocation_block <- function(j, grid, streams) {
  assign(".Random.seed", streams[[j]], envir = .GlobalEnv)
  design <- grid[j, ]
  one <- function() {
    d <- allocation_trial(design$N, design$p, design$e)
    c(paired_share_estimate(d, e = design$e),
      known_allocation_estimate(d, design$p, design$e))
  }
  draws <- as.data.frame(t(replicate(1000L, one())))
  names(draws) <- c("fitted_D", "fitted_se", "true_D", "true_se")
  data.frame(design = design$design, N = design$N, draws)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  workers <- if (length(args)) as.integer(args[1L]) else 1L
  stopifnot(workers >= 1L)
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
  folder <- dirname(normalizePath(script))
  source(file.path(folder, "hct-share-test.R"))
  source(file.path(folder, "paired-share-null.R"))

  designs <- data.frame(trial_to_external = c(1, 4, 2, 2),
                        treatment_probability = c(1/2, 1/2, 1/3, 2/3))
  grid <- expand.grid(N = c(600L, 2400L, 9600L), design = seq_len(nrow(designs)),
                      block = seq_len(10L))
  ratio <- designs$trial_to_external[grid$design]
  grid$p <- ratio / (1 + ratio)
  grid$e <- designs$treatment_probability[grid$design]
  RNGkind("L'Ecuyer-CMRG", normal.kind = "Inversion", sample.kind = "Rejection")
  set.seed(41290731L)
  streams <- vector("list", nrow(grid))
  streams[[1L]] <- .Random.seed
  for (j in 2:nrow(grid)) {
    streams[[j]] <- parallel::nextRNGStream(streams[[j - 1L]])
  }
  if (workers == 1L) {
    blocks <- lapply(seq_len(nrow(grid)), allocation_block, grid, streams)
  } else {
    cl <- parallel::makeCluster(min(workers, nrow(grid)))
    blocks <- tryCatch({
      parallel::clusterExport(cl, c("allocation_trial", "paired_share_estimate",
                                    "known_allocation_estimate"))
      parallel::parLapplyLB(cl, seq_len(nrow(grid)), allocation_block, grid, streams,
                            chunk.size = 1L)
    }, finally = parallel::stopCluster(cl))
  }
  draws <- do.call(rbind, blocks)
  results <- do.call(rbind, lapply(seq_len(nrow(designs)), function(j) {
    d <- draws[draws$design == j, ]
    data.frame(trial_to_external = designs$trial_to_external[j],
               treatment_probability = designs$treatment_probability[j],
               summarize_null(d))
  }))
  write.csv(results, file.path(folder, "paired-share-allocation.csv"), row.names = FALSE)
  print(results, row.names = FALSE)
}
