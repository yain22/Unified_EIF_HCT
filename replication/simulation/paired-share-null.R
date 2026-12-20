# Type I error of the paired two-sided HCT-U versus HCT-R test.
# Run Rscript paired-share-null.R [workers]. Keep hct-share-test.R alongside it.

true_nuisance_estimate <- function(d) {
  # Under the simulated common mean, only the two control residuals remain.
  lambda_star <- c(0.8, 0.2)[d$x + 1L]
  internal <- d$R == 1L & d$A == 0L
  external <- d$R == 0L
  h <- 2 * (0.5 - lambda_star) * (internal - external) * (d$Y - 1 - d$x)
  D <- sum(h) / sum(d$R)
  influence <- (h - d$R * D) / mean(d$R)
  c(D = D, se = sd(influence) / sqrt(nrow(d)))
}

null_block <- function(j, sizes, streams, repetitions) {
  assign(".Random.seed", streams[[j]], envir = .GlobalEnv)
  N <- sizes[j]
  one <- function() {
    d <- generate_share_trial(N, "regular_null")
    fitted <- paired_share_estimate(d)
    known <- true_nuisance_estimate(d)
    c(fitted, known)
  }
  draws <- as.data.frame(t(replicate(repetitions, one())))
  names(draws) <- c("fitted_D", "fitted_se", "true_D", "true_se")
  data.frame(N = N, draws)
}

summarize_null <- function(draws) {
  rows <- list()
  for (N in sort(unique(draws$N))) {
    d <- draws[draws$N == N, ]
    for (method in c("fitted", "true")) {
      D <- d[[paste0(method, "_D")]]
      se <- d[[paste0(method, "_se")]]
      stopifnot(all(is.finite(D)), all(is.finite(se) & se > 0))
      B <- length(D)
      rejected <- sum(abs(D / se) > qnorm(0.975))
      interval <- binom.test(rejected, B, conf.level = 0.95)$conf.int
      rows[[length(rows) + 1L]] <- data.frame(
        N = N, nuisance = method, repetitions = B, rejections = rejected,
        rejection_rate = rejected / B, mc_lower = interval[1L],
        mc_upper = interval[2L], empirical_sd = sd(D), mean_analytic_se = mean(se)
      )
    }
  }
  do.call(rbind, rows)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  workers <- if (length(args)) as.integer(args[1L]) else 1L
  stopifnot(workers >= 1L)
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
  folder <- dirname(normalizePath(script))
  source(file.path(folder, "hct-share-test.R"))

  # Twenty independent streams per enrollment, with 1,000 replicates per stream.
  RNGkind("L'Ecuyer-CMRG", normal.kind = "Inversion", sample.kind = "Rejection")
  set.seed(27498317L)
  sizes <- rep(c(600L, 2400L, 9600L), 20L)
  streams <- vector("list", length(sizes))
  streams[[1L]] <- .Random.seed
  for (j in 2:length(sizes)) {
    streams[[j]] <- parallel::nextRNGStream(streams[[j - 1L]])
  }
  if (workers == 1L) {
    blocks <- lapply(seq_along(sizes), null_block, sizes, streams, 1000L)
  } else {
    cl <- parallel::makeCluster(min(workers, length(sizes)))
    blocks <- tryCatch({
      parallel::clusterExport(cl, c("generate_share_trial", "paired_share_estimate",
                                    "true_nuisance_estimate"))
      parallel::parLapplyLB(cl, seq_along(sizes), null_block, sizes, streams, 1000L)
    }, finally = parallel::stopCluster(cl))
  }
  results <- summarize_null(do.call(rbind, blocks))
  write.csv(results, file.path(folder, "paired-share-null.csv"), row.names = FALSE)
  print(results, row.names = FALSE)
}
