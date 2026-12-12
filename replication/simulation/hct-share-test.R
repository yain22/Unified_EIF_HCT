# Paired HCT-U minus HCT-R under iid sampling and two balanced evaluation folds.
share_scenarios <- c("regular_null", "local_aligned", "fixed_aligned",
                     "cancellation", "degenerate_null")

generate_share_trial <- function(N, scenario) {
  x <- sample.int(2L, N, replace = TRUE) - 1L
  group <- sample.int(3L, N, replace = TRUE)  # treated, internal, external
  gap <- switch(scenario, local_aligned = (2*x - 1) * 8/sqrt(N),
                fixed_aligned = (2*x - 1) * .25, cancellation = .25, 0)
  variance <- rep(1, N)
  if (scenario != "degenerate_null") {
    variance[group == 2L] <- 1 + 3*x[group == 2L]
    variance[group == 3L] <- 4 - 3*x[group == 3L]
  }
  y <- 1 + x + (group == 1L) - (group == 3L)*gap + sqrt(variance)*rnorm(N)
  data.frame(x=x, R=as.integer(group != 3L), A=as.integer(group == 1L),
             Y=y, fold=rep(1:2, each=N/2))
}

paired_share_estimate <- function(d, e = 0.5) {
  # Tabulate each training sample once. Row indices 1 and 2 denote X=0 and X=1.
  group <- ifelse(d$A == 1, 1L, ifelse(d$R == 1, 2L, 3L))
  cell <- 1L + d$x + 2L*(group - 1L) + 6L*(d$fold - 1L)
  shape <- c(2L, 3L, 2L)
  n <- array(tabulate(cell, 12L), shape)
  if (any(n < 2L)) stop("A training cell contains fewer than two participants.")
  totals <- rowsum(cbind(d$Y, d$Y^2), cell)
  sy <- array(totals[,1L], shape)
  sy2 <- array(totals[,2L], shape)
  score <- numeric(nrow(d))
  for (k in 1:2) {
    # Training-fold probabilities, control means and mean squared residuals.
    train <- 3L-k
    count <- n[,,train]
    mu <- sy[,,train]/count
    v <- sy2[,,train]/count - mu^2
    pooled <- (sy[,2L,train]+sy[,3L,train])/(count[,2L]+count[,3L])
    controls <- 2:3
    pooled_mse <- colSums(count[, controls] *
                            (v[, controls] + (mu[, controls]-pooled)^2)) /
      colSums(count[, controls])
    odds <- (count[,1L]+count[,2L])/count[,3L]
    r_R <- pooled_mse[1L]/pooled_mse[2L]
    r_U <- v[,2L]/v[,3L]
    share_R <- odds*(1-e)/(odds*(1-e)+r_R)
    share_U <- odds*(1-e)/(odds*(1-e)+r_U)
    gap <- mu[,2L]-mu[,3L]
    deriv <- gap*share_U*(1-share_U)

    # Difference of the two uncentered estimating functions. The common
    # randomized treatment residual cancels for each participant.
    i <- which(d$fold == k)
    x <- 1L+d$x[i]
    trial <- d$R[i] == 1
    internal <- group[i] == 2L
    external <- group[i] == 3L
    res_I <- d$Y[i]-mu[x,2L]
    res_E <- d$Y[i]-mu[x,3L]
    res_P <- d$Y[i]-pooled[x]
    score[i] <- trial * (pooled[x]-mu[x,2L]+(1-share_U[x])*gap[x]) +
      internal/(1-e) * (share_R[x]*res_P-share_U[x]*res_I) +
      external*odds[x] * ((1-share_R[x])*res_P-(1-share_U[x])*res_E) +
      deriv[x] * (-trial + external*odds[x] +
                    internal/(1-e)*(res_I^2/v[x,2L]-1) -
                    external*odds[x]*(res_E^2/v[x,3L]-1))
  }
  D <- sum(score)/sum(d$R)
  psi <- (score-d$R*D)/mean(d$R)
  c(D=D, se=sd(psi)/sqrt(nrow(d)))
}

share_experiment <- function(j, grid, B) {
  N <- grid$N[j]
  scenario <- grid$scenario[j]
  set.seed(7163100L+j)
  runs <- replicate(B, paired_share_estimate(generate_share_trial(N, scenario)))
  D <- runs["D",]
  se <- runs["se",]
  truth <- switch(scenario, local_aligned=2.4/sqrt(N), fixed_aligned=.075, 0)
  reject <- if (scenario == "degenerate_null") NA_real_ else
    mean(abs(D/se) > qnorm(.975))
  data.frame(scenario=scenario, N=N, B=B, Dtrue=truth, meanD=mean(D),
             sdD=sd(D), meanSE=mean(se), sqrtNsd=sqrt(N)*sd(D),
             sqrtNmeanSE=sqrt(N)*mean(se), reject=reject,
             mcse=sqrt(reject*(1-reject)/B))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  B <- if (length(args)) as.integer(args[1]) else 3000L
  workers <- if (length(args) > 1L) as.integer(args[2]) else 1L
  stopifnot(B >= 2L, workers >= 1L)
  grid <- expand.grid(N=c(600L, 2400L, 9600L), scenario=share_scenarios,
                      stringsAsFactors=FALSE)
  j <- seq_len(nrow(grid))
  if (workers == 1L) {
    results <- lapply(j, share_experiment, grid=grid, B=B)
  } else {
    cl <- parallel::makeCluster(min(length(j), workers))
    parallel::clusterExport(cl, c("generate_share_trial", "paired_share_estimate"))
    results <- tryCatch(parallel::parLapplyLB(cl, j, share_experiment, grid=grid, B=B),
                        finally=parallel::stopCluster(cl))
  }
  results <- do.call(rbind, results)
  if (B == 3000L) {
    script_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)[1L]
    folder <- dirname(normalizePath(sub("^--file=", "", script_arg)))
    write.csv(results, file.path(folder, "hct-share-test.csv"), row.names=FALSE)
  }
  print(results, row.names=FALSE, digits=4)
}
