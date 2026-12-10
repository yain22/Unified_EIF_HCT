baseline_values <- function(data, W, fold) {
  reserved <- c("Y", "A", "R", fold)
  if (is.character(W) && length(W) == 1L && W %in% names(data)) W <- data[W]
  if (is.matrix(W)) W <- as.data.frame(W)
  if (is.atomic(W) && is.null(dim(W)) && !is.null(W)) W <- data.frame(W = W)
  if (!is.data.frame(W) || !ncol(W) || nrow(W) != nrow(data) ||
      any(names(W) %in% reserved))
    stop("W must supply baseline covariate values for each participant.", call. = FALSE)
  valid <- function(z) is.atomic(z) && is.null(dim(z)) && !anyNA(z) &&
    (!is.numeric(z) || all(is.finite(z)))
  if (!all(vapply(W, valid, logical(1))))
    stop("W must have complete finite baseline covariate values.", call. = FALSE)
  W
}

evaluation_folds <- function(data, fold, design) {
  if (!is.null(fold)) {
    if (length(fold) != 1L || !is.character(fold) || is.na(fold) ||
        !fold %in% names(data) || fold %in% c("Y", "A", "R"))
      stop("fold must name a column of evaluation-fold labels.", call. = FALSE)
    z <- data[[fold]]
    if (!is.atomic(z) || !is.null(dim(z)) || anyNA(z) ||
        (is.numeric(z) && any(!is.finite(z))) || length(unique(z)) < 2L)
      stop("Supply complete finite labels for at least two folds.", call. = FALSE)
    return(match(z, unique(z)))
  }
  group <- if (design == "RCT") data$A else ifelse(data$R == 0, 2L, data$A)
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
          else rm(".Random.seed", envir = .GlobalEnv))
  set.seed(1L)
  labels <- integer(nrow(data))
  offset <- 0L
  for (idx in split(seq_len(nrow(data)), group)) {
    order <- idx[sample.int(length(idx))]
    labels[order] <- (seq_along(idx) - 1L + offset) %% 2L + 1L
    offset <- (offset + length(idx)) %% 2L
  }
  labels
}

fit_strata <- function(data, W, fold, e, design, cross_fitting = TRUE,
                       os = "empirical", ps = "empirical", variance_model = "empirical") {
  observations <- if (design == "RCT") c("A", "Y") else c("R", "A", "Y")
  check_data(data, observations)
  if (design == "RCT" && "R" %in% names(data) && any(data$R != 1))
    stop("Supply only randomized trial records to aipw_rct().", call. = FALSE)
  if (design == "ECT" && any(data$A != data$R))
    stop("ECT requires treated trial records and untreated external controls.", call. = FALSE)
  if (cross_fitting && is.null(fold) && "fold" %in% names(data)) fold <- "fold"
  if (!cross_fitting && !is.null(fold))
    stop("Custom fold labels require cross_fitting = TRUE.", call. = FALSE)
  W <- baseline_values(data, W, fold)
  folds <- if (cross_fitting) evaluation_folds(data, fold, design) else rep.int(1L, nrow(data))
  if (design != "ECT") {
    if (!is.numeric(e) || !is.null(dim(e)) || !length(e) %in% c(1L, nrow(data)) ||
        any(!is.finite(e) | e <= 0 | e >= 1))
      stop("Supply known randomization e in (0, 1), of length one or nrow(data).", call. = FALSE)
    e <- rep_len(e, nrow(data))
  }

  hybrid <- design %in% c("HCT-R", "HCT-U")
  empirical <- function(spec) is.character(spec) && length(spec) == 1L && identical(tolower(spec), "empirical")
  if (hybrid && all(vapply(list(os, ps, variance_model), empirical, logical(1)))) {
    cell <- nuisance_cells(W, W[FALSE, , drop = FALSE])$train
    if (any(vapply(split(e, cell), function(z) length(unique(z)) != 1L, logical(1))))
      stop("The empirical hybrid fit requires e to be constant within each covariate profile.", call. = FALSE)
  }
  parts <- lapply(unique(folds), function(k) {
    test <- which(folds == k)
    train <- which(!cross_fitting | folds != k)
    predictions <- fit_nuisance_models(data[train, , drop = FALSE], data[test, , drop = FALSE],
      W[train, , drop = FALSE], W[test, , drop = FALSE], e[test], design, os, ps, variance_model)
    rownames(predictions) <- as.character(test)
    predictions
  })
  by_fold <- do.call(rbind, parts)
  by_fold[as.character(seq_len(nrow(data))), , drop = FALSE]
}

resolve_nuisance <- function(data, nuisance, W, fold, e, design, strata, cross_fitting,
                             os, ps = "empirical", variance_model = "empirical") {
  if (!is.logical(cross_fitting) || length(cross_fitting) != 1L || is.na(cross_fitting))
    stop("cross_fitting must be TRUE or FALSE.", call. = FALSE)
  if (!is.null(strata)) {
    if (!is.character(strata) || length(strata) != 1L || is.na(strata) || !strata %in% names(data))
      stop("The legacy strata argument must name one baseline column.", call. = FALSE)
    if (!is.null(W)) stop("Specify baseline covariates using a single argument, W or strata.", call. = FALSE)
    W <- data[strata]
  }
  if (is.null(nuisance))
    return(fit_strata(data, W, fold, e, design, cross_fitting, os, ps, variance_model))
  if (!is.null(W) || !is.null(fold) || !is.null(e) ||
      !all(vapply(list(os, ps, variance_model), identical, logical(1), "empirical")))
    stop("With supplied nuisance predictions, omit the nuisance fitting arguments.", call. = FALSE)
  nuisance
}
