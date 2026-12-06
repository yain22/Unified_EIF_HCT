# Fit discrete-stratum nuisance functions using only the other folds.
# Complete training cells are required; supplied predictions support boundaries.
fit_strata <- function(data, strata, fold, e, design) {
  observations <- if (design == "RCT") c("A", "Y") else c("R", "A", "Y")
  check_data(data, observations)
  if (design == "RCT" && "R" %in% names(data) && any(data$R != 1))
    stop("Supply only randomized trial records to aipw_rct().", call. = FALSE)
  if (design == "ECT" && any(data$A != data$R))
    stop("ECT requires treated trial records and untreated external controls.", call. = FALSE)
  if (!is.character(fold) || length(fold) != 1L || is.na(fold) ||
      !fold %in% names(data) || fold %in% c("Y", "A", "R"))
    stop("fold must name a column of prespecified evaluation-fold labels.", call. = FALSE)
  if (!is.character(strata) || length(strata) != 1L || is.na(strata) ||
      !strata %in% names(data) || strata %in% c("Y", "A", "R", fold))
    stop("strata must name one baseline column distinct from Y, A, R, and fold.", call. = FALSE)
  valid_labels <- function(z) {
    is.atomic(z) && is.null(dim(z)) && !anyNA(z) &&
      (!is.numeric(z) || all(is.finite(z)))
  }
  if (!all(vapply(data[c(strata, fold)], valid_labels, logical(1))) ||
      length(unique(data[[fold]])) < 2L)
    stop("Strata and folds need complete finite labels and at least two folds.", call. = FALSE)
  if (design != "ECT") {
    if (!is.numeric(e) || !is.null(dim(e)) || !length(e) %in% c(1L, nrow(data)) ||
        any(!is.finite(e) | e <= 0 | e >= 1))
      stop("Supply known randomization e in (0, 1), of length one or nrow(data).", call. = FALSE)
    e <- rep_len(e, nrow(data))
  }

  cell <- match(data[[strata]], unique(data[[strata]]))
  folds <- match(data[[fold]], unique(data[[fold]]))
  hybrid <- design %in% c("HCT-R", "HCT-U")
  if (hybrid && any(vapply(split(e, cell), function(z) length(unique(z)) != 1L, logical(1))))
    stop("HCT cross-fitting requires known e to be constant within each supplied stratum.", call. = FALSE)
  columns <- switch(design,
    "HCT-R" = c("p", "e", "m1", "mP", "rho"),
    "HCT-U" = c("p", "e", "m1", "m10", "m0", "v10", "v0"),
    "RCT" = c("e", "m1", "m10"), "ECT" = c("p", "m0"))
  nuisance <- as.data.frame(matrix(NA_real_, nrow(data), length(columns),
                                   dimnames = list(NULL, columns)))
  if (design != "ECT") nuisance$e <- e
  for (k in unique(folds)) {
    for (level in unique(cell[folds == k])) {
      test <- folds == k & cell == level
      train <- data[folds != k & cell == level, , drop = FALSE]
      treated <- train$Y[train$A == 1]
      internal <- if (design == "RCT") train$Y[train$A == 0] else
        train$Y[train$R == 1 & train$A == 0]
      external <- if (design == "RCT") numeric() else train$Y[train$R == 0]
      if (hybrid) {
        adequate <- length(treated) >= 1L && length(internal) >= 2L && length(external) >= 2L
        needed <- "one treated record and two records in each control group"
      } else if (design == "RCT") {
        adequate <- length(treated) >= 1L && length(internal) >= 1L
        needed <- "one record in each randomized arm"
      } else {
        adequate <- length(treated) >= 1L && length(external) >= 1L
        needed <- "one treated trial record and one external control"
      }
      if (!adequate) {
        stop(paste0(design, " cross-fitting needs at least ", needed,
          " in every evaluated stratum's other-fold training sample. ",
          "Revise the prespecified strata/folds or supply nuisance predictions."), call. = FALSE)
      }
      if (hybrid) {
        v10 <- stats::var(internal)
        v0 <- stats::var(external)
        if (!all(is.finite(c(v10, v0))) || min(v10, v0) <= 0)
          stop("HCT cross-fitting needs positive finite control variances in every training cell.",
               call. = FALSE)
        if (design == "HCT-R" && (!is.finite(v10 / v0) || v10 / v0 <= 0))
          stop("HCT-R cross-fitting needs a positive finite variance ratio in every training cell.", call. = FALSE)
      }
      values <- switch(design,
        "HCT-R" = c(p = mean(train$R), m1 = mean(treated),
                    mP = mean(train$Y[train$A == 0]), rho = v10 / v0),
        "HCT-U" = c(p = mean(train$R), m1 = mean(treated), m10 = mean(internal),
                    m0 = mean(external), v10 = v10, v0 = v0),
        "RCT" = c(m1 = mean(treated), m10 = mean(internal)),
        "ECT" = c(p = mean(train$R), m0 = mean(external)))
      nuisance[test, names(values)] <- as.list(values)
    }
  }
  nuisance
}

resolve_nuisance <- function(data, nuisance, strata, fold, e, design) {
  if (is.null(nuisance)) return(fit_strata(data, strata, fold, e, design))
  if (!is.null(strata) || !is.null(fold) || !is.null(e))
    stop("Supply nuisance predictions or strata/fold/e fitting arguments, not both.", call. = FALSE)
  nuisance
}
