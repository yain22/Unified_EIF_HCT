# Registry timing and recorded CGM use for the clinical example in Section 7.5.
# Use the same table reader, field conversions and cohort rules as UnifiedEIFHCT.
registry_follow_up <- function(registry_source) {
  read_jaeb_table <- utils::getFromNamespace("read_jaeb_table", "UnifiedEIFHCT")
  numeric_field <- utils::getFromNamespace("numeric_field", "UnifiedEIFHCT")

  visits <- unique(read_jaeb_table(registry_source, "VisitsLong.txt", registry = TRUE))
  labs <- read_jaeb_table(registry_source, "Hba1cLong.txt", registry = TRUE)
  visit <- data.frame(id = trimws(visits$PtID), visit = trimws(visits$Visit),
                      index = numeric_field(visits$ExamDtMnC), age = numeric_field(visits$age),
                      duration = numeric_field(visits$diabDur),
                      sex = tolower(trimws(visits$Pt_Gender)),
                      regimen = tolower(trimws(visits$Pt_InsulinDeliveryMethod)),
                      cgm = tolower(trimws(visits$CGMUsed)))
  if (anyDuplicated(visit[c("id", "visit", "index")]))
    stop("Conflicting registry visits share one participant, visit label and index time.")
  pump_types <- c("insulin pump", "pump and injections/pens")
  keep <- !is.na(visit$id) & !is.na(visit$visit) & is.finite(visit$index) &
    visit$age >= 8 & visit$duration >= 1 & visit$cgm == "no" &
    visit$regimen %in% c(pump_types, "injections/pens")
  visit <- visit[which(keep), , drop = FALSE]

  assay_order <- c("lab", "dca", "afinion", "other poc", "unknown")
  assay <- tolower(trimws(labs$Method))
  assay[is.na(assay) | assay == ""] <- "unknown"
  if (any(!assay %in% assay_order)) stop("Unrecognized registry HbA1c assay.")
  lab <- unique(data.frame(id = trimws(labs$PtID), month = numeric_field(labs$HbA1cImputeDtMnC),
                           assay = match(assay, assay_order), value = numeric_field(labs$HbA1c)))
  lab <- lab[complete.cases(lab), ]
  if (any(lab$value <= 0 | lab$value > 30)) stop("Check registry HbA1c units.")
  # Average distinct values at the same patient, month and assay.
  lab <- aggregate(value ~ id + month + assay, data = lab, FUN = mean)

  # Keep the selected dates as well as the values used in the outcome model.
  nearest <- function(v, lower, upper, target) {
    keys <- data.frame(id = v$id, index = v$index, row = seq_len(nrow(v)))
    candidates <- merge(keys, lab, by = "id", sort = FALSE)
    candidates$delay <- candidates$month - candidates$index
    keep <- candidates$delay >= lower & candidates$delay <= upper
    candidates <- candidates[which(keep), , drop = FALSE]
    ix <- order(candidates$row, abs(candidates$delay - target), candidates$month, candidates$assay)
    selected <- candidates[ix, ]
    selected[match(keys$row, selected$row), c("month", "value"), drop = FALSE]
  }
  baseline <- nearest(visit, -3, 0, 0)
  visit$baseline <- baseline$month
  visit$hba1c0 <- baseline$value
  visit <- visit[which(is.finite(visit$hba1c0) & visit$hba1c0 < 10), , drop = FALSE]
  visit <- visit[order(visit$id, visit$index, visit$visit, method = "radix"), ]
  # Do not pick an arbitrary visit when the time is tied and the model fields differ.
  comparable <- unique(visit[c("id", "index", "age", "duration", "sex", "regimen", "hba1c0")])
  if (anyDuplicated(comparable[c("id", "index")])) stop("Conflicting covariates at tied index visits.")
  visit <- visit[!duplicated(visit$id), ]
  n_indexed <- nrow(visit)
  endpoint <- nearest(visit, 5, 7, 6)
  visit$endpoint <- endpoint$month
  n_endpoint <- sum(is.finite(endpoint$value))
  keep <- is.finite(endpoint$value) & visit$sex %in% c("m", "male", "f", "female")
  visit <- visit[which(keep), , drop = FALSE]
  interval <- visit$endpoint - visit$baseline

  # Count each patient once. A recorded "yes" takes precedence over any "no".
  # Include the endpoint visit and exclude the index visit itself.
  i <- match(trimws(visits$PtID), visit$id)
  month <- numeric_field(visits$ExamDtMnC)
  status <- tolower(trimws(visits$CGMUsed))
  observed <- !is.na(i) & is.finite(month) & month > visit$index[i] &
    month <= visit$endpoint[i] & status %in% c("yes", "no")
  assessed <- unique(i[observed])
  use <- unique(i[observed & status == "yes"])

  data.frame(n_indexed = n_indexed, n_endpoint = n_endpoint, n_analyzed = nrow(visit),
             median_interval_months = round(median(interval), 2),
             n_over_7_months = sum(interval > 7), n_cgm_use = length(use),
             n_nonuse_only = length(setdiff(assessed, use)),
             n_status_missing = nrow(visit) - length(assessed))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 1L) stop("Usage: registry-follow-up.R registry_source")
  print(registry_follow_up(args[1L]), row.names = FALSE)
}
