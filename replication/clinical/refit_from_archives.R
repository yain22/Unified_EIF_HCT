# Refit from Jaeb study tables, using analytic standard errors by default.
# Input directories may contain the unzipped files or one ZIP archive per source.
# An explicit final 0 returns point estimates; B >= 2 requests bootstrap draws.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
if (sys.nframe() == 0L) source(file.path(dirname(normalizePath(script)), "refit.R"))

read_jaeb_table <- function(source, filename, registry = FALSE) {
  if (dir.exists(source)) {
    files <- list.files(source, recursive = TRUE, full.names = TRUE)
    file <- files[basename(files) == filename]
    if (length(file) != 1L) stop("Expected one input table named ", filename)
    con <- base::file(file, open = "rt")
  } else {
    members <- unzip(source, list = TRUE)$Name
    if (registry) members <- members[grepl("Registry - Longitudinal/Data Tables/", members, fixed = TRUE)]
    member <- members[basename(members) == filename]
    if (length(member) != 1L) stop("Expected one archive table named ", filename)
    con <- unz(source, member, open = "rt")
  }
  on.exit(close(con))
  if (registry) {
    read.delim(con, sep = "|", quote = "", comment.char = "", colClasses = "character",
               na.strings = c("", "NA"), check.names = FALSE)
  } else {
    read.csv(con, colClasses = "character", na.strings = "", check.names = FALSE)
  }
}

numeric_field <- function(x) {
  x <- trimws(x)
  x[is.na(x) | tolower(x) %in% c("", "na", "n/a", "nan", "unknown")] <- NA_character_
  y <- as.numeric(x)
  if (any(!is.na(x) & !is.finite(y))) stop("Unexpected coding in numeric source field.")
  y
}

trial_cohort <- function(source) {
  p <- read_jaeb_table(source, "tblAPtSummary.csv")
  l <- read_jaeb_table(source, "tblALabHbA1c.csv")
  p[] <- lapply(p, trimws)
  l[] <- lapply(l, trimws)
  stopifnot(!anyNA(p$PtID), !anyDuplicated(p$PtID), !anyDuplicated(l[c("PtID", "Visit")]),
            all(p$TxGroup %in% c("RT-CGM", "Control")), all(p$Gender %in% c("M", "F")),
            all(p$InsulinModality %in% c("Pump", "Injections")))
  measurement <- function(visit) {
    selected <- l[l$Visit == visit, ]
    numeric_field(selected$LabA1cResult[match(p$PtID, selected$PtID)])
  }
  baseline <- measurement("Randomization")
  followup <- measurement("Phase 1: 26 week")
  d <- data.frame(R = 1L, A = as.integer(p$TxGroup == "RT-CGM"), Y = followup - baseline,
                  hba1c0 = baseline, age = numeric_field(p$AgeAsOfRandDt),
                  duration = numeric_field(p$DavDiabetes), male = as.integer(p$Gender == "M"),
                  pump = as.integer(p$InsulinModality == "Pump"))
  d[complete.cases(d), ]
}

registry_cohort <- function(source) {
  visits <- unique(read_jaeb_table(source, "VisitsLong.txt", registry = TRUE))
  labs <- read_jaeb_table(source, "Hba1cLong.txt", registry = TRUE)
  visit <- data.frame(id = trimws(visits$PtID), visit = trimws(visits$Visit),
                      index = numeric_field(visits$ExamDtMnC), age = numeric_field(visits$age),
                      duration = numeric_field(visits$diabDur),
                      sex = tolower(trimws(visits$Pt_Gender)),
                      regimen = tolower(trimws(visits$Pt_InsulinDeliveryMethod)),
                      cgm = tolower(trimws(visits$CGMUsed)))
  if (anyDuplicated(visit[c("id", "visit", "index")]))
    stop("Conflicting registry visits share one participant, visit label and index time.")
  pump_types <- c("insulin pump", "pump and injections/pens")
  visit <- subset(visit, !is.na(id) & !is.na(visit) & is.finite(index) &
                    age >= 8 & duration >= 1 & cgm == "no" &
                    regimen %in% c(pump_types, "injections/pens"))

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

  nearest <- function(v, lower, upper, target) {
    keys <- data.frame(id = v$id, index = v$index, row = seq_len(nrow(v)))
    candidates <- merge(keys, lab, by = "id", sort = FALSE)
    candidates$delay <- candidates$month - candidates$index
    candidates <- subset(candidates, delay >= lower & delay <= upper)
    ix <- order(candidates$row, abs(candidates$delay - target), candidates$month, candidates$assay)
    selected <- candidates[ix, ]
    selected$value[match(keys$row, selected$row)]
  }
  visit$hba1c0 <- nearest(visit, -3, 0, 0)
  visit <- subset(visit, is.finite(hba1c0) & hba1c0 < 10)
  visit <- visit[order(visit$id, visit$index, visit$visit, method = "radix"), ]
  # Do not pick an arbitrary visit when the time is tied and the model fields differ.
  comparable <- unique(visit[c("id", "index", "age", "duration", "sex", "regimen", "hba1c0")])
  if (anyDuplicated(comparable[c("id", "index")])) stop("Conflicting covariates at tied index visits.")
  visit <- visit[!duplicated(visit$id), ]
  visit$followup <- nearest(visit, 5, 7, 6)
  visit <- subset(visit, is.finite(followup) & sex %in% c("m", "male", "f", "female"))
  data.frame(R = 0L, A = 0L, Y = visit$followup - visit$hba1c0, hba1c0 = visit$hba1c0,
             age = visit$age, duration = visit$duration, male = as.integer(visit$sex %in% c("m", "male")),
             pump = as.integer(visit$regimen %in% pump_types))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  if (length(args) < 2L || length(args) > 3L)
    stop("Usage: refit_from_archives.R trial_source registry_source [bootstrap_reps]")
  B <- if (length(args) == 3L) as.numeric(args[3L]) else NULL
  if (is.null(B)) source(file.path(dirname(normalizePath(script)), "analytic-se.R"))
  cohort <- rbind(trial_cohort(args[1L]), registry_cohort(args[2L]))
  print(refit_cgm(cohort, B), row.names = FALSE, digits = 10)
}

