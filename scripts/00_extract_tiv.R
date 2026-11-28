# =============================================================================
# 00  Total intracranial volume (TIV) per participant
#
# Reads FreeSurfer's estimated total intracranial volume (eTIV, the
# "EstimatedTotalIntraCranialVol" line of stats/aseg.stats) from every scan's
# longitudinal (.long.) folder and averages it over each participant's scans.
# The model uses this one value per participant as a between-subject covariate
# (z-scored in R/prepare_model_data.R), like sex.
#
# Scans: the same scan folders as step 01 (participants.csv; baseline and the
# 2-, 6- and 12-month visits; folders that do not exist are skipped).
#
# Outputs (in <tiv_dir>, default outputs/00_tiv):
#   TIV_per_timepoint.csv : subject, session, TIV_mm3
#   TIV_per_subject.csv   : subject, TIV_mean_mm3, n_timepoints   (input to 01)
# Point PATHS$tiv_csv in config/config.R at TIV_per_subject.csv.
#
# Run from the repository root:  Rscript scripts/00_extract_tiv.R
# =============================================================================

if (!file.exists("config/config.R")) stop("Copy config/config_template.R to config/config.R first.")
source("config/config.R")

tiv_dir <- if (!is.null(PATHS$tiv_dir)) PATHS$tiv_dir else "outputs/00_tiv"
dir.create(tiv_dir, showWarnings = FALSE, recursive = TRUE)
if (!dir.exists(PATHS$freesurfer_dir)) stop("FreeSurfer folder not found: ", PATHS$freesurfer_dir)

participants <- read.csv(PATHS$participants_csv, stringsAsFactors = FALSE)
if (!all(c("subject", "group", "ses_prefix") %in% names(participants))) {
  stop("participants file needs columns subject, group, ses_prefix")
}

# Same folder names as step 01: ses-BASE, then ses-<prefix><02|06|12>
SESSION_SUFFIXES <- c("BASE", "02", "06", "12")
scan_label <- function(ses_prefix, suffix) {
  if (suffix == "BASE") "ses-BASE" else paste0("ses-", ses_prefix, suffix)
}

# eTIV from one aseg.stats file. Line format:
#   # Measure EstimatedTotalIntraCranialVol, eTIV, Estimated Total Intracranial Volume, <value>, mm^3
read_etiv <- function(aseg_path) {
  if (!file.exists(aseg_path)) return(NA_real_)
  line <- grep("EstimatedTotalIntraCranialVol", readLines(aseg_path), value = TRUE)
  if (length(line) == 0) return(NA_real_)
  parts <- trimws(strsplit(line[1], ",")[[1]])
  as.numeric(parts[length(parts) - 1])
}

rows <- list()
for (i in seq_len(nrow(participants))) {
  s <- participants$subject[i]
  for (suffix in SESSION_SUFFIXES) {
    label  <- scan_label(participants$ses_prefix[i], suffix)
    folder <- file.path(PATHS$freesurfer_dir, paste0(s, "_", label, ".long.", s))
    if (!dir.exists(folder)) next
    tiv <- read_etiv(file.path(folder, "stats", "aseg.stats"))
    if (is.na(tiv)) cat("MISSING eTIV:", basename(folder), "\n")
    rows[[length(rows) + 1]] <- data.frame(subject = s, session = label, TIV_mm3 = tiv,
                                           stringsAsFactors = FALSE)
  }
}
per_tp <- do.call(rbind, rows)

per_subject <- do.call(rbind, lapply(split(per_tp, factor(per_tp$subject, unique(per_tp$subject))), function(x) {
  data.frame(subject = x$subject[1],
             TIV_mean_mm3 = mean(x$TIV_mm3, na.rm = TRUE),
             TIV_sd_mm3   = sd(x$TIV_mm3, na.rm = TRUE),
             n_timepoints = sum(!is.na(x$TIV_mm3)),
             stringsAsFactors = FALSE)
}))
rownames(per_subject) <- NULL

missing_subjects <- setdiff(participants$subject, per_subject$subject[per_subject$n_timepoints > 0])
if (length(missing_subjects) > 0) {
  stop("No eTIV for: ", paste(missing_subjects, collapse = ", "))
}

cat(sprintf("Scans read: %d (missing eTIV: %d) | participants: %d\n",
            nrow(per_tp), sum(is.na(per_tp$TIV_mm3)), nrow(per_subject)))
cat(sprintf("Mean TIV: %.0f mm3 (range %.0f to %.0f)\n", mean(per_subject$TIV_mean_mm3),
            min(per_subject$TIV_mean_mm3), max(per_subject$TIV_mean_mm3)))
cat(sprintf("Within-participant SD across scans: mean %.0f mm3 (%.2f%% of TIV)\n",
            mean(per_subject$TIV_sd_mm3, na.rm = TRUE),
            mean(per_subject$TIV_sd_mm3 / per_subject$TIV_mean_mm3 * 100, na.rm = TRUE)))
few <- per_subject[per_subject$n_timepoints < 4, c("subject", "n_timepoints")]
if (nrow(few) > 0) { cat("Participants with fewer than 4 scans:\n"); print(few, row.names = FALSE) }

# Full precision (write.csv alone keeps 15 significant digits), so the values
# read back are exactly the ones computed here.
full <- function(x) ifelse(is.na(x), "NA", sprintf("%.17g", x))
write.csv(transform(per_tp, TIV_mm3 = full(TIV_mm3)),
          file.path(tiv_dir, "TIV_per_timepoint.csv"), row.names = FALSE, quote = FALSE)
write.csv(transform(per_subject[, c("subject", "TIV_mean_mm3", "n_timepoints")],
                    TIV_mean_mm3 = full(TIV_mean_mm3)),
          file.path(tiv_dir, "TIV_per_subject.csv"), row.names = FALSE, quote = FALSE)
cat("Saved TIV_per_timepoint.csv and TIV_per_subject.csv in", tiv_dir, "\n")
