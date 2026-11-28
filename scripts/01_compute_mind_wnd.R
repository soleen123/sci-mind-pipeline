# =============================================================================
# 01  MIND networks and weighted nodal degree (WND), whole cortex
#
# For every scan (participant x session) this script
#   1. reads five vertex-wise FreeSurfer features from the longitudinal
#      (.long.) reconstruction in the subject's native surface space, and the
#      Schaefer 400 / 7-network label of every vertex,
#   2. builds a 400 x 400 MIND similarity matrix (R/mind_functions.R),
#   3. computes each parcel's weighted nodal degree (mean similarity to the
#      other 399 parcels),
# then joins all scans with the timing, demographic and TIV tables and writes
#   <mind_dir>/wholecortex_nodal_degree.csv   (input to scripts 02 and 03)
#
# Run from the repository root:   Rscript scripts/01_compute_mind_wnd.R
# Resumable: each finished scan is checkpointed and skipped on re-run.
# Parallelism uses forking (parallel::mclapply): Linux / macOS only.
# =============================================================================

suppressPackageStartupMessages({
  library(freesurferformats)
  library(FNN)
  library(parallel)
})

if (!file.exists("config/config.R")) {
  stop("config/config.R not found. Copy config/config_template.R to config/config.R ",
       "and edit the paths. Run this script from the repository root.")
}
source("config/config.R")
source("R/constants.R")
source("R/mind_functions.R")

checkpoint_dir <- file.path(PATHS$mind_dir, "checkpoints")
matrix_dir     <- file.path(PATHS$mind_dir, "matrices")
qc_dir         <- file.path(PATHS$mind_dir, "qc")
for (p in c(checkpoint_dir, matrix_dir, qc_dir)) dir.create(p, showWarnings = FALSE, recursive = TRUE)

for (f in c(PATHS$participants_csv, PATHS$timing_csv, PATHS$tiv_csv)) {
  if (!file.exists(f)) stop("Input file not found: ", f)
}
if (!dir.exists(PATHS$freesurfer_dir)) stop("FreeSurfer folder not found: ", PATHS$freesurfer_dir)
if (normalizePath(PATHS$mind_dir, mustWork = FALSE) ==
    normalizePath(PATHS$freesurfer_dir, mustWork = FALSE) ||
    startsWith(normalizePath(PATHS$mind_dir, mustWork = FALSE),
               normalizePath(PATHS$freesurfer_dir, mustWork = FALSE))) {
  stop("SAFETY STOP: the output folder is inside the FreeSurfer (raw data) folder.")
}

n_cores <- if (.Platform$OS.type == "windows") 1L else as.integer(N_CORES)


# =============================================================================
# 1. Checkpoint version guard
#    Checkpoints are only reused if they were produced by the same version of
#    the MIND computation (R/constants.R: MIND_CODE_VERSION).
# =============================================================================

version_file <- file.path(PATHS$mind_dir, "checkpoint_code_version.txt")
existing_version <- if (file.exists(version_file)) readLines(version_file, n = 1) else NA_character_
old_files <- c(list.files(checkpoint_dir, pattern = "_wnd\\.csv$", full.names = TRUE),
               list.files(matrix_dir, pattern = "\\.rds$", full.names = TRUE))

if (!identical(existing_version, MIND_CODE_VERSION) && length(old_files) > 0) {
  if (!isTRUE(CLEAR_STALE_CHECKPOINTS)) {
    stop("Found ", length(old_files), " checkpoint/matrix files from MIND code version '",
         existing_version, "', expected '", MIND_CODE_VERSION, "'. Set ",
         "CLEAR_STALE_CHECKPOINTS <- TRUE in config/config.R to delete and recompute them.")
  }
  message("Deleting ", length(old_files), " stale checkpoint/matrix files.")
  unlink(old_files)
}
writeLines(MIND_CODE_VERSION, version_file)


# =============================================================================
# 2. Participants and scan folders
# =============================================================================

participants <- read.csv(PATHS$participants_csv, stringsAsFactors = FALSE)
if (!all(c("subject", "group", "ses_prefix") %in% names(participants))) {
  stop("participants file needs columns subject, group, ses_prefix")
}
if (!all(participants$group %in% c("control", "SCI"))) stop("group must be control or SCI")
if (anyDuplicated(participants$subject)) stop("Duplicate subjects in participants file")

# Session folder names: ses-BASE for baseline, ses-<prefix><02|06|12> for
# follow-ups. Controls use prefix FU; some SCI participants' follow-ups are
# labelled TU or TF.
SESSION_MONTHS <- c("BASE" = 0, "02" = 2, "06" = 6, "12" = 12)   # nominal months

scan_folder <- function(subject, ses_prefix, suffix) {
  ses_label <- if (suffix == "BASE") "ses-BASE" else paste0("ses-", ses_prefix, suffix)
  list(label = ses_label,
       path  = file.path(PATHS$freesurfer_dir, paste0(subject, "_", ses_label, ".long.", subject)))
}

jobs <- list()
for (i in seq_len(nrow(participants))) {
  for (suffix in names(SESSION_MONTHS)) {
    sf <- scan_folder(participants$subject[i], participants$ses_prefix[i], suffix)
    if (!dir.exists(sf$path)) next
    jobs[[length(jobs) + 1]] <- list(subject = participants$subject[i],
                                     group   = participants$group[i],
                                     label   = sf$label,
                                     months  = unname(SESSION_MONTHS[suffix]),
                                     path    = sf$path)
  }
}
cat("Scans found:", length(jobs), "\n")


# =============================================================================
# 3. Reading FreeSurfer vertex data
# =============================================================================

feature_file <- function(surf_dir, hemi, feature) {
  f <- file.path(surf_dir, paste0(hemi, ".", feature))
  if (feature == "curv" && !file.exists(f)) {
    alt <- file.path(surf_dir, paste0(hemi, ".curve"))
    if (file.exists(alt)) return(alt)
  }
  f
}

read_hemi <- function(subject_dir, hemi) {
  surf_dir  <- file.path(subject_dir, "surf")
  annot     <- file.path(subject_dir, "label", paste0(hemi, ".", MIND_ANNOT_NAME, ".annot"))
  files     <- c(vapply(MIND_FEATURES, function(f) feature_file(surf_dir, hemi, f), ""), annot = annot)
  missing   <- files[!file.exists(files)]
  if (length(missing) > 0) stop("Missing: ", paste(missing, collapse = "\n"))

  labels <- read.fs.annot(annot)$label_names
  labels[is.na(labels) | labels == ""] <- "unknown"

  out <- data.frame(hemi = hemi, vertex = seq_along(labels),
                    region = paste0(hemi, "_", labels), stringsAsFactors = FALSE)
  for (f in MIND_FEATURES) {
    v <- as.numeric(read.fs.morph(files[[f]]))
    if (length(v) != nrow(out)) stop(files[[f]], ": vertex count differs from the annotation")
    out[[f]] <- v
  }
  out
}

# Both hemispheres; medial wall, background and unlabelled vertices removed.
read_scan_vertices <- function(subject_dir) {
  v <- rbind(read_hemi(subject_dir, "lh"), read_hemi(subject_dir, "rh"))
  v[!grepl("unknown|medial_wall|background", v$region, ignore.case = TRUE) &
      !is.na(v$region), ]
}


# =============================================================================
# 4. Authoritative parcel list
#    Built from the first participant's baseline annotation. Every scan is
#    restricted to these labels, and the list must contain N_PARCELS labels.
# =============================================================================

ref_job <- jobs[[which(vapply(jobs, function(j) j$label == "ses-BASE", logical(1)))[1]]]
EXPECTED_REGIONS <- sort(unique(read_scan_vertices(ref_job$path)$region))
if (length(EXPECTED_REGIONS) != N_PARCELS) {
  stop("Reference annotation (", ref_job$subject, ") has ", length(EXPECTED_REGIONS),
       " cortical labels; expected ", N_PARCELS, ".")
}
cat("Parcel list:", length(EXPECTED_REGIONS), "labels from", ref_job$subject, "\n")


# =============================================================================
# 5. One scan: MIND matrix -> WND, with checkpointing
# =============================================================================

run_one_scan <- function(job) {
  key             <- paste0(job$subject, "_", job$label)
  checkpoint_file <- file.path(checkpoint_dir, paste0(key, "_wnd.csv"))
  matrix_file     <- file.path(matrix_dir, paste0(key, "_", job$group, "_matrix.rds"))
  qc_file         <- file.path(qc_dir, paste0(key, "_qc.csv"))

  if (file.exists(checkpoint_file) && file.exists(matrix_file)) {
    return(read.csv(checkpoint_file, stringsAsFactors = FALSE))
  }

  vertices <- read_scan_vertices(job$path)
  mind_mat <- build_mind_matrix(vertices, MIND_FEATURES, k = MIND_K,
                                expected_regions = EXPECTED_REGIONS,
                                min_unique = MIND_MIN_UNIQUE_FRACTION)
  qc <- attr(mind_mat, "qc")
  attr(mind_mat, "qc") <- NULL
  saveRDS(mind_mat, matrix_file)

  wnd <- weighted_nodal_degree(mind_mat)
  result <- data.frame(subject = job$subject, group = job$group,
                       timepoint = job$label, months = job$months,
                       region = names(wnd), wnd = unname(wnd),
                       stringsAsFactors = FALSE)
  write.csv(result, checkpoint_file, row.names = FALSE)
  write.csv(cbind(subject = job$subject, timepoint = job$label, qc), qc_file, row.names = FALSE)
  result
}

cat("Running", length(jobs), "scans on", n_cores, "core(s)\n")
results <- mclapply(jobs, function(job) {
  tryCatch(run_one_scan(job), error = function(e) {
    structure(conditionMessage(e), class = "scan_error", key = paste(job$subject, job$label))
  })
}, mc.cores = n_cores)

failed <- vapply(results, function(r) inherits(r, "scan_error") || is.null(r), logical(1))
if (any(failed)) {
  msgs <- vapply(results[failed], function(r) {
    if (is.null(r)) "worker returned NULL (possibly killed for memory)" else
      paste0(attr(r, "key"), ": ", as.character(r))
  }, "")
  stop(sum(failed), " scan(s) failed:\n", paste(msgs, collapse = "\n"))
}


# =============================================================================
# 6. Join all scans with timing, demographics and TIV
# =============================================================================

checkpoint_files <- sort(list.files(checkpoint_dir, pattern = "_wnd\\.csv$", full.names = TRUE))
expected_keys <- vapply(jobs, function(j) paste0(j$subject, "_", j$label, "_wnd.csv"), "")
if (!setequal(basename(checkpoint_files), expected_keys)) {
  stop("Checkpoint folder does not match the scan list. Extra: ",
       paste(setdiff(basename(checkpoint_files), expected_keys), collapse = ", "),
       "; missing: ", paste(setdiff(expected_keys, basename(checkpoint_files)), collapse = ", "))
}
wnd_all <- do.call(rbind, lapply(checkpoint_files, read.csv, stringsAsFactors = FALSE))

# Session code used in the timing file: BASE, FU02, FU06, FU12 (TU/TF -> FU).
wnd_all$session <- sub("^TF", "FU", sub("^TU", "FU", sub("^ses-", "", wnd_all$timepoint)))

timing <- read.csv(PATHS$timing_csv, stringsAsFactors = FALSE)
need <- c("subject", "session", "time_axis", "age", "sex", "scanner")
if (!all(need %in% names(timing))) {
  stop("Timing file needs columns: ", paste(need, collapse = ", "))
}
if (anyDuplicated(timing[, c("subject", "session")])) stop("Duplicate subject x session rows in timing file")
tiv <- read.csv(PATHS$tiv_csv, stringsAsFactors = FALSE)
if (!all(c("subject", "TIV_mean_mm3") %in% names(tiv))) stop("TIV file needs subject, TIV_mean_mm3")

nodal <- merge(wnd_all, timing[, need], by = c("subject", "session"), all.x = TRUE, sort = FALSE)
nodal <- merge(nodal, data.frame(subject = tiv$subject, tiv_mean = tiv$TIV_mean_mm3),
               by = "subject", all.x = TRUE, sort = FALSE)

# Every scan must have a matched time value and covariates.
bad <- unique(nodal[is.na(nodal$time_axis) | is.na(nodal$age) | is.na(nodal$sex) |
                      is.na(nodal$scanner) | is.na(nodal$tiv_mean),
                    c("subject", "timepoint")])
if (nrow(bad) > 0) {
  stop("No timing/demographic/TIV match for ", nrow(bad), " scan(s):\n",
       paste(bad$subject, bad$timepoint, collapse = "\n"))
}

nodal <- nodal[order(nodal$subject, nodal$timepoint, nodal$region),
               c("subject", "group", "timepoint", "months", "region", "wnd",
                 "session", "time_axis", "age", "sex", "scanner", "tiv_mean")]
out_csv <- file.path(PATHS$mind_dir, "wholecortex_nodal_degree.csv")
write.csv(nodal, out_csv, row.names = FALSE)

# Scan-level QC summary (vertex counts, undefined pairs) for the methods.
qc_files <- list.files(qc_dir, pattern = "_qc\\.csv$", full.names = TRUE)
if (length(qc_files) > 0) {
  write.csv(do.call(rbind, lapply(qc_files, read.csv)),
            file.path(PATHS$mind_dir, "mind_scan_qc.csv"), row.names = FALSE)
}
writeLines(capture.output(sessionInfo()), file.path(PATHS$mind_dir, "sessionInfo_01.txt"))

cat("Scans:", length(checkpoint_files), "| participants:", length(unique(nodal$subject)),
    "| rows:", nrow(nodal), "\nWrote", out_csv, "\n")
