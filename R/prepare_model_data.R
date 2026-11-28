# =============================================================================
# Build the analysis table used by the mixed models.
#
# Used by scripts/03_mind_lmm_stats.R and by the figure scripts (not in this
# repository), so the figures use exactly the same covariates as the
# statistics.
#
# Input
#   nodal_csv : wholecortex_nodal_degree.csv from scripts/01 (one row per
#               subject x timepoint x parcel; columns subject, group,
#               timepoint, time_axis, region, wnd, age, sex, scanner, tiv_mean)
#   euler_csv : euler_numbers.csv from scripts/02 (one row per participant;
#               columns subject, lh_holes, rh_holes)
#
# Covariates created
#   age_baseline : age at the ses-BASE visit, constant within participant
#   tiv_z        : participant-level TIV, z-scored across analysed participants
#   euler_z      : mean of the two hemispheres' Euler numbers (2 - 2 x holes),
#                  z-scored across analysed participants
# =============================================================================

prepare_model_data <- function(nodal_csv, euler_csv, n_parcels = 400) {

  nodal <- read.csv(nodal_csv, stringsAsFactors = FALSE)
  nodal$subject <- sub("^sub-", "", nodal$subject)

  required_cols <- c("subject", "group", "timepoint", "time_axis", "region",
                     "wnd", "age", "sex", "scanner", "tiv_mean")
  missing_cols <- setdiff(required_cols, names(nodal))
  if (length(missing_cols) > 0) {
    stop("Nodal-degree file is missing column(s): ",
         paste(missing_cols, collapse = ", "))
  }
  if (!setequal(unique(nodal$group), c("control", "SCI"))) {
    stop("The group column must contain exactly 'control' and 'SCI'.")
  }

  # ---- Baseline age: one value per participant ------------------------------
  baseline_age <- unique(nodal[nodal$timepoint == "ses-BASE", c("subject", "age")])
  if (anyDuplicated(baseline_age$subject)) {
    stop("At least one participant has more than one distinct baseline age.")
  }
  missing_base <- setdiff(unique(nodal$subject), baseline_age$subject)
  if (length(missing_base) > 0) {
    stop("No baseline visit (ses-BASE) for: ", paste(missing_base, collapse = ", "))
  }
  if (anyNA(baseline_age$age)) stop("At least one participant has NA baseline age.")
  nodal$age_baseline <- baseline_age$age[match(nodal$subject, baseline_age$subject)]

  # ---- TIV: participant level, z-scored across participants ------------------
  tiv_subject <- unique(nodal[, c("subject", "tiv_mean")])
  if (anyDuplicated(tiv_subject$subject)) stop("TIV is not constant within participant.")
  if (anyNA(tiv_subject$tiv_mean)) stop("At least one participant has missing TIV.")
  tiv_subject$tiv_z <- as.numeric(scale(tiv_subject$tiv_mean))
  nodal$tiv_z <- tiv_subject$tiv_z[match(nodal$subject, tiv_subject$subject)]

  # ---- Euler number: mean over hemispheres, z-scored across participants ----
  eul <- read.csv(euler_csv, stringsAsFactors = FALSE)
  eul$subject <- sub("^sub-", "", eul$subject)
  if (!all(c("subject", "lh_holes", "rh_holes") %in% names(eul))) {
    stop("Euler file must contain subject, lh_holes and rh_holes.")
  }
  if (anyDuplicated(eul$subject)) stop("Euler file must have one row per participant.")
  missing_euler <- setdiff(unique(nodal$subject), eul$subject)
  if (length(missing_euler) > 0) {
    stop("Missing Euler value for: ", paste(missing_euler, collapse = ", "))
  }
  # Standardise over the analysed participants only (scripts/02 already
  # restricts the file to them, so this only matters if the file has extras).
  eul <- eul[eul$subject %in% unique(nodal$subject), ]
  eul$euler_mean <- ((2 - 2 * eul$lh_holes) + (2 - 2 * eul$rh_holes)) / 2
  eul$euler_z <- as.numeric(scale(eul$euler_mean))
  nodal$euler_z <- eul$euler_z[match(nodal$subject, eul$subject)]

  # ---- Factors and table checks --------------------------------------------
  nodal$group   <- factor(nodal$group, levels = c("control", "SCI"))
  nodal$sex     <- factor(nodal$sex)
  nodal$scanner <- factor(nodal$scanner)

  if (any(duplicated(nodal[, c("subject", "timepoint", "region")]))) {
    stop("Duplicate subject x timepoint x region rows detected.")
  }
  analysis_vars <- c("wnd", "time_axis", "group", "age_baseline", "sex",
                     "scanner", "tiv_z", "euler_z")
  if (anyNA(nodal[, analysis_vars])) {
    n_na <- colSums(is.na(nodal[, analysis_vars]))
    stop("Missing analysis values: ",
         paste(paste0(names(n_na[n_na > 0]), "=", n_na[n_na > 0]), collapse = ", "))
  }
  if (length(unique(nodal$region)) != n_parcels) {
    stop("Expected ", n_parcels, " parcels; found ", length(unique(nodal$region)), ".")
  }
  per_visit <- aggregate(region ~ subject + timepoint, nodal, function(z) length(unique(z)))
  if (any(per_visit$region != n_parcels)) {
    stop("At least one subject-timepoint does not contain all ", n_parcels, " parcels.")
  }

  nodal
}

# Mean SCI time since injury at baseline, and the control baseline values.
# Used to check BASELINE_TIME_ANCHOR against the data.
baseline_time_summary <- function(d) {
  bl <- unique(d[d$timepoint == "ses-BASE", c("subject", "group", "time_axis")])
  list(
    sci_mean       = mean(bl$time_axis[bl$group == "SCI"]),
    control_values = unique(bl$time_axis[bl$group == "control"])
  )
}
