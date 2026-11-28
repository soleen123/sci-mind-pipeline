# =============================================================================
# Analysis constants shared by every R script in this repository.
# =============================================================================

# ---- MIND construction (scripts/01_compute_mind_wnd.R) ----------------------
# Vertex-wise FreeSurfer features used to build each parcel's multivariate
# distribution. Files read from <subject>/surf/?h.<feature> (curv falls back to
# ?h.curve if ?h.curv is absent).
MIND_FEATURES <- c("thickness", "sulc", "volume", "area", "curv")

# Number of nearest neighbours in the k-NN Kullback-Leibler estimator
# (Sebenius et al., 2023 use k = 1).
MIND_K <- 1

# Parcellation annotation in each subject's label/ folder:
#   label/lh.<MIND_ANNOT_NAME>.annot, label/rh.<MIND_ANNOT_NAME>.annot
MIND_ANNOT_NAME <- "Schaefer400_7Networks"

# The analysis expects this many cortical parcels after removing the medial
# wall / unknown labels.
N_PARCELS <- 400

# Minimum fraction of unique feature rows per scan (reference MIND check).
MIND_MIN_UNIQUE_FRACTION <- 0.8

# Stamp written next to the checkpoints. It identifies the version of the
# MIND computation that produced them.
MIND_CODE_VERSION <- "v2_diag0_regionlist_qcgate_missingedgefix"

# ---- Statistical model (scripts/03_mind_lmm_stats.R) ------------------------
# Time (months since injury) at which the baseline SCI-control contrast is
# evaluated. Equals the mean time since injury at the SCI baseline scan, and
# is also the time value given to every control's baseline scan in the timing
# file. Script 03 checks this value against the data and stops if it differs.
# Times are days since injury / 30.
BASELINE_TIME_ANCHOR <- 1.4972222222

# Months used to scale the Group x Time interaction into an effect size:
# the mean interval between the baseline and 12-month scans in SCI
# participants with both scans (taken from the timing file's exact_months
# column). Script 03 recomputes it from the timing file when that file is
# available and stops if it differs.
MONTHS_TO_SCALE_INTERACTION <- 11.847

# False discovery rate threshold.
FDR_ALPHA <- 0.05

# Tolerance used when the scripts re-derive a constant from the data.
CONSTANT_CHECK_TOLERANCE <- 0.005
