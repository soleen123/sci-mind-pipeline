# =============================================================================
# Local paths. Copy this file to config/config.R and edit the paths.
# =============================================================================

PATHS <- list(
  # ---- inputs ---------------------------------------------------------------
  # FreeSurfer longitudinal output folder. Contains one folder per scan,
  # named <subject>_<session>.long.<subject> (e.g.
  # sub-CON0001_ses-BASE.long.sub-CON0001), and one base-template folder per
  # participant (e.g. sub-CON0001). Each scan folder must contain
  # label/?h.Schaefer400_7Networks.annot (the Schaefer atlas mapped to that
  # subject; scripts/00b_map_schaefer_atlas.sh makes these).
  freesurfer_dir   = "/path/to/freesurfer_longitudinal_output",

  # Participant list: columns subject, group (control / SCI), ses_prefix.
  # See config/participants_example.csv.
  participants_csv = "config/participants.csv",

  # One row per subject x session: subject, session (BASE, FU02, FU06, FU12),
  # time_axis (months since injury = days / 30; controls: BASELINE_TIME_ANCHOR
  # + months since their baseline scan), age, sex, scanner. Optional column
  # exact_months (months since the subject's own baseline scan) lets script 03
  # re-derive MONTHS_TO_SCALE_INTERACTION.
  timing_csv       = "/path/to/timing_lookup.csv",

  # One row per subject: subject, TIV_mean_mm3. Made by scripts/00_extract_tiv.R.
  tiv_csv          = "outputs/00_tiv/TIV_per_subject.csv",

  # FreeSurfer fsaverage subject folder (surf/?h.inflated) for the figure.
  fsaverage_dir    = "/path/to/fsaverage",
  # Where the Schaefer fsaverage annotations are stored / downloaded to.
  schaefer_annot_dir = "/path/to/schaefer2018_annot",

  # ---- outputs (relative paths are relative to the repository root) --------
  tiv_dir     = "outputs/00_tiv",
  mind_dir    = "outputs/01_mind",
  euler_csv   = "outputs/02_euler/euler_numbers.csv",
  stats_dir   = "outputs/03_stats",
  spin_dir    = "outputs/05_spin_test",       # scripts/05 output folder
  figure_dir  = "outputs/04_figure"
)

# Number of parallel workers for MIND (parallel::mclapply; forking is not
# available on Windows, where this is forced to 1).
N_CORES <- max(1, parallel::detectCores() - 2)

# If checkpoints from a different MIND code version are found, script 01
# stops. Set to TRUE to delete them and recompute instead.
CLEAR_STALE_CHECKPOINTS <- FALSE
