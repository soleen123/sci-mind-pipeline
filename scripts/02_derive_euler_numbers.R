# =============================================================================
# 02  Surface-reconstruction quality: Euler number per participant
#
# For every analysed participant, reads the number of holes in each
# hemisphere's surface before topology correction, from the participant's
# longitudinal BASE TEMPLATE. The .long. scans inherit the template's
# topology, so this is one value per participant per hemisphere.
#
#   Euler number  = 2 - 2 x holes   (per hemisphere; 2 = no holes)
#
# Note: FreeSurfer's "defects found" count (in recon-all.log) is a different
# number from the hole count; this script uses holes.
#
# Source, in order of preference:
#   stats/aseg.stats lines "lhSurfaceHoles" / "rhSurfaceHoles"
#   otherwise V - E + F of surf/?h.orig.nofix  (holes = (2 - Euler) / 2)
#
# Output: <euler_csv> with subject, lh_holes, rh_holes, source,
#         total_holes, total_euler, group  (input to script 03,
#         which use the MEAN of the two hemispheres' Euler numbers)
# Also prints a group comparison of the defect counts.
#
# Run from the repository root:  Rscript scripts/02_derive_euler_numbers.R
# =============================================================================

if (!file.exists("config/config.R")) stop("Copy config/config_template.R to config/config.R first.")
source("config/config.R")

nodal_csv <- file.path(PATHS$mind_dir, "wholecortex_nodal_degree.csv")
if (!file.exists(nodal_csv)) stop("Run scripts/01 first: ", nodal_csv, " not found.")
dir.create(dirname(PATHS$euler_csv), showWarnings = FALSE, recursive = TRUE)

# ---- readers -----------------------------------------------------------------

# aseg.stats line format:
# "# Measure lhSurfaceHoles, lhSurfaceHoles, Number of defect holes ..., 21, unitless"
holes_from_aseg <- function(dir) {
  f <- file.path(dir, "stats", "aseg.stats")
  if (!file.exists(f)) return(c(lh = NA_real_, rh = NA_real_))
  lines <- readLines(f, warn = FALSE)
  get1 <- function(key) {
    x <- grep(paste0("Measure ", key, ","), lines, value = TRUE)[1]
    if (is.na(x)) return(NA_real_)
    as.numeric(trimws(strsplit(x, ",")[[1]][4]))
  }
  c(lh = get1("lhSurfaceHoles"), rh = get1("rhSurfaceHoles"))
}

# Fallback: Euler characteristic of the uncorrected surface mesh.
holes_from_surface <- function(dir) {
  if (!requireNamespace("freesurferformats", quietly = TRUE)) return(c(lh = NA_real_, rh = NA_real_))
  one <- function(hemi) {
    p <- file.path(dir, "surf", paste0(hemi, ".orig.nofix"))
    if (!file.exists(p)) return(NA_real_)
    s  <- freesurferformats::read.fs.surface(p)
    f  <- s$faces
    a  <- c(f[, 1], f[, 2], f[, 3]); b <- c(f[, 2], f[, 3], f[, 1])
    lo <- pmin(a, b); hi <- pmax(a, b)
    n_edges <- length(unique(lo * (max(hi) + 1) + hi))   # undirected edges
    euler <- nrow(s$vertices) - n_edges + nrow(f)
    (2 - euler) / 2
  }
  c(lh = one("lh"), rh = one("rh"))
}

# ---- collect from base templates ----------------------------------------------
# Base templates are the folders named sub-XXXX (no .long., no _ses-).
folders <- list.dirs(PATHS$freesurfer_dir, recursive = FALSE, full.names = FALSE)
base_folders <- folders[grepl("^sub-", folders) & !grepl("\\.long\\.|_ses-", folders)]
cat("Base templates found:", length(base_folders), "\n")

res <- do.call(rbind, lapply(base_folders, function(s) {
  d <- file.path(PATHS$freesurfer_dir, s)
  h <- holes_from_aseg(d); src <- "aseg.stats"
  if (anyNA(h)) {
    cat("  no aseg.stats holes for", s, "- computing from ?h.orig.nofix\n")
    h <- holes_from_surface(d); src <- "orig.nofix"
  }
  data.frame(subject = s, lh_holes = h[["lh"]], rh_holes = h[["rh"]], source = src)
}))

# ---- restrict to the analysed sample ------------------------------------------
nodal <- read.csv(nodal_csv, stringsAsFactors = FALSE)
id <- function(x) sub("^sub-", "", x)
analysed <- unique(nodal[, c("subject", "group")])

missing <- setdiff(id(analysed$subject), id(res$subject[!is.na(res$lh_holes) & !is.na(res$rh_holes)]))
if (length(missing) > 0) stop("No hole counts for: ", paste(missing, collapse = ", "))

keep <- res[id(res$subject) %in% id(analysed$subject), ]
keep$total_holes <- keep$lh_holes + keep$rh_holes
keep$total_euler <- (2 - 2 * keep$lh_holes) + (2 - 2 * keep$rh_holes)
keep$group <- factor(analysed$group[match(id(keep$subject), id(analysed$subject))],
                     levels = c("control", "SCI"))
if (anyNA(keep$group)) stop("Group not found for some participants.")

cat("\nParticipants:", nrow(keep), "\n"); print(table(keep$group))
if (any(keep$source != "aseg.stats")) {
  cat("From surfaces instead of aseg.stats:", paste(keep$subject[keep$source != "aseg.stats"], collapse = ", "), "\n")
}

# ---- group comparison -------------------------------------------------------
keep$euler_mean <- (keep$total_euler) / 2          # value used as the covariate
fmt <- function(x) sprintf("mean %.1f (SD %.1f), median %.1f, range %.0f to %.0f",
                           mean(x), sd(x), median(x), min(x), max(x))
for (g in levels(keep$group)) {
  cat(sprintf("%-8s n = %2d  Euler (mean of hemispheres): %s\n",
              g, sum(keep$group == g), fmt(keep$euler_mean[keep$group == g])))
}
show_test <- function(label, expr) {
  cat("\n", label, "\n", sep = "")
  print(tryCatch(expr, error = function(e) paste("not run:", conditionMessage(e))))
}
show_test("Wilcoxon rank-sum test, total holes:", wilcox.test(total_holes ~ group, data = keep))
show_test("Welch t-test, total holes:", t.test(total_holes ~ group, data = keep))

grDevices::pdf(file.path(dirname(PATHS$euler_csv), "euler_by_group.pdf"), width = 4, height = 4)
boxplot(euler_mean ~ group, data = keep, ylab = "Euler number (mean of hemispheres)", xlab = NULL)
points(jitter(as.numeric(keep$group), 0.4), keep$euler_mean, pch = 16, col = "grey40")
invisible(grDevices::dev.off())

keep$euler_mean <- NULL
write.csv(keep, PATHS$euler_csv, row.names = FALSE)
cat("\nWrote", PATHS$euler_csv, "\n")
