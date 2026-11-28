# =============================================================================
# 03  Parcel-wise linear mixed models of MIND weighted nodal degree
#
# For each of the 400 parcels:
#   wnd ~ time_axis * group + age_baseline + sex + scanner + tiv_z + euler_z
#         + (1 | subject)                                   REML, lme4::lmer
#
# time_axis = months since injury, i.e. days since injury / 30 (controls:
#             BASELINE_TIME_ANCHOR at baseline, then BASELINE_TIME_ANCHOR +
#             months since their baseline scan). Constants in R/constants.R.
#
# Tests (all Kenward-Roger df, via emmeans + pbkrtest):
#   baseline : SCI - control at time_axis = BASELINE_TIME_ANCHOR (mean SCI
#              baseline time since injury)
#   interaction : SCI slope - control slope (Group x Time)
#   slopes   : control slope and SCI slope separately (follow-up analysis)
# BH-FDR across 400 parcels, separately for baseline, interaction and each
# group's slope.
#
# Hedges' g (Feingold, 2009, growth-model effect size):
#   baseline    g = beta_baseline / SD_pooled_baseline x J
#   interaction g = beta_interaction x MONTHS_TO_SCALE_INTERACTION
#                   / SD_pooled_baseline x J
#   SD_pooled_baseline = pooled within-group SD of raw baseline WND
#   J = 1 - 3 / (4 df - 1),  df = n_SCI_baseline + n_control_baseline - 2
#
# The Euler number (euler_z) is part of the primary model.
#
# Outputs (in <stats_dir>):
#   MIND_PRIMARY_EULER_KR_stats_baseline_age.csv        (input to 05)
#   MIND_within_group_time_trends_PRIMARY_EULER_KR.csv
#   sessionInfo_03.txt, package_versions_03.csv
#
# Run from the repository root:  Rscript scripts/03_mind_lmm_stats.R
# =============================================================================

suppressPackageStartupMessages({
  library(lme4)
  library(emmeans)
})
if (!requireNamespace("pbkrtest", quietly = TRUE)) {
  stop("Package 'pbkrtest' is required for Kenward-Roger inference.")
}
if (!file.exists("config/config.R")) stop("Copy config/config_template.R to config/config.R first.")
source("config/config.R")
source("R/constants.R")
source("R/prepare_model_data.R")

# emmeans switches from Kenward-Roger to asymptotic df above this many
# observations; each parcel model has ~170, but set it explicitly.
emm_options(lmer.df = "kenward-roger", pbkrtest.limit = 1e5)

dir.create(PATHS$stats_dir, showWarnings = FALSE, recursive = TRUE)
out <- function(name) file.path(PATHS$stats_dir, name)
OUT_PRIMARY  <- out("MIND_PRIMARY_EULER_KR_stats_baseline_age.csv")
OUT_TRENDS   <- out("MIND_within_group_time_trends_PRIMARY_EULER_KR.csv")


# =============================================================================
# 1. Data
# =============================================================================

d <- prepare_model_data(file.path(PATHS$mind_dir, "wholecortex_nodal_degree.csv"),
                        PATHS$euler_csv, n_parcels = N_PARCELS)
regions <- sort(unique(d$region))

# ---- Check the two hard-coded time constants against the data --------------
bt <- baseline_time_summary(d)
if (abs(bt$sci_mean - BASELINE_TIME_ANCHOR) > CONSTANT_CHECK_TOLERANCE) {
  stop(sprintf("Mean SCI baseline time since injury is %.4f, but BASELINE_TIME_ANCHOR = %.2f.",
               bt$sci_mean, BASELINE_TIME_ANCHOR))
}
if (!all(abs(bt$control_values - BASELINE_TIME_ANCHOR) < CONSTANT_CHECK_TOLERANCE)) {
  warning("Control baseline time_axis values are not all equal to BASELINE_TIME_ANCHOR: ",
          paste(round(bt$control_values, 3), collapse = ", "))
}

timing <- read.csv(PATHS$timing_csv, stringsAsFactors = FALSE)
if (all(c("subject", "session", "exact_months") %in% names(timing))) {
  timing$subject <- sub("^sub-", "", timing$subject)
  sci <- unique(d$subject[d$group == "SCI"])
  has <- function(code) unique(d$subject[d$group == "SCI" &
           sub("^TF", "FU", sub("^TU", "FU", sub("^ses-", "", d$timepoint))) == code])
  both <- intersect(has("BASE"), has("FU12"))
  m12 <- mean(timing$exact_months[timing$subject %in% both & timing$session == "FU12"])
  cat(sprintf("Mean baseline-to-12-month interval, SCI (n = %d): %.4f months\n", length(both), m12))
  if (abs(m12 - MONTHS_TO_SCALE_INTERACTION) > CONSTANT_CHECK_TOLERANCE) {
    stop(sprintf("Recomputed interval %.4f differs from MONTHS_TO_SCALE_INTERACTION = %.2f.",
                 m12, MONTHS_TO_SCALE_INTERACTION))
  }
} else {
  warning("Timing file has no exact_months column; MONTHS_TO_SCALE_INTERACTION not re-checked.")
}

cat("Participants:", length(unique(d$subject)), "| parcels:", length(regions),
    "| SCI baseline mean time since injury:", round(bt$sci_mean, 3), "months\n\n")


# =============================================================================
# 2. Helpers
# =============================================================================

# Pooled within-group SD of raw baseline WND, and Hedges' J.
pooled_baseline <- function(x) {
  bl <- x[x$timepoint == "ses-BASE", ]
  s1 <- bl$wnd[bl$group == "SCI"]
  s0 <- bl$wnd[bl$group == "control"]
  n1 <- sum(!is.na(s1)); n0 <- sum(!is.na(s0))
  if (n1 < 2 || n0 < 2) return(list(sd = NA_real_, J = NA_real_, df = NA_real_, n_sci = n1, n_control = n0))
  df_h <- n1 + n0 - 2                        # for J only, not for the model tests
  list(sd = sqrt(((n1 - 1) * var(s1, na.rm = TRUE) + (n0 - 1) * var(s0, na.rm = TRUE)) / df_h),
       J = 1 - 3 / (4 * df_h - 1), df = df_h, n_sci = n1, n_control = n0)
}

conv_message <- function(m) {
  msg <- m@optinfo$conv$lme4$messages
  if (is.null(msg)) "" else paste(msg, collapse = " | ")
}
optimizer_code <- function(m) {
  code <- m@optinfo$conv$opt
  if (is.null(code) || length(code) == 0) NA_integer_ else as.integer(code[1])
}

# Fit one parcel and run all Kenward-Roger tests.
fit_parcel <- function(formula, x, label) {
  m <- tryCatch(lmer(formula, data = x, REML = TRUE),
                error = function(e) stop("Model failed for ", label, ": ", conditionMessage(e)))
  inf <- tryCatch(suppressMessages({
    # (emmeans notes that `group` is in an interaction: expected, because the
    # contrast is deliberately evaluated at one time point.)
    emm <- emmeans(m, ~ group, at = list(time_axis = BASELINE_TIME_ANCHOR),
                   lmer.df = "kenward-roger")
    baseline <- summary(contrast(emm, method = "revpairwise"), infer = TRUE, adjust = "none")
    trends <- emtrends(m, ~ group, var = "time_axis", lmer.df = "kenward-roger")
    trends_sum <- summary(trends, infer = TRUE, adjust = "none")
    interaction <- summary(contrast(trends, method = "revpairwise"), infer = TRUE, adjust = "none")
    list(baseline = baseline, trends = trends_sum, interaction = interaction)
  }), error = function(e) stop("Kenward-Roger inference failed for ", label, ": ", conditionMessage(e)))

  trend_col <- grep("\\.trend$", names(inf$trends), value = TRUE)
  if (length(trend_col) != 1) stop("No unique '.trend' column for ", label)
  inf$trend_col <- trend_col
  inf$idx_control <- which(as.character(inf$trends$group) == "control")
  inf$idx_sci     <- which(as.character(inf$trends$group) == "SCI")
  if (length(inf$idx_control) != 1 || length(inf$idx_sci) != 1) stop("Group trends not found for ", label)
  if (!identical(as.character(inf$baseline$contrast), "SCI - control")) {
    stop("Unexpected contrast direction for ", label, ": ", inf$baseline$contrast)
  }

  list(m = m, inf = inf, ps = pooled_baseline(x))
}

FORMULA_PRIMARY  <- wnd ~ time_axis * group + age_baseline + sex + scanner + tiv_z + euler_z + (1 | subject)


# =============================================================================
# 3. Primary analysis
# =============================================================================

primary_rows <- vector("list", length(regions))
trend_rows   <- vector("list", length(regions))

for (i in seq_along(regions)) {
  reg <- regions[i]
  x <- d[d$region == reg, ]
  f <- fit_parcel(FORMULA_PRIMARY, x, paste0("PRIMARY / ", reg))
  m <- f$m; bct <- f$inf$baseline; ict <- f$inf$interaction; trs <- f$inf$trends
  tc <- f$inf$trend_col; ic <- f$inf$idx_control; isci <- f$inf$idx_sci; ps <- f$ps
  beta_baseline <- bct$estimate[1]
  beta_int      <- ict$estimate[1]

  primary_rows[[i]] <- data.frame(
    region = reg,
    n_subjects = length(unique(model.frame(m)$subject)),
    n_obs = nobs(m),
    # baseline SCI - control at BASELINE_TIME_ANCHOR
    beta_groupSCI = beta_baseline, se_groupSCI = bct$SE[1],
    ci_low_groupSCI = bct$lower.CL[1], ci_high_groupSCI = bct$upper.CL[1],
    df_groupSCI_KR = bct$df[1], t_groupSCI = bct$t.ratio[1], p_groupSCI = bct$p.value[1],
    hedges_g_baseline = beta_baseline / ps$sd * ps$J,
    # Group x Time = SCI slope - control slope
    beta_interaction = beta_int, se_interaction = ict$SE[1],
    ci_low_interaction = ict$lower.CL[1], ci_high_interaction = ict$upper.CL[1],
    df_interaction_KR = ict$df[1], t_interaction = ict$t.ratio[1], p_interaction = ict$p.value[1],
    interaction_scale_months = MONTHS_TO_SCALE_INTERACTION,
    hedges_g_interaction_scaled = beta_int * MONTHS_TO_SCALE_INTERACTION / ps$sd * ps$J,
    # group-specific slopes
    beta_control_slope = trs[[tc]][ic], se_control_slope = trs$SE[ic],
    ci_low_control_slope = trs$lower.CL[ic], ci_high_control_slope = trs$upper.CL[ic],
    df_control_slope_KR = trs$df[ic], t_control_slope = trs$t.ratio[ic], p_control_slope = trs$p.value[ic],
    beta_SCI_slope = trs[[tc]][isci], se_SCI_slope = trs$SE[isci],
    ci_low_SCI_slope = trs$lower.CL[isci], ci_high_SCI_slope = trs$upper.CL[isci],
    df_SCI_slope_KR = trs$df[isci], t_SCI_slope = trs$t.ratio[isci], p_SCI_slope = trs$p.value[isci],
    # effect-size denominator
    pooled_sd_baseline = ps$sd, df_hedges = ps$df,
    n_sci_baseline = ps$n_sci, n_control_baseline = ps$n_control,
    # diagnostics
    singular = isSingular(m, tol = 1e-4), optimizer_code = optimizer_code(m),
    convergence_message = conv_message(m),
    stringsAsFactors = FALSE
  )

  trend_rows[[i]] <- data.frame(
    region = reg, group = as.character(trs$group),
    n_subjects_model = length(unique(model.frame(m)$subject)), n_obs_model = nobs(m),
    beta_months = trs[[tc]], se = trs$SE, ci_low = trs$lower.CL, ci_high = trs$upper.CL,
    df_KR = trs$df, t = trs$t.ratio, p = trs$p.value,
    hedges_g_scaled_months = trs[[tc]] * MONTHS_TO_SCALE_INTERACTION / ps$sd * ps$J,
    singular = isSingular(m, tol = 1e-4), optimizer_code = optimizer_code(m),
    convergence_message = conv_message(m),
    stringsAsFactors = FALSE
  )
  if (i %% 50 == 0) cat("  primary:", i, "/", length(regions), "\n")
}

primary <- do.call(rbind, primary_rows)
trends_primary <- do.call(rbind, trend_rows)
# Column name records the scaling interval, e.g. hedges_g_scaled_11_847_months
names(trends_primary)[names(trends_primary) == "hedges_g_scaled_months"] <-
  paste0("hedges_g_scaled_", gsub(".", "_", format(MONTHS_TO_SCALE_INTERACTION), fixed = TRUE), "_months")
stopifnot(nrow(primary) == N_PARCELS, !anyNA(primary$p_groupSCI), !anyNA(primary$p_interaction))

primary$p_groupSCI_fdr          <- p.adjust(primary$p_groupSCI, method = "BH")
primary$p_interaction_fdr       <- p.adjust(primary$p_interaction, method = "BH")
primary$significant_baseline    <- primary$p_groupSCI_fdr < FDR_ALPHA
primary$significant_interaction <- primary$p_interaction_fdr < FDR_ALPHA

stopifnot(nrow(trends_primary) == 2 * N_PARCELS, all(table(trends_primary$group) == N_PARCELS),
          !anyNA(trends_primary$p))
trends_primary$q <- ave(trends_primary$p, trends_primary$group, FUN = function(p) p.adjust(p, method = "BH"))
trends_primary$sig_fdr     <- trends_primary$q < FDR_ALPHA
trends_primary$sig_nominal <- trends_primary$p < 0.05
trends_primary$direction   <- ifelse(trends_primary$beta_months < 0, "decrease", "increase")

write.csv(primary, OUT_PRIMARY, row.names = FALSE)
write.csv(trends_primary, OUT_TRENDS, row.names = FALSE)

cat("FDR-significant baseline parcels:", sum(primary$significant_baseline), "\n")
cat("FDR-significant Group x Time parcels:", sum(primary$significant_interaction),
    sprintf("(minimum q = %.3f)\n", min(primary$p_interaction_fdr)))
cat("Singular fits:", sum(primary$singular), "| fits with convergence messages:",
    sum(primary$convergence_message != ""), "\n")
for (g in c("control", "SCI")) {
  r <- trends_primary[trends_primary$group == g, ]
  cat(sprintf("%s slopes: nominal p < .05 = %d; q < .05 = %d; min q = %.4f\n",
              g, sum(r$p < .05), sum(r$q < FDR_ALPHA), min(r$q)))
}


# =============================================================================
# 4. Reproducibility record
# =============================================================================

writeLines(capture.output(sessionInfo()), out("sessionInfo_03.txt"))
pk <- c("lme4", "emmeans", "pbkrtest", "Matrix")
write.csv(data.frame(Package = pk, Version = vapply(pk, function(p) as.character(packageVersion(p)), "")),
          out("package_versions_03.csv"), row.names = FALSE)
cat("Done. Outputs in", PATHS$stats_dir, "\n")
