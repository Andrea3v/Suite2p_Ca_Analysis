## Amplitude (peak height and prominence, dF/F) of the Ca2+ events of the notebook's one dF/F event
# detector (<session>_detected_peaks_calcium.csv: height and prominence >= EVENT_K = 4 noise SD, on the
# low-pass dF/F, noise-matched: every cell brought to one common noise level before detection). The same events give the rate, FWHM and long-event share in
# Ca_peak_Analysis_FWHM_burst_Spks.R (since 2026-12-17; before, amplitude and FWHM came from
# different detectors).
#
# age is modelled as continuous (age_num) rather than binned into w14-15/w17-19 -- more
# statistical power with only 8 fetuses (14 sessions), and avoids an arbitrary cutoff at the
# boundary. Fallback: Ca_peak_Analysis_FWHM_height_age_binned.R has the original binned-age version.

library(readr)
library(dplyr)
library(purrr)
library(fs)
# install.packages("see")
library(see)
# install.packages("tidyverse")  # if not already installed")
library(tidyverse)
# install.packages("patchwork")  # only if you want them stacked
library(patchwork)
library(lme4)
library(lmerTest)  # Satterthwaite df on lmer summary/anova + emmeans contrasts
library(emmeans)   # pairwise contrasts from the mixed model
library(bestNormalize)  # per-metric normalizing transform, chosen by CV

# bestNormalize picks each transform by random cross-validation (and geom_jitter is random):
# a fixed seed gives the same transforms, p-values and figures on every run
set.seed(1)

collate_calcium_peaks <- function(path, pattern = "detected_peaks_calcium\\.csv$") {
  files <- list.files(
    path        = path,
    pattern     = pattern,
    full.names  = TRUE,
    recursive   = TRUE
  )

  if (length(files) == 0) {
    stop("No files matching '", pattern, "' found in: ", path)
  }

  # Keep only the latest '<YYYYMMDD_HHMM>_Suite2p_Analysis' run per session -- same rule
  # as the notebook's pooled cells (latest_analysis_csvs()) and Ca_peak_Analysis_Sync_Spks.R.
  # Reading every run pooled each session's peaks across re-runs, whose cell numbers can
  # refer to different ROIs.
  runs <- tibble::tibble(
    file    = files,
    session = basename(dirname(dirname(files))),
    run_ts  = stringr::str_extract(basename(dirname(files)), "^\\d{8}_\\d{4}")
  ) |>
    dplyr::group_by(session) |>
    dplyr::slice_max(run_ts, n = 1, with_ties = FALSE) |>
    dplyr::ungroup()

  message("Found ", length(files), " file(s); reading the latest run for each of ",
          nrow(runs), " session(s).")

  runs$file |>
    set_names(runs$session) |>
    map_dfr(read_csv, show_col_types = FALSE, .id = "source")
}

# --- load all data ---
# Dataset -- same switch as DATASET in the notebook's first cell; results are written there too:
#   "native"  = X:\Boaz_CA\Data_new2: the cellpose-segmented sessions, each at its own pixel size
#   "matched" = X:\Boaz_CA\Data_matched: every session downsampled to one pixel size by
#               make_matched_dataset.py (same ROIs as native), so ages are compared at the
#               same resolution
#   "core"    = X:\Boaz_CA\Data_matched_core: as "matched", with every trace from a fixed
#               60 um2 core of its ROI (the same number of pixels per ROI in every session)
dataset  <- "core"   # the dataset used from 2026-11-30 on
data_dir <- c(native  = r"(X:\Boaz_CA\Data_new2)",
              matched = r"(X:\Boaz_CA\Data_matched)",
              core    = r"(X:\Boaz_CA\Data_matched_core)")[[dataset]]
# Fetus of a session = week + recording date. Each week is a different fetus, whose apex and
# base were imaged as two sessions (w18.0_apex_mid_may16_2026 + w18.0_base_may16_2026):
# 14 sessions from 8 fetuses. Used as a random effect, so age (between fetuses) rests on 8
# independent units and apex vs base is compared within each fetus.
fetus_of <- function(session, age_num) {
  paste0("w", age_num, "_", stringr::str_extract(tolower(session), "[a-z]+[0-9]+_[0-9]{4}$"))
}
df <- collate_calcium_peaks(data_dir)

df <- df |>
  tidyr::separate(
    col   = source,
    into  = c("age", "location", NA),   # NA silently drops the date portion
    sep   = "_",
    extra = "drop",    # any tokens beyond the 3rd are dropped
    remove = FALSE     # keep the original source column
  )
df <- df |>
  mutate(
    age_num = as.numeric(str_extract(age, "[0-9]+(\\.[0-9]+)?")),   # decimal week: w14.3 -> 14.3
    Cell    = factor(Cell),
  )

glimpse(df)

#### plot

# metrics <- c("PeakHeight", "Prominence", "FWHM_s")
metrics <- c("PeakHeight", "Prominence")
df_long <- df |>
  select(source, Cell, age, age_num, location, all_of(metrics)) |>
  pivot_longer(all_of(metrics), names_to = "metric", values_to = "value") |>
  mutate(
    metric   = factor(metric,   levels = metrics),
    location = factor(location, levels = c("apex", "base"))
  )

# ---- Plot 1: average within each (source, Cell) first ----
df_cell_means <- df_long |>
  group_by(source, Cell, metric) |>
  summarise(value = mean(value, na.rm = TRUE), .groups = "drop")

# Every peak is kept: no outlier filter (a Tukey 1.5x IQR filter on the pooled peaks used
# to be applied here; dropped 2026-11-30, no fixed cut-offs).
df_long_clean <- df_long |> filter(is.finite(value))

# set metrics labels for plot
metric_labels <- c(
  PeakHeight = "Peak height (ΔF/F0)",
  Prominence = "Prominence (ΔF/F0)"
  # FWHM_s     = "FWHM (s)"
)

# Recompute per-cell means from cleaned data
df_cell_means_clean <- df_long_clean |>
  group_by(source, Cell, metric, age_num, location) |>
  summarise(value = median(value, na.rm = TRUE), .groups = "drop")

# ── Statistics ─────────────────────────────────────────────────────────────
# Design: location (apex/base) x age_num (continuous); 14 sessions (`source`) from 8
# fetuses (fetus_of(): each fetus = one week, imaged at apex and base).
#   - age_num is FIXED per fetus -> between-fetus predictor
#   - location varies WITHIN a fetus (apex and base sessions) -> within-fetus factor
#   - the replicates are the sessions (2026-12-17): every cell is transformed (value_bn), each
#     session's mean of its cells is one data point, and the model is value_bn ~ ... +
#     (1 | fetus) on these 14 points. Per-cell models with (1 | fetus/source) estimated the
#     fetus and session variance as 0 for most metrics, and then tested the age effect as if
#     the cells were independent (Satterthwaite df ~770).
# Model selection per metric: start from value_bn ~ age_num*location + (1|fetus)
# (Satterthwaite F-tests via lmerTest). Drop the interaction if ns, then drop
# age_num's main effect if that's ns too -- age only stays in the final model
# where it earns its place, instead of being forced in as a binary group.
#
# Two annotation types per facet (text, not brackets -- a bracket needs a
# discrete x pair, and age_num is now a continuous x-axis):
#   - age_slope: the age_num effect (per location if the interaction survived,
#     one overall slope otherwise, or "dropped" if it didn't clear ns)
#   - location_contrast: apex vs base, evaluated at mean age_num when age_num
#     is still in the model

loc_pal <- c("apex" = "#B03903", "base" = "#0D57A1")  # apex orange / base blue, as in the notebook (its fit-line colours)

lme_models <- list()  # stashed here per metric, used for residual diagnostics below
bn_models  <- list()  # bestNormalize objects per metric, for back-transform / reporting
age_fit    <- list()  # model behind the age p + back-transform, per metric (age-fit panels)

sig_stars <- function(p) {
  dplyr::case_when(
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE      ~ "ns"
  )
}

run_lme_stats <- function(data) {

  purrr::map_dfr(levels(data$metric), function(m) {
    d <- dplyr::filter(data, metric == m)
    d$fetus <- fetus_of(d$source, d$age_num)
    mean_age <- mean(d$age_num, na.rm = TRUE)

    # Normalize the response before fitting -- residuals on the raw scale
    # looked bad. allow_orderNorm = FALSE keeps the candidate set to
    # log/sqrt/Box-Cox/Yeo-Johnson/arcsinh so the transform stays a simple,
    # nameable formula (orderNorm is a rank transform with no closed form,
    # which makes effect sizes hard to talk about even though p-values
    # would still be valid).
    bn <- bestNormalize::bestNormalize(d$value, allow_orderNorm = FALSE, quiet = TRUE)
    d$value_bn <- as.numeric(predict(bn))
    message(m, ": bestNormalize picked '", class(bn$chosen_transform)[1], "'")
    bn_models[[m]] <<- bn
    # Session level (2026-12-17): the sessions are the replicates. Each session's mean of its
    # cells on the transformed scale is one data point, with fetus as random effect (apex vs base
    # within fetus, age between the 8 fetuses). Per-cell models with (1|fetus/source) fitted the
    # fetus and session variance as 0 for most metrics and then tested as if the cells were
    # independent. A session with few cells counts as much as one with many.
    d <- d |> dplyr::group_by(source, fetus, age_num, location) |>
      dplyr::summarise(value_bn = mean(value_bn), n_cells = dplyr::n(), .groups = "drop")
    mean_age <- mean(d$age_num)

    mod_full   <- lmerTest::lmer(value_bn ~ age_num * location + (1 | fetus), data = d)
    p_interact <- anova(mod_full)["age_num:location", "Pr(>F)"]

    if (p_interact >= 0.05) {
      mod_main <- lmerTest::lmer(value_bn ~ age_num + location + (1 | fetus), data = d)
      p_age    <- anova(mod_main)["age_num", "Pr(>F)"]

      if (p_age >= 0.05) {
        mod        <- lmerTest::lmer(value_bn ~ location + (1 | fetus), data = d)
        age_status <- "dropped"
        message(m, ": age_num dropped (interaction p=", round(p_interact, 3),
                ", main effect p=", round(p_age, 3), ") -> value_bn ~ location + (1|fetus)")
      } else {
        mod        <- mod_main
        age_status <- "main_effect"
        message(m, ": age_num:location dropped (p=", round(p_interact, 3),
                ") -> value_bn ~ age_num + location + (1|fetus)")
      }
    } else {
      mod        <- mod_full
      age_status <- "interaction"
      message(m, ": age_num:location kept (p=", round(p_interact, 3), ")")
    }
    lme_models[[m]] <<- mod
    # the model behind the age p (age x area, or age + area), for the age-fit panel
    age_fit[[m]] <<- list(mod = if (age_status == "interaction") mod_full else mod_main,
                          inverse = function(y) predict(bn, newdata = y, inverse = TRUE),
                          forward = function(x) predict(bn, newdata = x))

    # location_contrast: apex vs base, at mean age_num if age_num survived
    emm_loc <- if (age_status == "dropped") {
      emmeans::emmeans(mod, pairwise ~ location, adjust = "BH")
    } else {
      emmeans::emmeans(mod, pairwise ~ location, at = list(age_num = mean_age), adjust = "BH")
    }
    loc_row <- as.data.frame(emm_loc$contrasts) |>
      dplyr::transmute(
        metric          = factor(m, levels = levels(data$metric)),
        comparison_type = "location_contrast",
        term            = "apex - base",
        estimate        = estimate,
        SE              = SE,
        df              = df,
        p.value         = p.value,
        p.signif        = sig_stars(p.value)
      )

    # age_slope: per-location slopes if the interaction survived, one overall
    # slope if only the main effect survived, else a "dropped" placeholder row
    age_rows <- if (age_status == "interaction") {
      trends <- emmeans::emtrends(mod, ~ location, var = "age_num")
      as.data.frame(summary(trends, infer = c(TRUE, TRUE))) |>
        dplyr::transmute(
          metric          = factor(m, levels = levels(data$metric)),
          comparison_type = "age_slope",
          term            = paste0("age_num @ ", location),
          estimate        = age_num.trend,
          SE              = SE,
          df              = df,
          p.value         = p.value,
          p.signif        = sig_stars(p.value)
        )
    } else if (age_status == "main_effect") {
      co <- summary(mod)$coefficients
      tibble::tibble(
        metric          = factor(m, levels = levels(data$metric)),
        comparison_type = "age_slope",
        term            = "age_num",
        estimate        = co["age_num", "Estimate"],
        SE              = co["age_num", "Std. Error"],
        df              = co["age_num", "df"],
        p.value         = co["age_num", "Pr(>|t|)"],
        p.signif        = sig_stars(co["age_num", "Pr(>|t|)"])
      )
    } else {
      tibble::tibble(
        metric          = factor(m, levels = levels(data$metric)),
        comparison_type = "age_slope",
        term            = "age_num",
        estimate        = NA_real_,
        SE              = NA_real_,
        df              = NA_real_,
        p.value         = p_age,
        p.signif        = "dropped"
      )
    }

    dplyr::bind_rows(age_rows, loc_row) |>
      # for the BH summary across metrics (Ca_stats_summary.R)
      dplyr::mutate(p_interaction = p_interact, model = age_status)
  })
}

stat_p1 <- run_lme_stats(df_cell_means_clean)
# stat_p2 <- run_lme_stats(df_long_clean)  # all-peaks-pooled disabled for now

# Save the stats table (one row per age-slope / location-contrast per metric)
readr::write_csv(stat_p1, file.path(data_dir, "stat_p1_LME_height_results.csv"))

# ── Residual diagnostics (per metric) ────────────────────────────────────────
# 1) Residuals vs fitted -> checks for non-constant variance / non-linearity
# 2) Normal Q-Q of residuals -> checks the normality assumption the LME relies on
# Fit is now on the bestNormalize-transformed scale (see message() output above
# for which transform was picked per metric).
for (m in names(lme_models)) {
  mod         <- lme_models[[m]]
  fitted_vals <- fitted(mod)
  resid_vals  <- resid(mod)

  op <- par(mfrow = c(1, 2))
  plot(fitted_vals, resid_vals,
       main = paste0("Residuals vs Fitted - ", m,
                      " (", class(bn_models[[m]]$chosen_transform)[1], ")"),
       xlab = "Fitted", ylab = "Residuals", pch = 16, col = scales::alpha("black", 0.5))
  abline(h = 0, lty = 2, col = "red")

  qqnorm(resid_vals, main = paste0("Normal Q-Q - ", m,
                      " (", class(bn_models[[m]]$chosen_transform)[1], ")"),
         pch = 16, col = scales::alpha("black", 0.5))
  qqline(resid_vals, col = "red")
  par(op)
}
# If either plot still looks off (funnel shape in resid-vs-fitted, heavy
# S-curve in Q-Q), the transform alone likely isn't the issue anymore --
# look at whether (1|fetus) is enough, or whether variance genuinely differs
# by age_num/location (would need e.g. nlme::lme with a varIdent structure).

# ── Figures ──────────────────────────────────────────────────────────────────
# The shared standard for all pooled panels (fig_style.R). Main: the model's fit against age
# (fig_age_fit); supplementary (figures/supplementary): superplots, per session a half-violin of
# its cells and its median as the large marker, x = fetus ordered by age, apex left / base right.
source("X:/Boaz_CA/Suite2p_Ca_Analysis/fig_style.R")
fig_init(dataset)
as_cells <- function(m) {
  df_cell_means_clean |> dplyr::filter(metric == m) |>
    dplyr::transmute(session = as.character(source), value = value)
}
amp_fig <- list(peak_height = list(m = "PeakHeight", y = "Peak height (ΔF/F)"),
                prominence  = list(m = "Prominence", y = "Prominence (ΔF/F)"))
amp_st <- function(m) dplyr::filter(stat_p1, metric == m)
fig_save_panels(lapply(amp_fig, function(f)
  fig_age_fit(age_fit[[f$m]], amp_st(f$m), cells = as_cells(f$m), y_lab = f$y, log_y = TRUE,
              label = fig_stats_label(amp_st(f$m), f$m))), "amplitude")
fig_save_panels(lapply(amp_fig, function(f)
  fig_superplot(as_cells(f$m), y_lab = f$y, log_y = TRUE, label = fig_stats_label(amp_st(f$m), f$m))),
  "amplitude", dir = FIG$suppl_dir)

# save burst_long_clean as .csv
filename_df_amplitude <- file.path(data_dir,"amplitude_DF.csv")
write.csv(df_cell_means_clean,filename_df_amplitude)
