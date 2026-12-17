# age is modelled as continuous (age_num) rather than binned into w14-15/w17-19 -- more
# statistical power with only 5 source experiments, and avoids an arbitrary cutoff at the
# boundary. Fallback: Ca_peak_Analysis_Sync_Spks_age_binned.R has the original binned-age version.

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
library(RColorBrewer)
library(lme4)
library(lmerTest)      # Satterthwaite df on lmer summary/anova + emmeans contrasts
library(emmeans)       # pairwise contrasts from the mixed model
library(bestNormalize) # per-metric normalizing transform, only for a metric that is not a correlation

# bestNormalize picks each transform by random cross-validation: a fixed seed gives the same
# transforms, p-values and figures on every run
set.seed(1)


collate_calcium_peaks <- function(path, pattern = "_synchrony_metrics\\.csv$") {
  files <- list.files(
    path        = path,
    pattern     = pattern,
    full.names  = TRUE,
    recursive   = TRUE
  )
  
  if (length(files) == 0) {
    stop("No files matching '", pattern, "' found in: ", path)
  }

  # Keep only the latest '<YYYYMMDD_HHMM>_Suite2p_Analysis' run per session --
  # same rule as the notebook's pooled cells (latest_analysis_csvs()). Without
  # this, every older re-run of a session got averaged in with the current one.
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
df_sync <- collate_calcium_peaks(data_dir)

df_sync <- df_sync |>
  tidyr::separate(
    col   = source,
    into  = c("age", "location", NA),
    sep   = "_",
    extra = "drop",
    remove = FALSE
  ) |>
  mutate(
    # keep the decimal week (w14.3 -> 14.3), same as Week/age_num in Ca_peak_Analysis_Pooled.R
    age_num  = as.numeric(str_extract(age, "[0-9]+(\\.[0-9]+)?")),
    location = factor(location, levels = c("apex", "base"))
  )

glimpse(df_sync)

# --- average synchrony metrics per recording ---

# PropagationConsistency / MedianWaveSpeed_um_s (the old plane-wave analysis)
# were removed: the fitted speeds were set by the 1 s event window and the
# 256x128 px grid (~115-125 px/s regardless of zoom), so um/s just tracked
# um/px -- which differs between the younger and older sessions -- and the
# R2 filter passed ~half the events by chance. Sessions whose latest run
# predates that change still carry those rows in their CSV; the filter
# below drops them.
# *_local = the same metrics restricted to cells within a fixed radius (POP_RADIUS_UM in the
# notebook's Spatial Coupling cell), so they don't depend on the field-of-view size.
# MeanPearsonR (since 2026-12-17) replaces the raw Golomb-Rinzel index: for z-scored traces
# chi2 = 1/N + (N-1)/N * mean r, so the raw index mostly measured the number of cells, and
# (N chi2 - 1)/(N - 1) = the mean pairwise r. All four use partner pairs only (centroids >= 15 um
# apart, MIN_PAIR_DIST_UM in the notebook).
sync_metric_levels <- c("MedianPearsonR", "MeanPearsonR",
                        "MedianPearsonR_local", "MeanPearsonR_local")

sync_means <- df_sync |>
  dplyr::filter(Metric %in% sync_metric_levels) |>
  group_by(source, Metric, location, age_num) |>
  summarise(value = mean(Value, na.rm = TRUE), .groups = "drop") |>
  rename(metric = Metric) |>
  mutate(metric = factor(metric, levels = sync_metric_levels))

sync_labels <- c(
  MedianPearsonR       = "Median Pearson R",
  MeanPearsonR         = "Mean Pearson R (population synchrony)",
  MedianPearsonR_local = "Median Pearson R (fixed radius)",
  MeanPearsonR_local   = "Mean Pearson R (fixed radius)"
)

# --- plot experiment averages ---

my_cols <- brewer.pal(8, "Dark2")[c(1, 4, 5)]

# ── Statistics ────────────────────────────────────────────────────────────────
# Design differs from the FWHM/burst scripts: sync_means is ALREADY one row
# per (source, location, metric) -- there's no cell-level data here, so the
# uneven-cell-count pseudoreplication problem doesn't apply.
#
# One row per session, but the sessions are not independent: each fetus (one week) was
# imaged at apex and base. Random intercept per fetus (fetus_of()):
#   lmerTest::lmer(value_bn ~ age_num * location + (1 | fetus))  -- 14 sessions, 8 fetuses;
# age varies between fetuses, location within. (Before the fetus was known this was a plain
# lm: (1 | session) cannot be fitted with one row per session.) If the fetus variance is
# estimated at 0 (singular fit) the model is the same as that lm.
#
# Model selection per metric: same "drop if ns" logic as the other scripts --
# start from age_num*location, drop the interaction if ns, then drop age_num's
# main effect if that's ns too (Type III Satterthwaite F-tests, lmerTest::anova()).
#
# Transform: all four metrics are correlation coefficients -> Fisher z (atanh), the standard
# move for correlations, not a generic bestNormalize transform (the bestNormalize branch
# below is only reached by a metric that is not a correlation).
#
# The whole per-metric block stays wrapped in tryCatch (mirroring the original
# Wilcoxon version's safety net for n=5) so one unfittable metric doesn't
# take down the others -- with age_num*location now needing 4 parameters off
# maybe 8-10 rows, this is thinner than ever.
#
# Two annotation types per facet (text, not brackets -- see FWHM_height.R for
# why a continuous age_num rules out brackets):
#   - age_slope: the age_num effect (per location if the interaction survived,
#     one overall slope otherwise, or "dropped" if it didn't clear ns)
#   - location_contrast: apex vs base, evaluated at mean age_num when age_num
#     is still in the model

loc_pal <- c("apex" = "#B03903", "base" = "#0D57A1")  # apex orange / base blue, as in the notebook (its fit-line colours)

sig_stars <- function(p) {
  dplyr::case_when(
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE      ~ "ns"
  )
}

run_lme_stats <- function(data) {

  lme_models     <- list()
  transform_used <- list()
  age_fit        <- list()

  result <- purrr::map_dfr(levels(data$metric), function(m) {
    tryCatch({
      d <- dplyr::filter(data, metric == m)
      d$fetus <- fetus_of(d$source, d$age_num)
      mean_age <- mean(d$age_num, na.rm = TRUE)

      # -- transform --
      if (grepl("PearsonR", m)) {
        v <- d$value
        if (any(abs(v) >= 1, na.rm = TRUE)) {
          message(m, ": clipping |r| >= 1 slightly before atanh to avoid Inf")
          v <- pmin(pmax(v, -0.999999), 0.999999)
        }
        d$value_bn <- atanh(v)
        transform_used[[m]] <<- "Fisher z (atanh)"
      } else {
        bn <- tryCatch(
          bestNormalize::bestNormalize(d$value, allow_orderNorm = FALSE, quiet = TRUE),
          error = function(e) NULL
        )
        if (is.null(bn)) {
          message(m, ": bestNormalize failed (likely too few points) -- fitting raw values")
          d$value_bn <- d$value
          transform_used[[m]] <<- "raw (bestNormalize failed)"
        } else {
          d$value_bn <- as.numeric(predict(bn))
          transform_used[[m]] <<- class(bn$chosen_transform)[1]
        }
      }
      message(m, ": using transform '", transform_used[[m]], "'")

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
                            inverse = switch(transform_used[[m]],
                                             "Fisher z (atanh)" = tanh,
                                             "raw (bestNormalize failed)" = identity,
                                             function(y) predict(bn, newdata = y, inverse = TRUE)),
                            forward = switch(transform_used[[m]],
                                             "Fisher z (atanh)" = function(x) atanh(pmin(pmax(x, -0.999999), 0.999999)),
                                             "raw (bestNormalize failed)" = identity,
                                             function(x) predict(bn, newdata = x)))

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

      # age_slope: per-location slopes if the interaction survived, one
      # overall slope if only the main effect survived, else a "dropped" row.
      # Satterthwaite df per coefficient (lmerTest).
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
    }, error = function(e) {
      message(m, ": LME stats skipped -- ", conditionMessage(e))
      tibble::tibble()
    })
  })

  attr(result, "lme_models")     <- lme_models
  attr(result, "transform_used") <- transform_used
  attr(result, "age_fit")        <- age_fit
  result
}

stat_p4 <- run_lme_stats(sync_means)
lme_models_p4    <- attr(stat_p4, "lme_models")
transform_used_p4 <- attr(stat_p4, "transform_used")

readr::write_csv(stat_p4, file.path(data_dir, "stat_p4_LME_results.csv"))

# ── Residual diagnostics ─────────────────────────────────────────────────────
# Residuals-vs-fitted and Normal Q-Q, per metric, on the scale actually used
# for fitting (Fisher z for the PearsonR metrics). With ~5 sources these will be noisy at best -- treat as a
# sanity check, not a definitive assumption test.
for (m in names(lme_models_p4)) {
  mod         <- lme_models_p4[[m]]
  fitted_vals <- fitted(mod)
  resid_vals  <- resid(mod)

  op <- par(mfrow = c(1, 2))
  plot(fitted_vals, resid_vals,
       main = paste0("Residuals vs Fitted - ", m, " (", transform_used_p4[[m]], ")"),
       xlab = "Fitted", ylab = "Residuals", pch = 16, col = scales::alpha("black", 0.5))
  abline(h = 0, lty = 2, col = "red")

  qqnorm(resid_vals, main = paste0("Normal Q-Q - ", m, " (", transform_used_p4[[m]], ")"),
         pch = 16, col = scales::alpha("black", 0.5))
  qqline(resid_vals, col = "red")
  par(op)
}

# ── Figures ──────────────────────────────────────────────────────────────────
# The shared standard for all pooled panels (fig_style.R). These metrics have one value per
# session. Main: the model's fit against age (fig_age_fit), the sessions as markers;
# supplementary (figures/supplementary): the superplot layout without violins, x = fetus
# ordered by age, apex left / base right, the two sessions of a fetus joined.
source("X:/Boaz_CA/Suite2p_Ca_Analysis/fig_style.R")
fig_init(dataset)
sync_fig_labels <- c(
  MedianPearsonR       = "Median pairwise r",
  MeanPearsonR         = "Mean pairwise r",
  MedianPearsonR_local = "Median pairwise r, local",
  MeanPearsonR_local   = "Mean pairwise r, local"
)
sync_ses <- function(m) sync_means |> dplyr::filter(metric == m) |>
  dplyr::transmute(session = as.character(source), value = value)
sync_st  <- function(m) dplyr::filter(stat_p4, metric == m)
sync_ms  <- setNames(sync_metric_levels, sync_metric_levels)
fig_save_panels(lapply(sync_ms, function(m)
  fig_age_fit(attr(stat_p4, "age_fit")[[m]], sync_st(m), sessions = sync_ses(m), y_lab = sync_fig_labels[[m]],
              label = fig_stats_label(sync_st(m), m), zero_line = grepl("PearsonR", m))), "sync")
fig_save_panels(lapply(sync_ms, function(m)
  fig_superplot(sessions = sync_ses(m), y_lab = sync_fig_labels[[m]],
                label = fig_stats_label(sync_st(m), m), zero_line = grepl("PearsonR", m))),
  "sync", dir = FIG$suppl_dir)
