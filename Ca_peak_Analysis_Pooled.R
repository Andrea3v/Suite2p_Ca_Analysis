# age is modelled as continuous (age_num, from Week) rather than binned into
# w14-15/w17-19 -- more statistical power with only ~5 source experiments, and
# avoids an arbitrary cutoff at the boundary. Fallback:
# Ca_peak_Analysis_Pooled_age_binned.R has the original binned-age version.

library(readr)
library(dplyr)
library(purrr)
library(fs)
library(tidyr)
library(stringr)
library(tidyverse)
library(patchwork)
library(RColorBrewer)
library(lme4)
library(lmerTest)      # Satterthwaite df on lmer summary/anova + emmeans contrasts
library(emmeans)       # pairwise contrasts from the mixed model
library(bestNormalize) # per-metric normalizing transform, chosen by CV

# bestNormalize picks each transform by random cross-validation (and geom_jitter is random):
# a fixed seed gives the same transforms, p-values and figures on every run
set.seed(1)

# --- paths ---
# Dataset -- same switch as DATASET in the notebook's first cell (whose pooled cells write
# pooled_metrics.csv into these folders); results are written there too:
#   "native"  = Pooled_Analysis (Data_new2: each session at its own pixel size)
#   "matched" = Pooled_Analysis_matched (Data_matched: all sessions at one pixel size)
#   "core"    = Pooled_Analysis_matched_core (Data_matched_core: as matched, every trace
#               from a fixed 60 um2 core of its ROI)
dataset  <- "core"   # the dataset used from 2026-11-30 on
data_dir <- c(native  = r"(X:\Boaz_CA\Pooled_Analysis)",
              matched = r"(X:\Boaz_CA\Pooled_Analysis_matched)",
              core    = r"(X:\Boaz_CA\Pooled_Analysis_matched_core)")[[dataset]]
# Fetus of a session = week + recording date. Each week is a different fetus, whose apex and
# base were imaged as two sessions (w18.0_apex_mid_may16_2026 + w18.0_base_may16_2026):
# 14 sessions from 8 fetuses. Used as a random effect, so age (between fetuses) rests on 8
# independent units and apex vs base is compared within each fetus.
fetus_of <- function(session, age_num) {
  paste0("w", age_num, "_", stringr::str_extract(tolower(session), "[a-z]+[0-9]+_[0-9]{4}$"))
}
# Figures follow the shared standard for all pooled panels (fig_style.R)
source("X:/Boaz_CA/Suite2p_Ca_Analysis/fig_style.R")
fig_init(dataset)
# NOTE: pooled_metrics.csv (written by the notebook's pooled cell) carries everything used
# here, one row per kept cell. The coupling metrics are computed on noise-matched, re-deconvolved
# activity (notebook, since 2026-12-17); *_unmatched columns hold the original values. The event metrics (MedianFWHM_s, EventRate_per_min, N_events,
# MedianPeakHeight_dFF, CV_ISI) all come from the notebook's one dF/F event detector (since
# 2026-12-17); the coupling metrics use partner pairs only (centroids >= 15 um apart).

# ── Load pooled per-cell metrics ─────────────────────────────────────────────
pooled <- readr::read_csv(file.path(data_dir, "pooled_metrics.csv"),
                          show_col_types = FALSE) |>
  mutate(Cell = as.integer(Cell))

# ── Raw (non-z-scored) amplitude: each cell's median dF/F peak height ─────────
# Peak height (above the baseline), not prominence, since 2026-12-17: prominence was chosen
# when many detected events were noise; with the noise-matched 4 SD detector the amplitude is
# the peak height, as in the amplitude panels (Ca_peak_Analysis_FWHM_height.R).
# Taken from pooled_metrics.csv itself: MedianPeakHeight_dFF = median peak height of the
# cell's dF/F peaks in its session's detected_peaks_calcium.csv (latest run), so it comes
# from the same ROI. It used to be joined in from X:\Boaz_CA\Data\amplitude_DF.csv by
# Session + Cell: that file is from the original Suite2p segmentation, where a cell number
# is a different ROI, and the inner join dropped every unmatched cell from ALL metrics
# (245 of 1342 cells kept, 5 sessions lost).
if (!"MedianPeakHeight_dFF" %in% names(pooled)) {
  stop("pooled_metrics.csv has no MedianPeakHeight_dFF column -- re-run the notebook's ",
       "pooled cell (Per-cell metrics vs age) to regenerate it.")
}
df_merged <- pooled |> dplyr::mutate(PeakHeight_raw = MedianPeakHeight_dFF)

message(sum(is.na(df_merged$PeakHeight_raw)), " of ", nrow(df_merged), " cells have no dF/F peak ",
        "(no PeakHeight_raw / BurstIndex_raw; kept for the other metrics)")

# ── Data-quality exclusions ───────────────────────────────────────────────────
# None by value: every cell is kept (2026-11-30). A hard cut at MedianFWHM_s > 2.5 s used to
# drop cells from ALL metrics here; long events now stay in each cell's median FWHM (a
# descriptive long-event share is in Ca_peak_Analysis_FWHM_burst_Spks.R). A cell whose median FWHM is 0 only gets no
# BurstIndex_raw (division by 0), it stays in the other metrics.

# 2) w18.0_apex_mid_may16_2026 was a partial/broken recording (tif export
#    failure -- recording_duration_s = 82.8s vs ~600s everywhere else),
#    since re-recorded at full length. Excluded outright rather than relying
#    on the FWHM filter alone, since low-burst-count cells from a truncated
#    recording aren't comparable to full recordings even when their
#    individual FWHM values happen to fall under the 2.5s cutoff.
# n_before <- nrow(df_merged)
# df_merged <- df_merged |> dplyr::filter(Session != "w18.0_apex_mid_may16_2026")
# message(n_before - nrow(df_merged), " row(s) dropped: w18.0_apex_mid_may16_2026 (partial/broken recording, since re-recorded)")

glimpse(df_merged)

# ── Derive BurstIndex_raw, location/age_num ───────────────────────────────────
# BurstIndex_raw = raw peak height / raw FWHM_s (prominence / FWHM until 2026-12-17) -- both are strictly positive
# physical quantities, so this ratio is always well-defined and positive,
# unlike the original BurstIndex column (MedianAmplitude_z / MedianFWHM_z),
# which can blow up whenever MedianFWHM_z sits near zero (a ratio-of-z-scores
# instability -- visible in the raw data as occasional extreme outliers).
#
# age_num is just Week, renamed for consistency with the other three scripts.
# The old age_group binning (Week <= 16 -> "w14-15", Week >= 17 -> "w17-19")
# also silently dropped any row landing in the 16-17 gap; continuous age has
# no such gap, so nothing needs excluding on that basis (verified separately
# that no rows in this dataset actually fell in 16-17 anyway).
df_merged <- df_merged |>
  dplyr::mutate(
    BurstIndex_raw = dplyr::if_else(MedianFWHM_s > 0, PeakHeight_raw / MedianFWHM_s, NA_real_),
    location = factor(Location, levels = c("apex", "base")),
    age_num  = Week
  )

n_before <- nrow(df_merged)
df_merged <- df_merged |> tidyr::drop_na(age_num, location)
message(n_before - nrow(df_merged), " row(s) dropped: missing age_num or unrecognized location",
        " (location must be exactly 'apex' or 'base' -- anything else became NA at the factor() step above)")

# ── Long format (per-cell) for stats, plus a per-session median summary for
#    overlaying on the plot ────────────────────────────────────────────────
# The LME below (since 2026-12-17) fits one value per session -- the mean of its cells on the
# transformed scale -- with (1 | fetus); the pair regressions further down stay per cell.
# session_summary is a SEPARATE, smaller table (one row per Session x
# location) used only to overlay each session's median directly on the plot,
# so the number of independent replicates the stats are actually testing is
# visible at a glance, without changing what the stats themselves are fit on.
# NeighbourCoupling_r (from the notebook's Spatial (Neighbour) Coupling cell):
# each cell's mean Pearson r (3 s-binned spks) with cells whose centroid is
# within 45 um. LocalExcess_r = NeighbourCoupling_r minus the same cell's mean
# r with cells > 60 um away -- the part of its coupling specific to physical
# neighbours, with slow tissue-wide co-modulation subtracted out. Both are NA
# for cells with no neighbour in range -- those rows drop out of these metrics
# only (drop_na(value) below), not out of the other metrics.
# LocalPopCoupling_r = PopCoupling_r restricted to cells within a fixed radius (POP_RADIUS_UM
# in the notebook), so it doesn't depend on the field-of-view size
# CV_ISI (regularity of inter-event intervals) was dropped on 2026-12-17: with the noise-matched
# event detector only ~110 cells have the >= 4 events it needs. The column stays in pooled_metrics.csv.
pooled_metric_levels <- c("PopCoupling_r", "LocalPopCoupling_r", "NeighbourCoupling_r", "LocalExcess_r",
                          "BurstIndex_raw")

df_long_pooled <- df_merged |>
  dplyr::select(Session, Cell, location, age_num, PopCoupling_r, LocalPopCoupling_r, NeighbourCoupling_r,
                LocalExcess_r, BurstIndex_raw) |>
  tidyr::pivot_longer(cols = c(PopCoupling_r, LocalPopCoupling_r, NeighbourCoupling_r, LocalExcess_r,
                               BurstIndex_raw),
                      names_to = "metric", values_to = "value") |>
  dplyr::mutate(metric = factor(metric, levels = pooled_metric_levels)) |>
  tidyr::drop_na(value)

session_summary <- df_merged |>
  dplyr::group_by(Session, age_num, location) |>
  dplyr::summarise(
    PopCoupling_r       = median(PopCoupling_r, na.rm = TRUE),
    LocalPopCoupling_r  = median(LocalPopCoupling_r, na.rm = TRUE),
    NeighbourCoupling_r = median(NeighbourCoupling_r, na.rm = TRUE),
    LocalExcess_r       = median(LocalExcess_r, na.rm = TRUE),
    BurstIndex_raw      = median(BurstIndex_raw, na.rm = TRUE),
    n_cells             = dplyr::n(),
    .groups = "drop"
  ) |>
  tidyr::pivot_longer(cols = c(PopCoupling_r, LocalPopCoupling_r, NeighbourCoupling_r, LocalExcess_r,
                               BurstIndex_raw),
                      names_to = "metric", values_to = "value") |>
  dplyr::mutate(metric = factor(metric, levels = pooled_metric_levels)) |>
  tidyr::drop_na(value)

metric_labels_pooled <- c(
  PopCoupling_r       = "Population coupling (r)",
  LocalPopCoupling_r  = "Local population coupling (r, fixed radius)",
  NeighbourCoupling_r = "Neighbour coupling (r, ≤45 µm, 3 s bins)",
  LocalExcess_r       = "Local coupling excess (neighbour − far r)",
  BurstIndex_raw      = "Burst index (ΔF/F peak height / FWHM)"
)

# ── Statistics ────────────────────────────────────────────────────────────────
# Per-cell data, many cells per Session (unevenly distributed), sessions nested in
# fetuses (fetus_of(): each fetus = one week, imaged at apex and base). The replicates are
# the sessions (2026-12-17): each cell is transformed, each session's mean of its cells is
# one data point, and lmer(... + (1 | fetus)) on these 14 points makes apex vs base a
# within-fetus comparison and bases the age effect on the 8 fetuses. Per-cell models with
# (1 | fetus/Session) estimated the fetus and session variance as 0, and then tested the age
# effect as if the ~1300 cells were independent. The lm() fallback below stays as a
# robustness measure.
#
# Model selection per metric: same "drop if ns" logic as the other three
# scripts -- start from age_num*location, drop the interaction if ns, then
# drop age_num's main effect if that's ns too. Each refit goes through
# fit_lme_or_lm() so the lm() fallback stays available at every step, and
# get_term_pvalue()/get_coef_df() dispatch on the fitted model's class so the
# same code path works whether lmerTest's Satterthwaite F-test/per-coefficient
# df or lm's Type I anova()-via-drop1() F-test/single residual df applies.
#
# Transform: PopCoupling_r and NeighbourCoupling_r are bounded correlation
# coefficients -> Fisher z (atanh), same treatment as MedianPearsonR in the
# sync script. LocalExcess_r is a DIFFERENCE of mean correlations (centred
# near 0, not itself a correlation), so it takes the bestNormalize route
# below like the other non-correlation metrics. BurstIndex_raw
# (a non-negative, right-skewed ratio) goes through bestNormalize
# (wrapped in tryCatch, falls back to raw on error).
#
# The whole per-metric block is wrapped in tryCatch so one unfittable metric
# doesn't take down the other.
#
# Two annotation types per facet (text, not brackets -- a bracket needs a
# discrete x pair, and age_num is now a continuous x-axis):
#   - age_slope: the age_num effect (per location if the interaction survived,
#     one overall slope otherwise, or "dropped" if it didn't clear ns)
#   - location_contrast: apex vs base, evaluated at mean age_num when age_num
#     is still in the model

loc_pal <- c("apex" = "#B03903", "base" = "#0D57A1")  # apex orange / base blue, as in the notebook (its fit-line colours)

# Age colours: fig_age_colour() (fig_style.R), the same palette as the notebook

sig_stars <- function(p) {
  dplyr::case_when(
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE      ~ "ns"
  )
}

fit_lme_or_lm <- function(formula, data, label = "") {
  mod <- tryCatch(
    lmerTest::lmer(formula, data = data),
    error = function(e) {
      message(label, ": (1|fetus) not estimable (", conditionMessage(e),
              ") -- falling back to fixed-effects lm()")
      NULL
    }
  )
  if (is.null(mod)) mod <- lm(lme4::nobars(formula), data = data)
  mod
}

get_term_pvalue <- function(mod, term) {
  if (inherits(mod, "lm")) drop1(mod, test = "F")[term, "Pr(>F)"] else anova(mod)[term, "Pr(>F)"]
}

get_coef_df <- function(mod, term) {
  if (inherits(mod, "lm")) df.residual(mod) else summary(mod)$coefficients[term, "df"]
}

run_lme_stats <- function(data) {

  lme_models     <- list()
  transform_used <- list()
  age_fit        <- list()

  result <- purrr::map_dfr(levels(data$metric), function(m) {
    tryCatch({
      d <- dplyr::filter(data, metric == m)
      d$fetus <- fetus_of(d$Session, d$age_num)
      mean_age <- mean(d$age_num, na.rm = TRUE)

      # -- transform --
      if (m %in% c("PopCoupling_r", "LocalPopCoupling_r", "NeighbourCoupling_r")) {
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
          message(m, ": bestNormalize failed -- fitting raw values")
          d$value_bn <- d$value
          transform_used[[m]] <<- "raw (bestNormalize failed)"
        } else {
          d$value_bn <- as.numeric(predict(bn))
          transform_used[[m]] <<- class(bn$chosen_transform)[1]
        }
      }
      message(m, ": using transform '", transform_used[[m]], "'")

      # Session level (2026-12-17): the sessions are the replicates. Each session's mean of its
      # cells on the transformed scale is one data point, with fetus as random effect (apex vs base
      # within fetus, age between the 8 fetuses). Per-cell models with (1|fetus/Session) fitted the
      # fetus and session variance as 0 for most metrics and then tested as if the cells were
      # independent. A session with few cells counts as much as one with many.
      d <- d |> dplyr::group_by(Session, fetus, age_num, location) |>
        dplyr::summarise(value_bn = mean(value_bn), n_cells = dplyr::n(), .groups = "drop")
      mean_age <- mean(d$age_num)

      mod_full   <- fit_lme_or_lm(value_bn ~ age_num * location + (1 | fetus), d, m)
      p_interact <- get_term_pvalue(mod_full, "age_num:location")

      if (p_interact >= 0.05) {
        mod_main <- fit_lme_or_lm(value_bn ~ age_num + location + (1 | fetus), d, m)
        p_age    <- get_term_pvalue(mod_main, "age_num")

        if (p_age >= 0.05) {
          mod        <- fit_lme_or_lm(value_bn ~ location + (1 | fetus), d, m)
          age_status <- "dropped"
          message(m, ": age_num dropped (interaction p=", round(p_interact, 3),
                  ", main effect p=", round(p_age, 3), ") -> value_bn ~ location [+ (1|fetus)]")
        } else {
          mod        <- mod_main
          age_status <- "main_effect"
          message(m, ": age_num:location dropped (p=", round(p_interact, 3),
                  ") -> value_bn ~ age_num + location [+ (1|fetus)]")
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
      # overall slope if only the main effect survived, else a "dropped" row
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
          df              = get_coef_df(mod, "age_num"),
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

stat_pooled <- run_lme_stats(df_long_pooled)
lme_models_pooled     <- attr(stat_pooled, "lme_models")
transform_used_pooled <- attr(stat_pooled, "transform_used")

readr::write_csv(stat_pooled, file.path(data_dir, "stat_pooled_LME_results.csv"))

# ── Residual diagnostics ─────────────────────────────────────────────────────
# Residuals-vs-fitted and Normal Q-Q, per metric, on the scale actually used
# for fitting (Fisher z for PopCoupling_r/NeighbourCoupling_r, bestNormalize-or-raw for
# BurstIndex_raw).
for (m in names(lme_models_pooled)) {
  mod         <- lme_models_pooled[[m]]
  fitted_vals <- fitted(mod)
  resid_vals  <- resid(mod)

  op <- par(mfrow = c(1, 2))
  plot(fitted_vals, resid_vals,
       main = paste0("Residuals vs Fitted - ", m, " (", transform_used_pooled[[m]], ")"),
       xlab = "Fitted", ylab = "Residuals", pch = 16, col = scales::alpha("black", 0.5))
  abline(h = 0, lty = 2, col = "red")

  qqnorm(resid_vals, main = paste0("Normal Q-Q - ", m, " (", transform_used_pooled[[m]], ")"),
         pch = 16, col = scales::alpha("black", 0.5))
  qqline(resid_vals, col = "red")
  par(op)
}

# ── Figures ──────────────────────────────────────────────────────────────────
# fig_style.R standard. Main: the model's fit against age (fig_age_fit); supplementary
# (figures/supplementary): superplots, per session a half-violin of its cells and its median as
# the large marker, x = fetus ordered by age, apex left / base right.
pooled_fig <- list(
  PopCoupling_r       = list(y = "Population coupling (r)",       zero = TRUE),
  LocalPopCoupling_r  = list(y = "Local population coupling (r)", zero = TRUE),
  NeighbourCoupling_r = list(y = "Neighbour coupling (r)",        zero = TRUE),
  LocalExcess_r       = list(y = "Local coupling excess (Δr)",    zero = TRUE),
  BurstIndex_raw      = list(y = "Burst index (ΔF/F per s)",      log = TRUE)
)
pooled_cells <- function(m) df_long_pooled |> dplyr::filter(metric == m) |>
  dplyr::transmute(session = as.character(Session), value = value)
pooled_st <- function(m) dplyr::filter(stat_pooled, metric == m)
pooled_ms <- setNames(names(pooled_fig), names(pooled_fig))
fig_save_panels(lapply(pooled_ms, function(m) {
  f <- pooled_fig[[m]]
  fig_age_fit(attr(stat_pooled, "age_fit")[[m]], pooled_st(m), cells = pooled_cells(m), y_lab = f$y,
              label = fig_stats_label(pooled_st(m), m), zero_line = isTRUE(f$zero))
}), "pooled", ncol = 3)
fig_save_panels(lapply(pooled_ms, function(m) {
  f <- pooled_fig[[m]]
  fig_superplot(pooled_cells(m), y_lab = f$y, label = fig_stats_label(pooled_st(m), m),
                log_y = isTRUE(f$log), zero_line = isTRUE(f$zero))
}), "pooled", ncol = 3, dir = FIG$suppl_dir)
fig_save_legend()

# ── Pairwise regressions ──────────────────────────────────────────────────────
# These ask a different kind of question than everything above: not "does
# age/location shift metric X on average," but "do two properties of the same
# cell's activity trade off against / track each other, and does that
# relationship itself differ by age or location."
# Session level (2026-12-17), in two steps, so that the sessions are the replicates as in the
# rest of this script while the question stays about cells:
#   1) within each session: the OLS slope of y on x over its cells (transformed values; sessions
#      with >= 3 cells that have both values);
#   2) across sessions, with fetus as random effect (fit_lme_or_lm):
#        overall slope:               slope ~ 1        + (1 | fetus)   (mean within-session slope vs 0)
#        does slope differ by age:    slope ~ age_num  + (1 | fetus)
#        does slope differ by area:   slope ~ location + (1 | fetus)
# Per-cell models (y ~ x * age_num + (1 | fetus/Session)) tested the age and area differences of a
# slope as if the cells were independent (fetus and session variance estimated as 0), e.g.
# NeighbourCoupling_r ~ PopCoupling_r slope x age p < 0.001.
#
# y and x are each transformed before fitting (Fisher z for the coupling r, the event rate as it is,
# bestNormalize -- with tryCatch fallback to raw -- for everything else). The scatter plots
# are on the RAW scale: cells as light dots, each session's centre (its mean x and y on the
# transformed scale, back-transformed) as the large marker, and each session's own fitted line
# through it (the step-1 slopes the tests are about), drawn over the session's x range.

run_pair_regression <- function(data, x_var, y_var, x_label, y_label, description) {

  d <- data |>
    dplyr::select(Session, Cell, age_num, location,
                  dplyr::all_of(c(x_var, y_var))) |>
    tidyr::drop_na() |>
    dplyr::mutate(fetus = fetus_of(Session, age_num))

  transform_var <- function(v, name) {
    # the event rate stays a rate (events per min): the tests are on session slopes, so the cells
    # need no normalising transform, and its session markers are then the plain session rates, as
    # in the event-rate age panel (a per-pair bestNormalize choice put them elsewhere in each plot)
    if (name == "EventRate_per_min") return(list(values = v, label = "raw (events per min)", inverse = identity))
    if (name %in% c("PopCoupling_r", "NeighbourCoupling_r")) {
      vv <- pmin(pmax(v, -0.999999), 0.999999)
      list(values = atanh(vv), label = "Fisher z (atanh)", inverse = tanh)
    } else {
      bn <- tryCatch(bestNormalize::bestNormalize(v, allow_orderNorm = FALSE, quiet = TRUE),
                     error = function(e) NULL)
      if (is.null(bn)) {
        list(values = v, label = "raw (bestNormalize failed)", inverse = identity)
      } else {
        list(values = as.numeric(predict(bn)), label = class(bn$chosen_transform)[1],
             inverse = function(y) predict(bn, newdata = y, inverse = TRUE))
      }
    }
  }

  tx <- transform_var(d[[x_var]], x_var)
  ty <- transform_var(d[[y_var]], y_var)
  d$x_bn <- tx$values
  d$y_bn <- ty$values

  # step 1: each session's own slope
  ses <- d |>
    dplyr::group_by(Session, fetus, age_num, location) |>
    dplyr::summarise(n_cells = dplyr::n(), x_mean = mean(x_bn), y_mean = mean(y_bn),
                     # drawn range of the session's line (display only): the middle 90% of
                     # its cells, not min-max -- a line drawn out to one extreme cell runs past
                     # the bound of a Box-Cox transform with lambda < 0 and back-transforms to
                     # the top of the axis (peak height vs event rate)
                     x_min = unname(stats::quantile(x_bn, 0.05)),
                     x_max = unname(stats::quantile(x_bn, 0.95)),
                     slope = if (dplyr::n() >= 3 && stats::sd(x_bn) > 0) {
                       unname(stats::coef(stats::lm(y_bn ~ x_bn))[2])
                     } else NA_real_,
                     .groups = "drop") |>
    dplyr::filter(is.finite(slope))

  extract_term <- function(mod, pattern) {
    empty <- tibble::tibble(estimate = NA_real_, se = NA_real_, df = NA_real_, t = NA_real_, p = NA_real_)
    if (is.null(mod)) return(empty)
    co <- summary(mod)$coefficients
    rn <- grep(pattern, rownames(co), value = TRUE)
    if (length(rn) == 0) return(empty)
    tibble::tibble(estimate = co[rn[1], "Estimate"], se = co[rn[1], "Std. Error"],
                   df = if ("df" %in% colnames(co)) co[rn[1], "df"] else stats::df.residual(mod),
                   t = co[rn[1], "t value"], p = co[rn[1], "Pr(>|t|)"])
  }

  # step 2: the sessions are the replicates
  lab <- paste(y_var, "~", x_var)
  mod_overall <- suppressMessages(fit_lme_or_lm(slope ~ 1        + (1 | fetus), ses, paste(lab, "overall")))
  mod_age     <- suppressMessages(fit_lme_or_lm(slope ~ age_num  + (1 | fetus), ses, paste(lab, "x age")))
  mod_loc     <- suppressMessages(fit_lme_or_lm(slope ~ location + (1 | fetus), ses, paste(lab, "x area")))

  stats_df <- dplyr::bind_rows(
    extract_term(mod_overall, "^\\(Intercept\\)$") |> dplyr::mutate(term = "overall_slope"),
    extract_term(mod_age,     "^age_num$")         |> dplyr::mutate(term = "slope_diff_age"),
    extract_term(mod_loc,     "^locationbase$")    |> dplyr::mutate(term = "slope_diff_location")
  ) |>
    dplyr::mutate(
      pair        = paste0(y_var, " ~ ", x_var),
      n_sessions  = nrow(ses),
      n_cells     = sum(ses$n_cells),
      description = description,
      x_transform = tx$label,
      y_transform = ty$label,
      signif      = dplyr::case_when(
        is.na(p)  ~ NA_character_,
        p < 0.001 ~ "***",
        p < 0.01  ~ "**",
        p < 0.05  ~ "*",
        TRUE      ~ "ns"
      )
    ) |>
    dplyr::relocate(pair, term, .before = estimate)

  p_overall <- stats_df$p[stats_df$term == "overall_slope"]
  p_age     <- stats_df$p[stats_df$term == "slope_diff_age"]
  p_loc     <- stats_df$p[stats_df$term == "slope_diff_location"]

  # the plot's log axes need values > 0 (only a cell with a median FWHM of 0 is left out of the
  # plot; the analysis above uses every cell)
  d_plot <- dplyr::filter(d, dplyr::if_all(dplyr::any_of(c("PeakHeight_raw", "MedianFWHM_s")), ~ .x > 0))
  ses_pts <- ses |>
    dplyr::mutate(x = tx$inverse(x_mean), y = ty$inverse(y_mean),
                  colour = fig_age_colour(location, age_num))
  # each session's line over the middle 90% of its cells' x; y kept inside the observed range of the
  # transformed values so the back-transform stays defined
  y_rng <- range(d$y_bn)
  ses_lines <- purrr::map_dfr(seq_len(nrow(ses)), function(i) {
    s  <- ses[i, ]
    xt <- seq(s$x_min, s$x_max, length.out = 30)
    yt <- pmin(pmax(s$y_mean + s$slope * (xt - s$x_mean), y_rng[1]), y_rng[2])
    tibble::tibble(Session = s$Session, location = s$location, age_num = s$age_num,
                   x = tx$inverse(xt), y = ty$inverse(yt))
  }) |>
    dplyr::mutate(colour = fig_age_colour(location, age_num))
  plt <- ggplot(d_plot, aes(x = .data[[x_var]], y = .data[[y_var]])) +
    geom_point(aes(colour = fig_lighten(fig_age_colour(location, age_num), 0.55)), shape = 16,
               size = fig_size(FIG$cell_pt, 0), stroke = 0) +
    geom_line(data = ses_lines, aes(x, y, group = Session, colour = colour), inherit.aes = FALSE,
              linewidth = fig_lw(FIG$pair_line_pt * 1.5)) +
    geom_point(data = ses_pts, aes(x, y, shape = location, fill = colour), inherit.aes = FALSE,
               colour = "black", size = fig_size(FIG$fit_med_pt), stroke = fig_stroke(FIG$med_edge_pt)) +
    facet_wrap(~ location, labeller = labeller(location = c(apex = "Apex", base = "Base"))) +
    scale_colour_identity() + scale_fill_identity() +
    scale_shape_manual(values = FIG$area_shape, guide = "none") +
    fig_theme(ncol = 2) +
    # strictly positive, right-skewed metrics on log axes (as in the notebook's scatter grid)
    (if (x_var %in% c("PeakHeight_raw", "MedianFWHM_s")) scale_x_log10(labels = fig_log_labels) else NULL) +
    (if (y_var %in% c("PeakHeight_raw", "MedianFWHM_s")) scale_y_log10(labels = fig_log_labels) else NULL) +
    labs(x = x_label, y = y_label,
         subtitle = sprintf("within-session slope %s; slope × age %s; slope × area %s (%d sessions)",
                            fig_p(p_overall), fig_p(p_age), fig_p(p_loc), nrow(ses)))

  list(stats = stats_df, plot = plt, sessions = ses,
       models = list(overall = mod_overall, age = mod_age, location = mod_loc))
}

pair_defs <- list(
  list(x_var = "MedianFWHM_s", y_var = "PeakHeight_raw",
       x_label = "Event FWHM (s)", y_label = "Peak height (ΔF/F)",
       description = "Does burst amplitude scale with burst duration -- the relationship BurstIndex assumes is a simple ratio -- and does that scaling differ by age or location?"),
  list(x_var = "EventRate_per_min", y_var = "PeakHeight_raw",
       x_label = "Event rate (min\u207b\u00b9)", y_label = "Peak height (ΔF/F)",
       description = "Do cells with more events show smaller events (rate-amplitude trade-off, e.g. vesicle depletion / short-term depression) or larger events (shared excitability), and does this relationship differ by age or location?"),
  list(x_var = "PopCoupling_r", y_var = "EventRate_per_min",
       x_label = "Population coupling (r)", y_label = "Event rate (min\u207b\u00b9)",
       description = "Does a cell's event rate relate to how strongly it is coupled to population-wide activity, and does this relationship differ by age or location?"),
  # NB: the two coupling metrics differ in timescale as well as in space --
  # PopCoupling_r is frame-resolution, NeighbourCoupling_r uses 3 s bins.
  list(x_var = "PopCoupling_r", y_var = "NeighbourCoupling_r",
       x_label = "Population coupling (r)", y_label = "Neighbour coupling (r)",
       description = "Is a cell's coupling to its physical neighbours (<=45 um) just a reflection of its coupling to the whole population, or is there extra, spatially local coupling -- and does that differ by age or location?")
)

pair_results <- purrr::map(pair_defs, function(pd) {
  run_pair_regression(df_merged, pd$x_var, pd$y_var, pd$x_label, pd$y_label, pd$description)
})
names(pair_results) <- purrr::map_chr(pair_defs, ~ paste0(.x$y_var, "_vs_", .x$x_var))

stat_pair_regressions <- purrr::map_dfr(pair_results, "stats")
readr::write_csv(stat_pair_regressions, file.path(data_dir, "stat_pooled_pair_regressions.csv"))

for (nm in names(pair_results)) fig_save(pair_results[[nm]]$plot, paste0("pair_", nm))
fig_save(patchwork::wrap_plots(purrr::map(pair_results, "plot"), ncol = 2), "pair_overview", formats = c("svg", "png"))

# ── Correlation vs intercellular distance ─────────────────────────────────────
# Descriptive companion to NeighbourCoupling_r: every cell pair's Pearson r
# (3 s-binned spks) against centroid distance in um, from the notebook's
# pooled export (pooled_pair_distance_corr.csv, latest run per session).
# Thin lines = one per Session (binned mean r), coloured by age_num; black =
# mean of those session curves per location (each session weighted equally,
# so cell-rich sessions don't dominate). No separate stats here --
# NeighbourCoupling_r above is the tested summary of the short-distance end of
# these curves.
pairs_fp <- file.path(data_dir, "pooled_pair_distance_corr.csv")
if (file.exists(pairs_fp)) {
  dist_bin_um         <- 20
  max_dist_um         <- 300  # the smallest FOVs (~180-260 um wide) have few pairs beyond this
  neighbour_radius_um <- 45   # keep in sync with NEIGHBOUR_RADIUS_UM in the notebook
  coupling_bin_s      <- 3    # keep in sync with COUPLING_BIN_S in the notebook (label only)
  exclude_overlapping <- TRUE # keep in sync with EXCLUDE_OVERLAPPING_ROIS in the notebook

  pairs_raw <- readr::read_csv(pairs_fp, show_col_types = FALSE)
  # ROI pairs whose Suite2p masks share pixels (MasksOverlap) are mostly
  # fragments of one cell -- left out here, same as in NeighbourCoupling_r
  if (exclude_overlapping && "MasksOverlap" %in% names(pairs_raw)) {
    pairs_raw <- dplyr::filter(pairs_raw, !MasksOverlap)
  }
  # close pairs (centroids < MIN_PAIR_DIST_UM = 15 um, or overlapping masks) are not partners,
  # the same rule as the per-cell coupling metrics
  if ("ClosePair" %in% names(pairs_raw)) {
    pairs_raw <- dplyr::filter(pairs_raw, !ClosePair)
  }

  session_curves <- pairs_raw |>
    dplyr::filter(!is.na(Distance_um), !is.na(r_binned), Distance_um <= max_dist_um) |>
    dplyr::mutate(location = factor(Location, levels = c("apex", "base")),
                  age_num  = Week,
                  dist_bin = (floor(Distance_um / dist_bin_um) + 0.5) * dist_bin_um) |>
    tidyr::drop_na(location, age_num) |>
    dplyr::group_by(Session, location, age_num, dist_bin) |>
    dplyr::summarise(r = mean(r_binned), n_pairs = dplyr::n(), .groups = "drop")

  location_curves <- session_curves |>
    dplyr::group_by(location, dist_bin) |>
    dplyr::summarise(r = mean(r), n_sessions = dplyr::n(), .groups = "drop")

  # one line per session (session-level data, so no superplot), black = mean of the sessions
  p_dist <- ggplot(session_curves, aes(x = dist_bin, y = r)) +
    geom_hline(yintercept = 0, colour = "#B3B3B3", linewidth = fig_lw(0.4), linetype = "22") +
    geom_vline(xintercept = neighbour_radius_um, colour = "#666666", linewidth = fig_lw(0.4),
               linetype = "22") +
    geom_line(aes(group = Session, colour = fig_age_colour(location, age_num)),
              linewidth = fig_lw(0.6)) +
    geom_line(data = location_curves, colour = "black", linewidth = fig_lw(1)) +
    facet_wrap(~ location, labeller = labeller(location = c(apex = "Apex", base = "Base"))) +
    scale_colour_identity() +
    fig_theme(ncol = 2) +
    labs(x = "Centroid distance (µm)", y = sprintf("Pairwise r (%g s bins)", coupling_bin_s),
         subtitle = sprintf("dashed: neighbour radius (%g µm); black: mean of sessions", neighbour_radius_um))
  fig_save(p_dist, "corr_vs_distance")
} else {
  message("pooled_pair_distance_corr.csv not found in ", data_dir,
          " -- run the notebook's pooled cells first; skipping the r-vs-distance figure.")
}

df_merged |>
  dplyr::group_by(Session, age_num, location) |>
  dplyr::summarise(mean_r = mean(PopCoupling_r), n_cells = dplyr::n(), .groups = "drop") |>
  dplyr::arrange(location, age_num, Session) |>
  print(n = Inf)
