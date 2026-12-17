# Ca2+ EVENTS (since 2026-12-17): rate and FWHM (+ a descriptive long-event share) come from the notebook's one
# dF/F event detector (<session>_detected_peaks_calcium.csv: height and prominence >= EVENT_K = 4
# noise SD, the threshold set by the sign-flipped-trace check, on noise-matched traces: every cell
# brought to one common noise level first, so detection is equally sensitive in every session), not from spks bursts any more (the
# mean + 2 SD spks threshold passed mostly noise). The file name is kept for continuity.
#
# age is modelled as continuous (age_num) rather than binned into w14-15/w17-19 -- more
# statistical power with only 8 fetuses (14 sessions), and avoids an arbitrary cutoff at the
# boundary. Fallback: Ca_peak_Analysis_FWHM_burst_Spks_age_binned.R has the original
# binned-age version.

library(readr)
library(dplyr)
library(purrr)
library(fs)
# install.packages("tidyverse")  # if not already installed")
library(tidyverse)
# install.packages("patchwork")  # only if you want them stacked
library(patchwork)
library(lme4)
library(lmerTest)      # Satterthwaite df on lmer summary/anova + emmeans contrasts
library(emmeans)       # pairwise contrasts from the mixed model
library(bestNormalize) # per-metric normalizing transform, chosen by CV

# bestNormalize picks each transform by random cross-validation (and geom_jitter is random):
# a fixed seed gives the same transforms, p-values and figures on every run
set.seed(1)


# Keep only the latest '<YYYYMMDD_HHMM>_Suite2p_Analysis' run per session -- same rule
# as the notebook's pooled cells (latest_analysis_csvs()) and Ca_peak_Analysis_Sync_Spks.R.
# Reading every run counted each cell's bursts once per re-run of its session (burst
# frequency inflated by the number of runs) and mixed cell numbers from different runs.
latest_run_files <- function(path, pattern) {
  files <- list.files(
    path        = path,
    pattern     = pattern,
    full.names  = TRUE,
    recursive   = TRUE
  )

  if (length(files) == 0) {
    stop("No files matching '", pattern, "' found in: ", path)
  }

  runs <- tibble::tibble(
    file    = files,
    session = basename(dirname(dirname(files))),
    run_ts  = stringr::str_extract(basename(dirname(files)), "^\\d{8}_\\d{4}")
  ) |>
    dplyr::group_by(session) |>
    dplyr::slice_max(run_ts, n = 1, with_ties = FALSE) |>
    dplyr::ungroup()

  message("Found ", length(files), " '", pattern, "' file(s); reading the latest run for each of ",
          nrow(runs), " session(s).")
  runs
}

collate_calcium_peaks <- function(path, pattern = "_detected_peaks_calcium\\.csv$") {
  runs <- latest_run_files(path, pattern)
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
# "core" is the dataset used from 2026-11-30 on.
dataset  <- "core"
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
    into  = c("age", "location", NA),
    sep   = "_",
    extra = "drop",
    remove = FALSE
  ) |>
  mutate(
    # decimal week (w14.3 -> 14.3), same as Week/age_num in the other scripts
    age_num  = as.numeric(str_extract(age, "[0-9]+(\\.[0-9]+)?")),
    Cell     = factor(Cell),
    location = factor(location, levels = c("apex", "base"))
  )

glimpse(df)

# Recording duration from each session's session_info.csv (latest run, written together
# with the events), as in the notebook's pooled cell.
info_runs <- tryCatch(latest_run_files(data_dir, "_session_info\\.csv$"), error = function(e) NULL)
session_info <- if (is.null(info_runs)) {
  tibble::tibble(source = character(), recording_duration_s = numeric())
} else {
  info_runs$file |>
    set_names(info_runs$session) |>
    map_dfr(read_csv, show_col_types = FALSE, .id = "source") |>
    dplyr::select(source, recording_duration_s)
}
no_info <- setdiff(unique(df$source), session_info$source)
if (length(no_info) > 0) {
  stop("No session_info.csv for ", length(no_info), " session(s) -- re-run their event detection: ",
       paste(no_info, collapse = ", "))
}

# Every kept cell of every session (latest run) with its event count, from _cell_events.csv:
# a cell without any event stays in with rate 0 (the events table only lists cells with events)
cell_runs <- latest_run_files(data_dir, "_cell_events\\.csv$")
burst_stats <- cell_runs$file |>
  set_names(cell_runs$session) |>
  map_dfr(read_csv, show_col_types = FALSE, .id = "source") |>
  tidyr::separate(col = source, into = c("age", "location", NA), sep = "_", extra = "drop",
                  remove = FALSE) |>
  left_join(session_info, by = "source") |>
  mutate(
    age_num            = as.numeric(str_extract(age, "[0-9]+(\\.[0-9]+)?")),
    Cell               = factor(Cell),
    location           = factor(location, levels = c("apex", "base")),
    recording_min      = recording_duration_s / 60,
    n_events           = N_events,
    event_rate_per_min = N_events / recording_min
  )
stopifnot(!anyNA(burst_stats$recording_min))
message(nrow(burst_stats), " cells, ", sum(burst_stats$n_events == 0), " without any event (rate 0)")

glimpse(burst_stats)

metrics_burst <- c("event_rate_per_min")

# one row per cell; every cell is kept (no outlier filter)
burst_long_clean <- burst_stats |>
  transmute(source, Cell, location, age_num,
            metric = factor("event_rate_per_min", levels = metrics_burst),
            value = event_rate_per_min, n_events, recording_min)

# metrics <- c("SpksAmplitude", "FWHM_s")
metrics <- c("FWHM_s") # SpksAmplitude already calc from raw calcium traces

df_long <- df |>
  select(source, Cell, location, age_num, all_of(metrics)) |>
  pivot_longer(all_of(metrics), names_to = "metric", values_to = "value") |>
  mutate(
    metric   = factor(metric,   levels = metrics),
    location = factor(location, levels = c("apex", "base"))
  )

fwhm_metric_labels <- c(FWHM_s = "Event FWHM (s)")

# FWHM = the median of ALL of a cell's events, with no outlier filter. A Tukey 1.5x IQR
# filter on the pooled bursts (upper fence ~2.7 s) used to remove the long events here.
# But long events are spread over nearly all cells at a similar rate (not a separate,
# e.g. non-neuronal, population) and are more frequent in younger preparations, so the
# filter decided which part of the duration distribution was compared across ages.
# They are counted separately in a descriptive table instead (LongEventShare, below).
df_long_clean <- df_long |> filter(is.finite(value))

# Per-cell medians
df_cell_means_clean <- df_long_clean |>
  group_by(source, Cell, metric, age_num, location) |>
  summarise(value = median(value, na.rm = TRUE), .groups = "drop")

# ── Long-event share ─────────────────────────────────────────────────────────
# An event is "long" when its FWHM is above the LONG_Q quantile of all events of all sessions
# pooled, so the threshold comes from the duration distribution itself, not a fixed value.
# LongEventShare = the fraction of a cell's events that are long (cells with >= 1 event).
# Descriptive only since 2026-12-17 (LongEventShare_per_cell.csv), no model and no figure: cells
# have ~2 events, so the per-cell binomial GLMM was degenerate (singular, (1|obs) SD ~6 on the
# logit scale: it split cells into 'always long' and 'never long'), a model on session totals is
# singular too and then treats every event as independent, and the share largely repeats FWHM.
LONG_Q   <- 0.90
long_thr <- unname(quantile(df$FWHM_s, LONG_Q, na.rm = TRUE))
long_share <- df |>
  filter(is.finite(FWHM_s)) |>
  group_by(source, Cell, location, age_num) |>
  summarise(n_bursts = n(), n_long = sum(FWHM_s > long_thr), .groups = "drop") |>
  mutate(value = n_long / n_bursts, metric = "LongEventShare")
message(sprintf("Long event = FWHM > %.2f s (the %g%% quantile of %d events); %d cells with events",
                long_thr, 100 * LONG_Q, sum(is.finite(df$FWHM_s)), nrow(long_share)))

# ── Statistics ────────────────────────────────────────────────────────────────
# Design: location (apex/base) x age_num (continuous). Cells are nested in sessions
# (`source`), sessions in fetuses (fetus_of(): each fetus = one week, imaged at apex and
# base). age_num varies between fetuses, location within a fetus.
# The replicates are the sessions (2026-12-17): each session is one data point -- the mean of
# its cells' transformed values (FWHM), or the log of its event rate (events per cell-minute)
# -- and the model is value_bn ~ ... + (1 | fetus) on these 14 points. The per-cell models
# before ((1 | fetus/source) LMM; a Poisson GLMM with (1 | obs) for the event rate) estimated
# the fetus and session variance as 0, and then tested as if the cells were independent: the
# event-rate apex vs base p was 1e-4 there, 0.2 on the sessions.
# Model selection per metric: start from value_bn ~ age_num*location + (1|fetus)
# (Satterthwaite F-tests via lmerTest). Drop the interaction if ns, then drop
# age_num's main effect if that's ns too -- age only stays in the final model
# where it earns its place, instead of being forced in as a binary group.
# value_bn is a per-metric bestNormalize transform (log/sqrt/Box-Cox/Yeo-
# Johnson/arcsinh, picked by CV; orderNorm excluded to keep the transform
# interpretable).
#
# Two annotation types per facet (text, not brackets -- a bracket needs a
# discrete x pair, and age_num is now a continuous x-axis):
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

  lme_models <- list()
  bn_models  <- list()
  age_fit    <- list()

  result <- purrr::map_dfr(levels(data$metric), function(m) {
    d <- dplyr::filter(data, metric == m)
    d$fetus <- fetus_of(d$source, d$age_num)
    mean_age <- mean(d$age_num, na.rm = TRUE)

    # Session level (2026-12-17): the sessions are the replicates. Each session's mean of its
    # cells on the transformed scale is one data point, with fetus as random effect (apex vs base
    # within fetus, age between the 8 fetuses). Per-cell models with (1|fetus/source) fitted the
    # fetus and session variance as 0 for most metrics and then tested as if the cells were
    # independent. A session with few cells counts as much as one with many.
    if (m == "event_rate_per_min") {
      # a count (most cells 0-1 events): the session's rate = the mean of its cells' rates (one
      # recording length per session), on the log scale
      d <- d |> dplyr::group_by(source, fetus, age_num, location) |>
        dplyr::summarise(value_bn = log(mean(value)), n_cells = dplyr::n(), .groups = "drop")
      inverse_fn <- exp
      forward_fn <- NULL   # the panel gets the session rates directly
      message(m, ": log of the session rate")
    } else {
      bn <- bestNormalize::bestNormalize(d$value, allow_orderNorm = FALSE, quiet = TRUE)
      d$value_bn <- as.numeric(predict(bn))
      message(m, ": bestNormalize picked '", class(bn$chosen_transform)[1], "'")
      bn_models[[m]] <<- bn
      inverse_fn <- function(y) predict(bn, newdata = y, inverse = TRUE)
      forward_fn <- function(x) predict(bn, newdata = x)
      d <- d |> dplyr::group_by(source, fetus, age_num, location) |>
        dplyr::summarise(value_bn = mean(value_bn), n_cells = dplyr::n(), .groups = "drop")
    }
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
                          inverse = inverse_fn, forward = forward_fn)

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

  attr(result, "lme_models") <- lme_models
  attr(result, "bn_models")  <- bn_models
  attr(result, "age_fit")    <- age_fit
  result
}

stat_p0       <- run_lme_stats(droplevels(burst_long_clean))
stat_p1_fwhm  <- run_lme_stats(df_cell_means_clean)
stat_p1 <- dplyr::mutate(stat_p1_fwhm, metric = as.character(metric))
readr::write_csv(stat_p0, file.path(data_dir, "stat_p0_LME_results_FWHM_Burst.csv"))
readr::write_csv(stat_p1, file.path(data_dir, "stat_p1_LME_results_FWHM_Burst.csv"))
# stat_p2 <- run_lme_stats(df_long_clean)  # all-bursts-pooled disabled: pseudoreplication

lme_models_p1 <- attr(stat_p1_fwhm, "lme_models"); bn_models_p1 <- attr(stat_p1_fwhm, "bn_models")

# ── Residual diagnostics ─────────────────────────────────────────────────────
# Residuals-vs-fitted (variance/non-linearity) and Normal Q-Q (normality),
# for p1 (FWHM; the event rate and long-event share are GLMMs), on the
# bestNormalize-transformed scale actually used for fitting.
check_residuals <- function(models, bns, label) {
  for (m in names(models)) {
    mod            <- models[[m]]
    fitted_vals    <- fitted(mod)
    resid_vals     <- resid(mod)
    transform_name <- class(bns[[m]]$chosen_transform)[1]

    op <- par(mfrow = c(1, 2))
    plot(fitted_vals, resid_vals,
         main = paste0("Residuals vs Fitted - ", label, ": ", m, " (", transform_name, ")"),
         xlab = "Fitted", ylab = "Residuals", pch = 16, col = scales::alpha("black", 0.5))
    abline(h = 0, lty = 2, col = "red")

    qqnorm(resid_vals,
           main = paste0("Normal Q-Q - ", label, ": ", m, " (", transform_name, ")"),
           pch = 16, col = scales::alpha("black", 0.5))
    qqline(resid_vals, col = "red")
    par(op)
  }
}

check_residuals(lme_models_p1, bn_models_p1, "p1 FWHM")
# If residuals still look off (funnel shape, heavy S-curve in Q-Q), the
# transform likely isn't the whole story -- consider whether (1|fetus) is
# enough, or whether variance genuinely differs by group (nlme::lme + varIdent).

# ── Figures ──────────────────────────────────────────────────────────────────
# The shared standard for all pooled panels (fig_style.R). Main: the model's fit against age
# (fig_age_fit); supplementary (figures/supplementary): superplots, per session a half-violin of
# its cells and its median as the large marker, x = fetus ordered by age, apex left / base right.
source("X:/Boaz_CA/Suite2p_Ca_Analysis/fig_style.R")
fig_init(dataset)
as_cells <- function(d) dplyr::transmute(d, session = as.character(source), value = value)
# the event rate is a count (most cells 0-1 events): its session markers are the session rates
# (the mean over the cells), the values the model fits on the log scale
ses_mean <- function(cells) dplyr::summarise(dplyr::group_by(cells, session), value = mean(value), .groups = "drop")
ev_fig <- list(
  event_rate = list(cells = as_cells(burst_long_clean), st = stat_p0,
                    fit = attr(stat_p0, "age_fit")[["event_rate_per_min"]],
                    m = "event_rate_per_min", y = "Event rate (min\u207b\u00b9)", mean = TRUE),
  FWHM       = list(cells = as_cells(dplyr::filter(df_cell_means_clean, metric == "FWHM_s")),
                    st = dplyr::filter(stat_p1_fwhm, metric == "FWHM_s"),
                    fit = attr(stat_p1_fwhm, "age_fit")[["FWHM_s"]], m = "FWHM_s",
                    y = "Event FWHM (s)", log = TRUE)
)
fig_save_panels(lapply(ev_fig, function(f)
  fig_age_fit(f$fit, f$st, cells = f$cells, sessions = if (isTRUE(f$mean)) ses_mean(f$cells),
              y_lab = f$y, label = fig_stats_label(f$st, f$m),
              log_y = isTRUE(f$log), percent = isTRUE(f$pct))), "events")
fig_save_panels(lapply(ev_fig, function(f)
  fig_superplot(f$cells, sessions = if (isTRUE(f$mean)) ses_mean(f$cells),
                y_lab = f$y, label = fig_stats_label(f$st, f$m),
                log_y = isTRUE(f$log), percent = isTRUE(f$pct))), "events", dir = FIG$suppl_dir)

# save the per-cell event rates as .csv
filename_df_Burst <- file.path(data_dir,"event_rate_DF.csv")
write.csv(burst_long_clean,filename_df_Burst)
readr::write_csv(dplyr::select(long_share, source, Cell, location, age_num, n_bursts, n_long,
                               LongEventShare = value) |>
                   dplyr::rename(n_events = n_bursts),
                 file.path(data_dir, "LongEventShare_per_cell.csv"))

