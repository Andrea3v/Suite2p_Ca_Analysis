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
library(bestNormalize) # per-metric normalizing transform for PopSyncIndex only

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
#               make_matched_dataset.py, so ages are compared at the same resolution
dataset  <- "native"
data_dir <- c(native  = r"(X:\Boaz_CA\Data_new2)",
              matched = r"(X:\Boaz_CA\Data_matched)")[[dataset]]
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
# notebook's Spatial Coupling cell), so they don't depend on the field-of-view size
sync_metric_levels <- c("MedianPearsonR", "PopSyncIndex_GolombRinzel",
                        "MedianPearsonR_local", "PopSyncIndex_local")

sync_means <- df_sync |>
  dplyr::filter(Metric %in% sync_metric_levels) |>
  group_by(source, Metric, location, age_num) |>
  summarise(value = mean(Value, na.rm = TRUE), .groups = "drop") |>
  rename(metric = Metric) |>
  mutate(metric = factor(metric, levels = sync_metric_levels))

sync_labels <- c(
  MedianPearsonR            = "Median Pearson R",
  PopSyncIndex_GolombRinzel = "Pop. sync index (Golomb–Rinzel)",
  MedianPearsonR_local      = "Median Pearson R (fixed radius)",
  PopSyncIndex_local        = "Pop. sync index (fixed radius)"
)

# --- plot experiment averages ---

my_cols <- brewer.pal(8, "Dark2")[c(1, 4, 5)]

# ── Statistics ────────────────────────────────────────────────────────────────
# Design differs from the FWHM/burst scripts: sync_means is ALREADY one row
# per (source, location, metric) -- there's no cell-level data here, so the
# uneven-cell-count pseudoreplication problem doesn't apply.
#
# (1 | source) was tried first (location assumed within-subject, same logic as
# the other scripts) but lme4 refused to fit it -- "number of levels of each
# grouping factor must be < number of observations" means every source
# contributes exactly ONE row for these two metrics, i.e. location does NOT
# actually vary within source in this data (unlike the cell-level scripts).
# With zero within-source replication there's no hierarchy left to model, so
# this fits a plain fixed-effects lm(value_bn ~ age_num * location) instead --
# a straightforward between-groups design for this dataset as it stands.
#
# Model selection per metric: same "drop if ns" logic as the other scripts --
# start from age_num*location, drop the interaction if ns, then drop age_num's
# main effect if that's ns too. base R's anova() on an lm gives sequential
# (Type I) sums of squares, which would make an early term's p-value depend on
# formula order -- drop1(mod, test = "F") is used instead, which tests each
# term's marginal contribution (matching what lmerTest::anova()'s Type III
# Satterthwaite tests do for the mixed-model scripts).
#
# Transform: MedianPearsonR is a bounded correlation coefficient -> Fisher z
# (atanh), the standard move for correlations, not a generic bestNormalize
# transform. PopSyncIndex_GolombRinzel goes through bestNormalize as in the
# other scripts, but wrapped in tryCatch since its CV-based selection can be
# unstable with only ~12 points; falls back to raw (untransformed) on error.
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

  result <- purrr::map_dfr(levels(data$metric), function(m) {
    tryCatch({
      d <- dplyr::filter(data, metric == m)
      mean_age <- mean(d$age_num, na.rm = TRUE)

      # -- transform --
      if (m %in% c("MedianPearsonR", "MedianPearsonR_local")) {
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

      mod_full   <- lm(value_bn ~ age_num * location, data = d)
      p_interact <- drop1(mod_full, test = "F")["age_num:location", "Pr(>F)"]

      if (p_interact >= 0.05) {
        mod_main <- lm(value_bn ~ age_num + location, data = d)
        p_age    <- drop1(mod_main, test = "F")["age_num", "Pr(>F)"]

        if (p_age >= 0.05) {
          mod        <- lm(value_bn ~ location, data = d)
          age_status <- "dropped"
          message(m, ": age_num dropped (interaction p=", round(p_interact, 3),
                  ", main effect p=", round(p_age, 3), ") -> value_bn ~ location")
        } else {
          mod        <- mod_main
          age_status <- "main_effect"
          message(m, ": age_num:location dropped (p=", round(p_interact, 3),
                  ") -> value_bn ~ age_num + location")
        }
      } else {
        mod        <- mod_full
        age_status <- "interaction"
        message(m, ": age_num:location kept (p=", round(p_interact, 3), ")")
      }
      lme_models[[m]] <<- mod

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
      # lm has a single residual df (not per-coefficient like Satterthwaite).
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
          df              = df.residual(mod),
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

      dplyr::bind_rows(age_rows, loc_row)
    }, error = function(e) {
      message(m, ": LME stats skipped -- ", conditionMessage(e))
      tibble::tibble()
    })
  })

  attr(result, "lme_models")     <- lme_models
  attr(result, "transform_used") <- transform_used
  result
}

stat_p4 <- run_lme_stats(sync_means)
lme_models_p4    <- attr(stat_p4, "lme_models")
transform_used_p4 <- attr(stat_p4, "transform_used")

readr::write_csv(stat_p4, file.path(data_dir, "stat_p4_LME_results.csv"))

# ── Residual diagnostics ─────────────────────────────────────────────────────
# Residuals-vs-fitted and Normal Q-Q, per metric, on the scale actually used
# for fitting (Fisher z for MedianPearsonR, bestNormalize-or-raw for
# PopSyncIndex). With ~5 sources these will be noisy at best -- treat as a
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

plot_theme <- theme_minimal(base_size = 12) +
  theme(strip.placement     = "outside",
        strip.background    = element_blank(),
        strip.text          = element_text(face = "bold", angle = 90),
        legend.position     = "bottom",
        plot.subtitle       = element_text(size = 8, face = "plain"),
        plot.title          = element_text(size = 11),
        panel.grid          = element_blank(),
        axis.line.y         = element_line(colour = "grey30", linewidth = 0.4),
        axis.ticks.y        = element_line(colour = "grey30", linewidth = 0.4),
        axis.ticks.length.y = unit(3, "pt"))

# age_num is continuous, so there's no discrete x pair left for a
# stat_pvalue_manual bracket -- the age-slope / location-contrast stats from
# stat_p4 are rendered as per-facet text instead (see FWHM_height.R for the
# same adaptation).
ann_tbl <- stat_p4 |>
  dplyr::mutate(label_part = dplyr::case_when(
    comparison_type == "age_slope" & p.signif == "dropped" ~
      "age: dropped (ns)",
    comparison_type == "age_slope" ~
      sprintf("%s: \u03b2=%.2g, p=%.3g %s", term, estimate, p.value, p.signif),
    comparison_type == "location_contrast" ~
      sprintf("apex vs base: p=%.3g %s", p.value, p.signif)
  )) |>
  dplyr::group_by(metric) |>
  dplyr::summarise(label = paste(label_part, collapse = "\n"), .groups = "drop")

ann_pos <- sync_means |>
  dplyr::group_by(metric) |>
  dplyr::summarise(x = min(age_num, na.rm = TRUE),
                    y = max(value, na.rm = TRUE), .groups = "drop")

ann_tbl <- dplyr::left_join(ann_tbl, ann_pos, by = "metric")

p4 <- ggplot(sync_means, aes(x = age_num, y = value, colour = location, fill = location)) +
  geom_point(alpha = 0.7, size = 2.5,
             position = position_jitter(width = 0.15, height = 0)) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, alpha = 0.15, linewidth = 0.8) +
  geom_text(data = ann_tbl, aes(x = x, y = y, label = label),
            inherit.aes = FALSE, hjust = 0, vjust = 1, size = 2.8, lineheight = 0.95) +
  scale_colour_manual(values = loc_pal, name = "Location") +
  scale_fill_manual(values  = loc_pal, name = "Location") +
  facet_wrap(~ metric, scales = "free", nrow = 1,
             strip.position = "left",
             labeller = labeller(metric = sync_labels)) +
  plot_theme +
  labs(title    = "Synchrony metrics (per-experiment means) vs age",
       subtitle = paste0("lm (value ~ age_num*location, simplified when ns), emmeans/emtrends BH-corrected | \u26a0 n = ",
                         dplyr::n_distinct(sync_means$source),
                         " recordings \u2014 interpret with caution"),
       x = "Age (weeks)", y = NULL)

p4

# save as png
# width scales with panel count (4 metrics -- keep ~4in/panel)
file_name_comb <- file.path(data_dir, "Sync_Metrics")
ggsave(paste0(file_name_comb, ".png"), p4, width = 16, height = 4, dpi = 300)
ggsave(paste0(file_name_comb, ".svg"), p4, width = 16, height = 4)
