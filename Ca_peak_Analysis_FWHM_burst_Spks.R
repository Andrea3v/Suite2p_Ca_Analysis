# age is modelled as continuous (age_num) rather than binned into w14-15/w17-19 -- more
# statistical power with only 5 source experiments, and avoids an arbitrary cutoff at the
# boundary. Fallback: Ca_peak_Analysis_FWHM_burst_Spks_age_binned.R has the original
# binned-age version.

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

collate_calcium_peaks <- function(path, pattern = "_burst_events\\.csv$") {
  runs <- latest_run_files(path, pattern)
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

# --- outlier helper (Tukey 1.5x IQR) — defined here so it's available everywhere ---
filter_iqr <- function(x, k = 1.5) {
  q   <- quantile(x, c(0.25, 0.75), na.rm = TRUE)
  iqr <- diff(q)
  x >= q[1] - k * iqr & x <= q[2] + k * iqr
}

glimpse(df)

# Recording duration from each session's session_info.csv (latest run, written together
# with the burst events), as in the notebook's pooled cell; the last burst time is only a
# fallback for sessions without it (it underestimates the duration).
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
  message("No session_info.csv for ", length(no_info), " session(s) -- using the last burst time ",
          "as recording duration: ", paste(no_info, collapse = ", "))
}

burst_stats <- df |>
  group_by(source) |>
  mutate(last_burst_s = max(BurstTime_s, na.rm = TRUE)) |>
  ungroup() |>
  left_join(session_info, by = "source") |>
  mutate(recording_duration_s = dplyr::coalesce(recording_duration_s, last_burst_s)) |>
  group_by(source, Cell, location, age_num, recording_duration_s) |>
  summarise(n_bursts = n(), .groups = "drop") |>
  mutate(burst_frequency_Hz = n_bursts / recording_duration_s)

glimpse(burst_stats)

#### plot

my_cols <- brewer.pal(8, "Dark2")[c(3, 4, 5)]

# plot 0: 

metrics_burst <- c(
  # "n_bursts", 
  "burst_frequency_Hz")

burst_long <- burst_stats |>
  select(source, Cell, location, age_num, all_of(metrics_burst)) |>
  pivot_longer(all_of(metrics_burst), names_to = "metric", values_to = "value") |>
  mutate(
    metric   = factor(metric,   levels = metrics_burst),
    location = factor(location, levels = c("apex", "base"))
  )

# Same IQR cleaner as before
burst_long_clean <- burst_long |>
  group_by(metric) |>
  filter(filter_iqr(value)) |>
  ungroup()

burst_metric_labels <- c(
  # n_bursts           = "Bursts per cell (count)",
  burst_frequency_Hz = "Burst frequency (Hz)"
)

p0 <- ggplot(burst_long_clean, aes(x = metric, y = value, fill = metric)) +
  geom_violinhalf(alpha = 0.5, trim = TRUE) +
  geom_jitter(aes(color = metric), width = 0.08, alpha = 0.7, size = 2) +
  facet_wrap(~ metric, scales = "free", nrow = 1,
             strip.position = "left",
             labeller = labeller(metric = burst_metric_labels)) +
  scale_fill_manual(values = my_cols[1], guide = "none") +
  scale_color_manual(values = my_cols[1], guide = "none") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x   = element_blank(),
        axis.ticks.x  = element_blank(),
        strip.placement  = "outside",
        strip.background = element_blank(),
        strip.text = element_text(face = "bold", angle = 90),
        plot.subtitle = element_text(size = 8, face = "plain"),
        plot.title     = element_text(size = 8, face = "bold")) +
  labs(title = "Burst activity per cell",
       subtitle = paste0("n = ", nrow(burst_stats),
                         " cells across ", dplyr::n_distinct(burst_stats$source),
                         " recordings"),
       x = NULL, y = NULL)

# metrics <- c("SpksAmplitude", "FWHM_s")
metrics <- c("FWHM_s") # SpksAmplitude already calc from raw calcium traces

df_long <- df |>
  select(source, Cell, location, age_num, all_of(metrics)) |>
  pivot_longer(all_of(metrics), names_to = "metric", values_to = "value") |>
  mutate(
    metric   = factor(metric,   levels = metrics),
    location = factor(location, levels = c("apex", "base"))
  )

fwhm_metric_labels <- c(FWHM_s = "Burst FWHM (s)")

# Clean raw bursts, per metric
df_long_clean <- df_long |>
  group_by(metric) |>
  filter(filter_iqr(value)) |>
  ungroup()

# How many got dropped?
df_long |>
  count(metric, name = "before") |>
  left_join(count(df_long_clean, metric, name = "after"), by = "metric") |>
  mutate(removed = before - after,
         pct_removed = round(100 * removed / before, 1)) |>
  print()

# Per-cell medians from cleaned data
df_cell_means_clean <- df_long_clean |>
  group_by(source, Cell, metric, age_num, location) |>
  summarise(value = median(value, na.rm = TRUE), .groups = "drop")

# ── Statistics ────────────────────────────────────────────────────────────────
# Design: location (apex/base, within-source) x age_num (continuous), source
# experiments with unevenly distributed cell counts (same design as the
# FWHM_height script). age_num is fixed per source (between-source predictor);
# location varies within a source (within-source). A random intercept for
# `source` keeps a high-cell-count experiment from dominating the fixed-effect
# estimate.
# Model selection per metric: start from value_bn ~ age_num*location + (1|source)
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

  result <- purrr::map_dfr(levels(data$metric), function(m) {
    d <- dplyr::filter(data, metric == m)
    mean_age <- mean(d$age_num, na.rm = TRUE)

    bn <- bestNormalize::bestNormalize(d$value, allow_orderNorm = FALSE, quiet = TRUE)
    d$value_bn <- as.numeric(predict(bn))
    message(m, ": bestNormalize picked '", class(bn$chosen_transform)[1], "'")
    bn_models[[m]] <<- bn

    mod_full   <- lmerTest::lmer(value_bn ~ age_num * location + (1 | source), data = d)
    p_interact <- anova(mod_full)["age_num:location", "Pr(>F)"]

    if (p_interact >= 0.05) {
      mod_main <- lmerTest::lmer(value_bn ~ age_num + location + (1 | source), data = d)
      p_age    <- anova(mod_main)["age_num", "Pr(>F)"]

      if (p_age >= 0.05) {
        mod        <- lmerTest::lmer(value_bn ~ location + (1 | source), data = d)
        age_status <- "dropped"
        message(m, ": age_num dropped (interaction p=", round(p_interact, 3),
                ", main effect p=", round(p_age, 3), ") -> value_bn ~ location + (1|source)")
      } else {
        mod        <- mod_main
        age_status <- "main_effect"
        message(m, ": age_num:location dropped (p=", round(p_interact, 3),
                ") -> value_bn ~ age_num + location + (1|source)")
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

    dplyr::bind_rows(age_rows, loc_row)
  })

  attr(result, "lme_models") <- lme_models
  attr(result, "bn_models")  <- bn_models
  result
}

stat_p0 <- run_lme_stats(burst_long_clean)
stat_p1 <- run_lme_stats(df_cell_means_clean)
readr::write_csv(stat_p0, file.path(data_dir, "stat_p0_LME_results_FWHM_Burst.csv"))
readr::write_csv(stat_p1, file.path(data_dir, "stat_p1_LME_results_FWHM_Burst.csv"))
# stat_p2 <- run_lme_stats(df_long_clean)  # all-bursts-pooled disabled: pseudoreplication

lme_models_p0 <- attr(stat_p0, "lme_models"); bn_models_p0 <- attr(stat_p0, "bn_models")
lme_models_p1 <- attr(stat_p1, "lme_models"); bn_models_p1 <- attr(stat_p1, "bn_models")

# ── Residual diagnostics ─────────────────────────────────────────────────────
# Residuals-vs-fitted (variance/non-linearity) and Normal Q-Q (normality),
# per metric, for both p0 (burst frequency) and p1 (FWHM), on the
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

check_residuals(lme_models_p0, bn_models_p0, "p0 burst_frequency")
check_residuals(lme_models_p1, bn_models_p1, "p1 FWHM")
# If residuals still look off (funnel shape, heavy S-curve in Q-Q), the
# transform likely isn't the whole story -- consider whether (1|source) is
# enough, or whether variance genuinely differs by group (nlme::lme + varIdent).

# ── shared theme ─────────────────────────────────────────────────────────────
plot_theme <- theme_minimal(base_size = 12) +
  theme(strip.placement     = "outside",
        strip.background    = element_blank(),
        strip.text          = element_text(face = "bold", angle = 90),
        legend.position     = "bottom",
        plot.subtitle       = element_text(size = 8, face = "plain"),
        plot.title          = element_text(size = 8, face = "bold"),
        panel.grid          = element_blank(),
        axis.line.y         = element_line(colour = "grey30", linewidth = 0.4),
        axis.ticks.y        = element_line(colour = "grey30", linewidth = 0.4),
        axis.ticks.length.y = unit(3, "pt"))

# age_num is continuous, so there's no discrete x pair left for a
# stat_pvalue_manual bracket -- the age-slope / location-contrast stats are
# rendered as per-facet text instead (see FWHM_height.R for the same
# adaptation). Shared across p0 and p1 since both need the same annotation
# table built from their own stats/data.
build_ann_tbl <- function(stat_tbl, data) {
  ann_tbl <- stat_tbl |>
    dplyr::mutate(label_part = dplyr::case_when(
      comparison_type == "age_slope" & p.signif == "dropped" ~
        "age: dropped (ns)",
      comparison_type == "age_slope" ~
        sprintf("%s: β=%.2g, p=%.3g %s", term, estimate, p.value, p.signif),
      comparison_type == "location_contrast" ~
        sprintf("apex vs base: p=%.3g %s", p.value, p.signif)
    )) |>
    dplyr::group_by(metric) |>
    dplyr::summarise(label = paste(label_part, collapse = "\n"), .groups = "drop")

  ann_pos <- data |>
    dplyr::group_by(metric) |>
    dplyr::summarise(x = min(age_num, na.rm = TRUE),
                      y = max(value, na.rm = TRUE), .groups = "drop")

  dplyr::left_join(ann_tbl, ann_pos, by = "metric")
}

# ---- p0: burst frequency per cell vs age ----
ann_p0 <- build_ann_tbl(stat_p0, burst_long_clean)

p0 <- ggplot(burst_long_clean,
             aes(x = age_num, y = value, colour = location, fill = location)) +
  geom_point(alpha = 0.5, size = 1.6,
             position = position_jitter(width = 0.15, height = 0)) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, alpha = 0.15, linewidth = 0.8) +
  geom_text(data = ann_p0, aes(x = x, y = y, label = label),
            inherit.aes = FALSE, hjust = 0, vjust = 1, size = 2.8, lineheight = 0.95) +
  scale_colour_manual(values = loc_pal, name = "Location") +
  scale_fill_manual(values  = loc_pal, name = "Location") +
  facet_wrap(~ metric, scales = "free", nrow = 1,
             strip.position = "left",
             labeller = labeller(metric = burst_metric_labels)) +
  plot_theme +
  labs(title    = "Burst frequency per cell vs age",
       subtitle = stringr::str_wrap("LME (value ~ age_num*location + (1|source), simplified when ns), emmeans/emtrends BH-corrected", 60),
       x = "Age (weeks)", y = NULL)

# ---- p1: per-cell medians (FWHM) vs age ----
ann_p1 <- build_ann_tbl(stat_p1, df_cell_means_clean)

p1 <- ggplot(df_cell_means_clean,
             aes(x = age_num, y = value, colour = location, fill = location)) +
  geom_point(alpha = 0.5, size = 1.6,
             position = position_jitter(width = 0.15, height = 0)) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, alpha = 0.15, linewidth = 0.8) +
  geom_text(data = ann_p1, aes(x = x, y = y, label = label),
            inherit.aes = FALSE, hjust = 0, vjust = 1, size = 2.8, lineheight = 0.95) +
  scale_colour_manual(values = loc_pal, name = "Location") +
  scale_fill_manual(values  = loc_pal, name = "Location") +
  facet_wrap(~ metric, scales = "free", nrow = 1,
             strip.position = "left",
             labeller = labeller(metric = fwhm_metric_labels)) +
  plot_theme +
  labs(title    = "Per-cell medians (FWHM) vs age",
       subtitle = stringr::str_wrap("LME (value ~ age_num*location + (1|source), simplified when ns), emmeans/emtrends BH-corrected", 60),
       x = "Age (weeks)", y = NULL)

# ---- p2: all bursts pooled (FWHM) ----
# Disabled for now -- pseudoreplicated at the burst level, same call as the
# FWHM_height script's df_long_clean panel. Revisit with a
# (1 | source/Cell) nested model if this panel is needed later.

# p2 <- ggplot(df_long_clean,
#              aes(x = location, y = value, fill = age_group)) +
#   geom_violin(position = position_dodge(dodge_w),
#               alpha = 0.4, trim = TRUE, linewidth = 0.5) +
#   geom_boxplot(width = 0.12, position = position_dodge(dodge_w),
#                outlier.shape = NA, linewidth = 0.4, colour = "grey25") +
#   stat_pvalue_manual(stat_p2, label = "p.adj.signif",
#                      tip.length = 0.01, hide.ns = TRUE,
#                      size = 3.5, bracket.size = 0.4) +
#   scale_fill_manual(values = age_pal, name = "Age group") +
#   facet_wrap(~ metric, scales = "free", nrow = 1,
#              strip.position = "left",
#              labeller = labeller(metric = fwhm_metric_labels)) +
#   plot_theme +
#   labs(title    = "All bursts pooled (FWHM)",
#        subtitle = "\u26a0 n = individual bursts \u2014 brackets exploratory (pseudoreplication)",
#        x = NULL, y = NULL)

# Combined view -- just p0 | p1 while p2 is disabled
p3 <- (p0 | p1) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
p3
file_name_comb <- file.path(data_dir, "Burst_freq_FWHM")
ggsave(paste(file_name_comb, ".png"), p3, width = 10, height = 6, dpi = 300)
ggsave(paste(file_name_comb, ".svg"), p3, width =  8, height = 4)

# save burst_long_clean as .csv
filename_df_Burst <- file.path(data_dir,"FWHM_burst_Spks_DF.csv")
write.csv(burst_long_clean,filename_df_Burst)

