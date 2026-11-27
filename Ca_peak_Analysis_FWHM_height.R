## this is based on peaks detected on deltaFoverF (dFF, lowpass filtered) calcium traces -> report amplitude/prominence
# FWHM is extracted from '[]_burst_events.csv' where the FWHM is calc on the burst peaks but reports the amplitude
# from dFF, ignore FWHM reported here...
#
# age is modelled as continuous (age_num) rather than binned into w14-15/w17-19 -- more
# statistical power with only 5 source experiments, and avoids an arbitrary cutoff at the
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
#               make_matched_dataset.py, so ages are compared at the same resolution
dataset  <- "native"
data_dir <- c(native  = r"(X:\Boaz_CA\Data_new2)",
              matched = r"(X:\Boaz_CA\Data_matched)")[[dataset]]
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

# remove outlies for better visualization 

# --- outlier helper (Tukey 1.5x IQR) ---
filter_iqr <- function(x, k = 1.5) {
  q   <- quantile(x, c(0.25, 0.75), na.rm = TRUE)
  iqr <- diff(q)
  x >= q[1] - k * iqr & x <= q[2] + k * iqr
}

# Clean raw peaks, per metric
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
# Design: location (apex/base, within-source) x age_num (continuous), n = 5
# source experiments.
#   - age_num is FIXED per source (one subject = one age) -> between-source predictor
#   - location varies WITHIN a source (1-2 locations/source) -> within-source factor
#   - cells per source range ~10 to 50+, so naive per-cell tests over-weight
#     high-cell-count sources. Random intercept for `source` fixes this: each
#     experiment contributes ~one effective unit regardless of its cell count.
# Model selection per metric: start from value_bn ~ age_num*location + (1|source)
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
# look at whether (1|source) is enough, or whether variance genuinely differs
# by age_num/location (would need e.g. nlme::lme with a varIdent structure).

# ── shared theme ─────────────────────────────────────────────────────────────
plot_theme <- theme_minimal(base_size = 12) +
  theme(strip.placement   = "outside",
        strip.background  = element_blank(),
        strip.text        = element_text(face = "bold", angle = 90),
        legend.position   = "bottom",
        plot.subtitle     = element_text(size = 8, face = "plain"),
        plot.title        = element_text(size = 8, face = "bold"),
        panel.grid        = element_blank(),
        axis.line.y       = element_line(colour = "grey30", linewidth = 0.4),
        axis.ticks.y      = element_line(colour = "grey30", linewidth = 0.4),
        axis.ticks.length.y = unit(3, "pt"))

# ---- Plot 1: per-cell medians vs age  (x = age_num, colour = location) ----
# age_num is continuous now, so there's no discrete x pair left to hang a
# stat_pvalue_manual bracket off of. The age-slope / location-contrast stats
# from stat_p1 are instead rendered as per-facet text, positioned at each
# metric's own top-left corner (facet scales are free, so this is computed
# from the data rather than hardcoded).

ann_tbl <- stat_p1 |>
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

ann_pos <- df_cell_means_clean |>
  dplyr::group_by(metric) |>
  dplyr::summarise(x = min(age_num, na.rm = TRUE),
                    y = max(value, na.rm = TRUE), .groups = "drop")

ann_tbl <- dplyr::left_join(ann_tbl, ann_pos, by = "metric")

p1 <- ggplot(df_cell_means_clean,
             aes(x = age_num, y = value, colour = location, fill = location)) +
  geom_point(alpha = 0.5, size = 1.6,
             position = position_jitter(width = 0.15, height = 0)) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, alpha = 0.15, linewidth = 0.8) +
  geom_text(data = ann_tbl, aes(x = x, y = y, label = label),
            inherit.aes = FALSE, hjust = 0, vjust = 1, size = 2.8, lineheight = 0.95) +
  scale_colour_manual(values = loc_pal, name = "Location") +
  scale_fill_manual(values  = loc_pal, name = "Location") +
  facet_wrap(~ metric, scales = "free", nrow = 1,
             strip.position = "left",
             labeller = labeller(metric = metric_labels)) +
  plot_theme +
  labs(title    = "Per-cell medians vs age",
       subtitle = "LME (value ~ age_num*location + (1|source), simplified when ns), emmeans/emtrends BH-corrected",
       x = "Age (weeks)", y = NULL)

# ---- Plot 2: every peak pooled ----
# Disabled for now -- pseudoreplicated at the peak level; revisit with a
# (1 | source/Cell) nested model if this panel is needed later.

# Combined view -- just p1 while Plot 2 is disabled
# p3 <- p1 / p2
p1
file_name_comb <- file.path(data_dir, "_PeakAmpl")
ggsave(paste(file_name_comb,".png"), p1, width = 8, height = 4, dpi = 300)
ggsave(paste(file_name_comb, ".svg"), p1, width =  8, height = 4)
# Save if desired
# ggsave("violins_cell_means.png", p1, width = 9, height = 4, dpi = 300)
# ggsave("violins_all_peaks.png",  p2, width = 9, height = 4, dpi = 300)

# save burst_long_clean as .csv
filename_df_amplitude <- file.path(data_dir,"amplitude_DF.csv")
write.csv(df_cell_means_clean,filename_df_amplitude)
