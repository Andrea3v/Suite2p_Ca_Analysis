## this is based on peaks detected on deltaFoverF (dFF, lowpass filtered) calcium traces -> report amplitude/prominence
# FWHM is extracted from '[]_burst_events.csv' where the FWHM is calc on the burst peaks but reports the amplitude
# from dFF, ignore FWHM reported here...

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
library(rstatix)   # add_xy_position (kept for plotting helpers)
library(ggpubr)    # stat_pvalue_manual
library(lme4)
library(lmerTest)  # Satterthwaite df on lmer summary/anova + emmeans contrasts
library(emmeans)   # pairwise contrasts from the mixed model
library(bestNormalize)  # per-metric normalizing transform, chosen by CV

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
  
  message("Found ", length(files), " file(s). Reading...")
  
  files |>
    set_names(\(f) sub("_?detected_peaks_calcium\\.csv$", "", basename(f))) |>
    map_dfr(read_csv, show_col_types = FALSE, .id = "source")
}

# --- load all data ---
data_dir <- r"(X:\Boaz_CA\Data)"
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
    age_num   = as.numeric(str_extract(age, "[0-9]+")),   # extracts 14, 15, 18, 19
    age_group = case_when(
      age_num <= 16 ~ "w14-15",
      age_num >= 17 ~ "w17-19",
      .default = NA_character_
    ),
    Cell = factor(Cell),
  )

glimpse(df)

#### plot

# metrics <- c("PeakHeight", "Prominence", "FWHM_s")
metrics <- c("PeakHeight", "Prominence")
df_long <- df |>
  select(source, Cell, age, location, age_group, all_of(metrics)) |>
  pivot_longer(all_of(metrics), names_to = "metric", values_to = "value") |>
  mutate(
    metric    = factor(metric,    levels = metrics),
    location  = factor(location,  levels = c("apex", "base")),
    age_group = factor(age_group, levels = c("w14-15", "w17-19"))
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
  group_by(source, Cell, metric, age_group, location) |>
  summarise(value = median(value, na.rm = TRUE), .groups = "drop")

# ── Statistics (Task 2) ───────────────────────────────────────────────────────
# Design: 2×2 location × age_group, n = 5 source experiments
#   - age_group is FIXED per source (one subject = one age) -> between-source factor
#   - location (apex/base) varies WITHIN a source (1-2 locations/source) -> within-source
#   - cells per source range ~10 to 50+, so naive per-cell tests over-weight
#     high-cell-count sources. Random intercept for `source` fixes this: each
#     experiment contributes ~one effective unit regardless of its cell count.
# Model: lmer(value ~ age_group * location + (1 | source)), lmerTest for
#        Satterthwaite df (important with only 5 clusters), emmeans for
#        pairwise contrasts, BH-adjusted.
#
# Two bracket sets per facet:
#   A) within-x  — age_group effect AT each location   (short dodge-level bracket)
#   B) across-x  — location effect WITHIN each age_group (bracket spanning x-axis)
# Computed per metric so y-positions respect each facet's free y-scale.

dodge_w <- 0.8
age_pal <- c("w14-15" = "#66C2A5", "w17-19" = "#FC8D62")  # Set2 col 1 & 2

lme_models <- list()  # stashed here per metric, used for residual diagnostics below
bn_models  <- list()  # bestNormalize objects per metric, for back-transform / reporting

run_lme_stats <- function(data, dodge = 0.8) {

  # Bracket coordinates are computed by hand below rather than via
  # rstatix::add_xy_position(), which expects internal attributes that only
  # rstatix's own test functions (wilcox_test, t_test, ...) attach -- it
  # breaks on externally-built test tibbles like the ones emmeans gives us.
  # This is deliberately specific to this 2 (location) x 2 (age_group) design;
  # if a location or age_group level is ever added, this section needs updating.
  loc_levels <- levels(data$location)
  age_levels <- levels(data$age_group)
  loc_x      <- setNames(seq_along(loc_levels), loc_levels)
  age_offset <- setNames(dodge * ((seq_along(age_levels) - 0.5) / length(age_levels) - 0.5),
                         age_levels)

  purrr::map_dfr(levels(data$metric), function(m) {
    d <- dplyr::filter(data, metric == m)
    loc_max_vec <- c(tapply(d$value, d$location, max, na.rm = TRUE))  # c() drops tapply's array/dim attrs
    # A location can end up with zero rows for a given metric after IQR
    # filtering (small n, uneven location coverage per source) -- tapply's
    # max on an empty group returns -Inf, which then poisons y.position as
    # non-finite and gets silently dropped by ggplot's stat_bracket(). Fall
    # back to the metric's overall max so the bracket still renders sensibly.
    if (any(!is.finite(loc_max_vec))) {
      empty_locs <- names(loc_max_vec)[!is.finite(loc_max_vec)]
      message(m, ": no data for location(s) [", paste(empty_locs, collapse = ", "),
              "] -- using overall metric max for its bracket position")
      loc_max_vec[!is.finite(loc_max_vec)] <- max(d$value, na.rm = TRUE)
    }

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

    mod <- lmerTest::lmer(value_bn ~ age_group * location + (1 | source), data = d)
    lme_models[[m]] <<- mod

    sig_stars <- function(p) {
      dplyr::case_when(
        p < 0.001 ~ "***",
        p < 0.01  ~ "**",
        p < 0.05  ~ "*",
        TRUE      ~ "ns"
      )
    }

    # A) within each location: w14-15 vs w17-19 (short dodge-level bracket)
    emm_A <- emmeans::emmeans(mod, pairwise ~ age_group | location, adjust = "BH")
    st_A <- as.data.frame(emm_A$contrasts) |>
      tidyr::separate(contrast, into = c("group1", "group2"), sep = " - ") |>
      dplyr::mutate(group1 = gsub("[()]", "", group1),   # emmeans wraps levels containing "-"
                    group2 = gsub("[()]", "", group2)) |>  # (e.g. "w14-15") in parens to avoid ambiguity
      dplyr::rename(p.adj = p.value) |>
      dplyr::mutate(
        p.adj.signif    = sig_stars(p.adj),
        metric          = factor(m, levels = levels(data$metric)),
        comparison_type = "within_x",
        xmin       = loc_x[as.character(location)] + age_offset[group1],
        xmax       = loc_x[as.character(location)] + age_offset[group2],
        y.position = loc_max_vec[as.character(location)] * 1.05
      )

    # B) within each age_group: apex vs base (bracket spanning the x-axis)
    emm_B <- emmeans::emmeans(mod, pairwise ~ location | age_group, adjust = "BH")
    st_B_raw <- as.data.frame(emm_B$contrasts) |>
      tidyr::separate(contrast, into = c("group1", "group2"), sep = " - ") |>
      dplyr::mutate(group1 = gsub("[()]", "", group1),
                    group2 = gsub("[()]", "", group2)) |>
      dplyr::rename(p.adj = p.value) |>
      dplyr::mutate(
        p.adj.signif    = sig_stars(p.adj),
        metric          = factor(m, levels = levels(data$metric)),
        comparison_type = "across_x",
        xmin = loc_x[group1] + age_offset[as.character(age_group)],
        xmax = loc_x[group2] + age_offset[as.character(age_group)]
      )

    # stack B above A so brackets don't overlap
    y_ceil <- max(st_A$y.position, na.rm = TRUE)
    y_step <- 0.10 * diff(range(d$value, na.rm = TRUE))
    st_B   <- st_B_raw |>
      dplyr::arrange(age_group) |>
      dplyr::mutate(y.position = y_ceil + dplyr::row_number() * y_step)

    dplyr::bind_rows(st_A, st_B)
  })
}

stat_p1 <- run_lme_stats(df_cell_means_clean, dodge = dodge_w)
# stat_p2 <- run_lme_stats(df_long_clean, dodge = dodge_w)  # all-peaks-pooled disabled for now

# Save the stats table (one row per pairwise contrast per metric)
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
# by age_group/location (would need e.g. nlme::lme with a varIdent structure).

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

# ---- Plot 1: per-cell medians  (x = location, fill = age_group) ----

p1 <- ggplot(df_cell_means_clean,
             aes(x = location, y = value, fill = age_group)) +
  geom_violin(aes(colour = age_group),
              position  = position_dodge(dodge_w),
              alpha = 0.4, trim = TRUE, linewidth = 0.5) +
  geom_boxplot(width = 0.12, position = position_dodge(dodge_w),
               outlier.shape = NA, linewidth = 0.4, colour = "grey25") +
  stat_pvalue_manual(stat_p1, label = "p.adj.signif",
                     tip.length = 0.01, hide.ns = TRUE,
                     size = 3.5, bracket.size = 0.4) +
  scale_fill_manual(values  = age_pal, name = "Age group") +
  scale_colour_manual(values = age_pal, name = "Age group") +
  facet_wrap(~ metric, scales = "free", nrow = 1,
             strip.position = "left",
             labeller = labeller(metric = metric_labels)) +
  plot_theme +
  labs(title    = "Per-cell medians",
       subtitle = "LME (value ~ age_group*location + (1|source)), emmeans BH-corrected | *p<0.05  **p<0.01  ***p<0.001",
       x = NULL, y = NULL)

# ---- Plot 2: every peak pooled  (x = location, fill = age_group) ----
# Disabled for now -- pseudoreplicated at the peak level; revisit with a
# (1 | source/Cell) nested model if this panel is needed later.

# p2 <- ggplot(df_long_clean,
#              aes(x = location, y = value, fill = age_group)) +
#   geom_violin(position  = position_dodge(dodge_w),
#               alpha = 0.4, trim = TRUE, linewidth = 0.5) +
#   geom_boxplot(width = 0.12, position = position_dodge(dodge_w),
#                outlier.shape = NA, linewidth = 0.4, colour = "grey25") +
#   stat_pvalue_manual(stat_p2, label = "p.adj.signif",
#                      tip.length = 0.01, hide.ns = TRUE,
#                      size = 3.5, bracket.size = 0.4) +
#   scale_fill_manual(values = age_pal, name = "Age group") +
#   facet_wrap(~ metric, scales = "free", nrow = 1,
#              strip.position = "left",
#              labeller = labeller(metric = metric_labels)) +
#   plot_theme +
#   labs(title    = "All peaks pooled",
#        subtitle = "\u26a0 n = individual peaks \u2014 brackets exploratory (pseudoreplication)",
#        x = NULL, y = NULL)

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
