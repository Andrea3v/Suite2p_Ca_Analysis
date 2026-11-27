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
library(rstatix)   # add_xy_position kept only for plotting helpers now
library(ggpubr)
library(lme4)
library(lmerTest)      # Satterthwaite df on lmer summary/anova + emmeans contrasts
library(emmeans)       # pairwise contrasts from the mixed model
library(bestNormalize) # per-metric normalizing transform, chosen by CV


collate_calcium_peaks <- function(path, pattern = "_burst_events\\.csv$") {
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
    set_names(\(f) sub("_?burst_events\\.csv$", "", basename(f))) |>
    map_dfr(read_csv, show_col_types = FALSE, .id = "source")
}

# --- load all data ---
data_dir <- r"(X:\Boaz_CA\Data)"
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
    age_num   = as.numeric(str_extract(age, "[0-9]+")),
    age_group = case_when(
      age_num <= 16 ~ "w14-15",
      age_num >= 17 ~ "w17-19",
      .default = NA_character_
    ),
    Cell = factor(Cell),
    location  = factor(location,  levels = c("apex", "base")),
    age_group = factor(age_group, levels = c("w14-15", "w17-19"))
  )

# --- outlier helper (Tukey 1.5x IQR) — defined here so it's available everywhere ---
filter_iqr <- function(x, k = 1.5) {
  q   <- quantile(x, c(0.25, 0.75), na.rm = TRUE)
  iqr <- diff(q)
  x >= q[1] - k * iqr & x <= q[2] + k * iqr
}

glimpse(df)

burst_stats <- df |>
  group_by(source) |>
  mutate(recording_duration_s = max(BurstTime_s, na.rm = TRUE)) |>
  group_by(source, Cell, location, age_group, recording_duration_s) |>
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
  select(source, Cell, location, age_group, all_of(metrics_burst)) |>
  pivot_longer(all_of(metrics_burst), names_to = "metric", values_to = "value") |>
  mutate(
    metric    = factor(metric,    levels = metrics_burst),
    location  = factor(location,  levels = c("apex", "base")),
    age_group = factor(age_group, levels = c("w14-15", "w17-19"))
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
  select(source, Cell, location, age_group, all_of(metrics)) |>
  pivot_longer(all_of(metrics), names_to = "metric", values_to = "value") |>
  mutate(
    metric    = factor(metric,    levels = metrics),
    location  = factor(location,  levels = c("apex", "base")),
    age_group = factor(age_group, levels = c("w14-15", "w17-19"))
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
  group_by(source, Cell, metric, age_group, location) |>
  summarise(value = median(value, na.rm = TRUE), .groups = "drop")

# ── Statistics ────────────────────────────────────────────────────────────────
# Design: 2x2 location x age_group, source experiments with unevenly
# distributed cell counts (same design as the FWHM_height script).
# age_group is fixed per source (between-source factor); location varies
# within a source (within-source). A random intercept for `source` keeps a
# high-cell-count experiment from dominating the fixed-effect estimate.
# Model: lmer(value_bn ~ age_group * location + (1 | source)); value_bn is a
# per-metric bestNormalize transform (log/sqrt/Box-Cox/Yeo-Johnson/arcsinh,
# picked by CV; orderNorm excluded to keep the transform interpretable).
# lmerTest supplies Satterthwaite df, emmeans supplies BH-adjusted pairwise
# contrasts.
#
# Bracket coordinates (xmin/xmax/y.position) are computed by hand rather than
# via rstatix::add_xy_position() -- that function expects attributes only
# rstatix's own test functions attach, and breaks on externally-built test
# tibbles like the ones emmeans produces. Hard-coded to this 2x2 design; if a
# location or age_group level is ever added, this section needs updating.
dodge_w <- 0.8
age_pal <- c("w14-15" = "#66C2A5", "w17-19" = "#FC8D62")

run_lme_stats <- function(data, dodge = 0.8) {

  loc_levels <- levels(data$location)
  age_levels <- levels(data$age_group)
  loc_x      <- setNames(seq_along(loc_levels), loc_levels)
  age_offset <- setNames(dodge * ((seq_along(age_levels) - 0.5) / length(age_levels) - 0.5),
                         age_levels)

  lme_models <- list()
  bn_models  <- list()

  result <- purrr::map_dfr(levels(data$metric), function(m) {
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

    # A) within each location: age_group compared at each location
    emm_A <- emmeans::emmeans(mod, pairwise ~ age_group | location, adjust = "BH")
    st_A  <- as.data.frame(summary(emm_A$contrasts)) |>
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

    # B) within each age_group: location compared across x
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

    y_ceil <- max(st_A$y.position, na.rm = TRUE)
    y_step <- 0.10 * diff(range(d$value, na.rm = TRUE))
    st_B   <- st_B_raw |>
      dplyr::arrange(age_group) |>
      dplyr::mutate(y.position = y_ceil + dplyr::row_number() * y_step)

    dplyr::bind_rows(st_A, st_B)
  })

  attr(result, "lme_models") <- lme_models
  attr(result, "bn_models")  <- bn_models
  result
}

stat_p0 <- run_lme_stats(burst_long_clean,   dodge = dodge_w)
stat_p1 <- run_lme_stats(df_cell_means_clean, dodge = dodge_w)
readr::write_csv(stat_p1, file.path(data_dir, "stat_p0_LME_results_FWHM_Burst.csv"))
readr::write_csv(stat_p1, file.path(data_dir, "stat_p1_LME_results_FWHM_Burst.csv"))
# stat_p2 <- run_lme_stats(df_long_clean, dodge = dodge_w)  # all-bursts-pooled disabled: pseudoreplication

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

# ---- p0: burst frequency per cell ----
p0 <- ggplot(burst_long_clean,
             aes(x = location, y = value, fill = age_group)) +
  geom_violin(aes(colour = age_group),
              position = position_dodge(dodge_w),
              alpha = 0.4, trim = TRUE, linewidth = 0.5) +
  geom_boxplot(width = 0.12, position = position_dodge(dodge_w),
               outlier.shape = NA, linewidth = 0.4, colour = "grey25") +
  stat_pvalue_manual(stat_p0, label = "p.adj.signif",
                     tip.length = 0.01, hide.ns = TRUE,
                     size = 3.5, bracket.size = 0.4) +
  scale_fill_manual(values  = age_pal, name = "Age group") +
  scale_colour_manual(values = age_pal, name = "Age group") +
  facet_wrap(~ metric, scales = "free", nrow = 1,
             strip.position = "left",
             labeller = labeller(metric = burst_metric_labels)) +
  plot_theme +
  labs(title    = "Burst frequency per cell",
       subtitle = "LME (value ~ age_group*location + (1|source)), emmeans BH-corrected | *p<0.05  **p<0.01  ***p<0.001",
       x = NULL, y = NULL)

# ---- p1: per-cell medians (FWHM) ----
p1 <- ggplot(df_cell_means_clean,
             aes(x = location, y = value, fill = age_group)) +
  geom_violin(aes(colour = age_group),
              position = position_dodge(dodge_w),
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
             labeller = labeller(metric = fwhm_metric_labels)) +
  plot_theme +
  labs(title    = "Per-cell medians (FWHM)",
       subtitle = "LME (value ~ age_group*location + (1|source)), emmeans BH-corrected | *p<0.05  **p<0.01  ***p<0.001",
       x = NULL, y = NULL)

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

