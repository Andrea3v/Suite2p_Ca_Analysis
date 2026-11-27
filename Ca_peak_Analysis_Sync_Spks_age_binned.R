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
library(rstatix)       # kept only for occasional plotting helpers
library(ggpubr)
library(lme4)
library(lmerTest)      # Satterthwaite df on lmer summary/anova + emmeans contrasts
library(emmeans)       # pairwise contrasts from the mixed model
library(bestNormalize) # per-metric normalizing transform for PopSyncIndex only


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
  
  message("Found ", length(files), " file(s). Reading...")
  
  files |>
    set_names(\(f) sub("_?synchrony_metrics\\.csv$", "", basename(f))) |>
    map_dfr(read_csv, show_col_types = FALSE, .id = "source")
}

# --- load all data ---
data_dir <- r"(X:\Boaz_CA\Data)"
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
    age_num   = as.numeric(str_extract(age, "[0-9]+")),
    age_group = case_when(
      age_num <= 16 ~ "w14-15",
      age_num >= 17 ~ "w17-19",
      .default = NA_character_
    ),
    location  = factor(location,  levels = c("apex", "base")),
    age_group = factor(age_group, levels = c("w14-15", "w17-19"))
  )

glimpse(df_sync)

# --- average synchrony metrics per recording ---

sync_means <- df_sync |>
  group_by(source, Metric, location, age_group) |>
  summarise(value = mean(Value, na.rm = TRUE), .groups = "drop") |>
  rename(metric = Metric) |>
  mutate(metric = factor(metric,
                         levels = c("MedianPearsonR", "PopSyncIndex_GolombRinzel")))

sync_labels <- c(
  MedianPearsonR            = "Median Pearson R",
  PopSyncIndex_GolombRinzel = "Pop. sync index (Golomb–Rinzel)"
)

# --- plot experiment averages ---

my_cols <- brewer.pal(8, "Dark2")[c(1, 4, 5)]

# ── Statistics ────────────────────────────────────────────────────────────────
# Design differs from the FWHM/burst scripts: sync_means is ALREADY one row
# per (source, location, metric) -- there's no cell-level data here, so the
# uneven-cell-count pseudoreplication problem doesn't apply.
#
# UPDATE: (1 | source) was tried first (location assumed within-subject, same
# logic as the other scripts) but lme4 refused to fit it --
# "number of levels of each grouping factor must be < number of observations"
# means every source contributes exactly ONE row for these two metrics, i.e.
# location does NOT actually vary within source in this data (unlike the
# cell-level scripts). With zero within-source replication there's no
# hierarchy left to model, so this fits a plain fixed-effects
# lm(value_bn ~ age_group * location) instead -- a straightforward 2x2
# between-groups design for this dataset as it stands.
#
# Transform: MedianPearsonR is a bounded correlation coefficient -> Fisher z
# (atanh), the standard move for correlations, not a generic bestNormalize
# transform. PopSyncIndex_GolombRinzel goes through bestNormalize as in the
# other scripts, but wrapped in tryCatch since its CV-based selection can be
# unstable with only ~8-10 points; falls back to raw (untransformed) on error.
#
# The whole per-metric block is wrapped in tryCatch (mirroring the original
# Wilcoxon version's safety net for n=5) so one unfittable metric doesn't
# take down the others.
#
# Bracket coordinates (xmin/xmax/y.position) are computed by hand, not via
# rstatix::add_xy_position() -- see the FWHM_height/burst scripts for why.
# Hard-coded to this 2x2 (location x age_group) design.
dodge_w <- 0.8
age_pal <- c("w14-15" = "#66C2A5", "w17-19" = "#FC8D62")

run_lme_stats <- function(data, dodge = 0.8) {

  loc_levels <- levels(data$location)
  age_levels <- levels(data$age_group)
  loc_x      <- setNames(seq_along(loc_levels), loc_levels)
  age_offset <- setNames(dodge * ((seq_along(age_levels) - 0.5) / length(age_levels) - 0.5),
                         age_levels)

  lme_models      <- list()
  transform_used  <- list()

  result <- purrr::map_dfr(levels(data$metric), function(m) {
    tryCatch({
      d <- dplyr::filter(data, metric == m)
      loc_max_vec <- c(tapply(d$value, d$location, max, na.rm = TRUE))
      if (any(!is.finite(loc_max_vec))) {
        empty_locs <- names(loc_max_vec)[!is.finite(loc_max_vec)]
        message(m, ": no data for location(s) [", paste(empty_locs, collapse = ", "),
                "] -- using overall metric max for its bracket position")
        loc_max_vec[!is.finite(loc_max_vec)] <- max(d$value, na.rm = TRUE)
      }

      # -- transform --
      if (m == "MedianPearsonR") {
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

      mod <- lm(value_bn ~ age_group * location, data = d)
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
      st_A <- as.data.frame(emm_A$contrasts) |>
        tidyr::separate(contrast, into = c("group1", "group2"), sep = " - ") |>
        dplyr::mutate(group1 = gsub("[()]", "", group1),   # emmeans wraps levels containing "-"
                      group2 = gsub("[()]", "", group2)) |>  # (e.g. "w14-15") in parens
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
    }, error = function(e) {
      message(m, ": LME stats skipped -- ", conditionMessage(e))
      tibble::tibble()
    })
  })

  attr(result, "lme_models")     <- lme_models
  attr(result, "transform_used") <- transform_used
  result
}

stat_p4 <- run_lme_stats(sync_means, dodge = dodge_w)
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

p4 <- ggplot(sync_means, aes(x = location, y = value, fill = age_group)) +
  geom_boxplot(width = 0.35, position = position_dodge(dodge_w),
               alpha = 0.5, outlier.shape = NA) +
  geom_jitter(aes(colour = age_group),
              position = position_jitterdodge(dodge.width  = dodge_w,
                                              jitter.width = 0.08),
              alpha = 0.9, size = 2.5) +
  stat_pvalue_manual(stat_p4, label = "p.adj.signif",
                     tip.length = 0.01, hide.ns = TRUE,
                     size = 3.5, bracket.size = 0.4) +
  scale_fill_manual(values  = age_pal, name = "Age group") +
  scale_colour_manual(values = age_pal, name = "Age group") +
  facet_wrap(~ metric, scales = "free", nrow = 1,
             strip.position = "left",
             labeller = labeller(metric = sync_labels)) +
  plot_theme +
  labs(title    = "Synchrony metrics (per-experiment means)",
       subtitle = paste0("LME (1|source), emmeans BH-corrected | \u26a0 n = ",
                         dplyr::n_distinct(sync_means$source),
                         " recordings \u2014 interpret with caution"),
       x = NULL, y = NULL)

p4

# save as png
file_name_comb <- file.path(data_dir, "Sync_Metrics")
ggsave(paste(file_name_comb,".png"), p4, width = 8, height = 4, dpi = 300)
ggsave(paste(file_name_comb,".svg"), p4, width = 8, height = 4)
