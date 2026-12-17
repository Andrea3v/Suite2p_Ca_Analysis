# Summary of the age and apex-vs-base tests of all metrics, with Benjamini-Hochberg correction
# across metrics, for the datasets in USE (from 2026-11-30 only "core"; add "native" and/or
# "matched" to compare).
#
# Reads the stat_*.csv files written by the four analysis scripts -- run those first, for
# each dataset (their `dataset` switch):
#   Ca_peak_Analysis_FWHM_burst_Spks.R  event rate, FWHM, long share (stat_p0/p1 in the data folder)
#   Ca_peak_Analysis_FWHM_height.R      dF/F peak height, prominence  (stat_p1_LME_height_results.csv)
#   Ca_peak_Analysis_Sync_Spks.R        synchrony metrics             (stat_p4_LME_results.csv)
#   Ca_peak_Analysis_Pooled.R           coupling, burst index         (pooled folder)
#
# One test per metric and question:
#   age          the age_num x location interaction if the model kept it (the age effect
#                differs between apex and base), otherwise the age_num main effect -- also
#                when it was dropped as ns (its p is still the test of age)
#   apex - base  the location contrast (at the mean age if age is in the model)
# BH is applied across the metrics within each dataset, separately for the age tests and the
# apex-vs-base tests. Estimates are on each metric's transformed scale (see the scripts).
# Output: stat_summary_BH.csv (long) and stat_summary_BH_wide.csv in the pooled folder of the
# first dataset in USE (core: X:\Boaz_CA\Pooled_Analysis_matched_core).

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(purrr)
  library(stringr)
})

DATASETS <- tibble::tribble(
  ~dataset,  ~data_dir,                        ~pooled_dir,
  "native",  r"(X:\Boaz_CA\Data_new2)",         r"(X:\Boaz_CA\Pooled_Analysis)",
  "matched", r"(X:\Boaz_CA\Data_matched)",      r"(X:\Boaz_CA\Pooled_Analysis_matched)",
  "core",    r"(X:\Boaz_CA\Data_matched_core)", r"(X:\Boaz_CA\Pooled_Analysis_matched_core)"
)
FILES <- tibble::tribble(
  ~file,                                 ~where,
  "stat_p0_LME_results_FWHM_Burst.csv",  "data",
  "stat_p1_LME_results_FWHM_Burst.csv",  "data",
  "stat_p1_LME_height_results.csv",      "data",
  "stat_p4_LME_results.csv",             "data",
  "stat_pooled_LME_results.csv",         "pooled"
)
USE     <- c("core")
DATASETS <- dplyr::filter(DATASETS, dataset %in% USE)
out_dir <- DATASETS$pooled_dir[1]

read_stats <- function(dataset, data_dir, pooled_dir) {
  pmap_dfr(FILES, function(file, where) {
    path <- file.path(if (where == "data") data_dir else pooled_dir, file)
    if (!file.exists(path)) {
      warning(dataset, ": missing ", path)
      return(NULL)
    }
    d <- read_csv(path, show_col_types = FALSE, col_types = cols(.default = col_guess()))
    if (!all(c("p_interaction", "model") %in% names(d))) {
      stop(path, " has no p_interaction/model columns: re-run its script (", dataset, ")")
    }
    mutate(d, dataset = dataset, file = file)
  })
}

stats <- pmap_dfr(DATASETS, read_stats)

fmt_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))

per_metric <- stats |>
  group_by(dataset, file, metric) |>
  summarise(
    model     = first(model),
    age_test  = if_else(first(model) == "interaction", "age x location", "age"),
    age_p     = if_else(first(model) == "interaction", first(p_interaction),
                        p.value[comparison_type == "age_slope"][1]),
    age_est   = if_else(first(model) == "main_effect",
                        estimate[comparison_type == "age_slope"][1], NA_real_),
    age_slopes_by_area = if (first(model) == "interaction") {
      s <- comparison_type == "age_slope"
      paste0(str_remove(term[s], "age_num @ "), " ", sprintf("%+.3g", estimate[s]),
             " (p ", fmt_p(p.value[s]), ")", collapse = "; ")
    } else "",
    apex_minus_base_est = estimate[comparison_type == "location_contrast"][1],
    apex_minus_base_p   = p.value[comparison_type == "location_contrast"][1],
    .groups = "drop"
  ) |>
  group_by(dataset) |>
  mutate(n_metrics = n(),
         age_p_BH = p.adjust(age_p, method = "BH"),
         apex_minus_base_p_BH = p.adjust(apex_minus_base_p, method = "BH")) |>
  ungroup() |>
  mutate(dataset = factor(dataset, levels = DATASETS$dataset)) |>
  arrange(dataset, age_p)

write_csv(per_metric, file.path(out_dir, "stat_summary_BH.csv"))

wide <- per_metric |>
  transmute(dataset, metric,
            age = paste0(ifelse(is.na(age_est), "", ifelse(age_est > 0, "+ ", "- ")),
                         fmt_p(age_p), " / BH ", fmt_p(age_p_BH),
                         ifelse(age_test == "age x location", " (x area)", "")),
            apex_base = paste0(fmt_p(apex_minus_base_p), " / BH ", fmt_p(apex_minus_base_p_BH))) |>
  pivot_wider(names_from = dataset, values_from = c(age, apex_base), names_vary = "slowest")
write_csv(wide, file.path(out_dir, "stat_summary_BH_wide.csv"))

cat("Age and apex-vs-base tests per metric: p / BH-adjusted p (across",
    max(per_metric$n_metrics), "metrics per dataset).\n",
    "Sign = direction of a kept age main effect; '(x area)' = the age effect differs between apex and base.\n\n")
print(as.data.frame(wide), right = FALSE, row.names = FALSE)
cat("\nAge slopes per area, where the interaction was kept:\n")
print(per_metric |> filter(age_slopes_by_area != "") |>
        select(dataset, metric, age_slopes_by_area) |> as.data.frame(), right = FALSE, row.names = FALSE)
message("Saved -> ", file.path(out_dir, "stat_summary_BH.csv"), " and stat_summary_BH_wide.csv")
