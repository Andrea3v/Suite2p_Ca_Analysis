# Noise check: could recording quality, rather than age, explain the age effects?
#
# Every event threshold in the pipeline is in units of a cell's own baseline noise (peaks: 3 x
# noise SD in dF/F; activity QC: 4 x noise SD), and noise also lowers correlations between
# traces. If noise changed with age (different zoom, laser power, expression), it could create
# or hide age effects. This script
#   1. tests whether the dF/F noise (NoiseSD_dFF in pooled_metrics.csv, from the notebook's
#      peak detection) changes with age, and
#   2. refits each age effect with and without the session's mean log noise as a covariate.
#      If an effect is a noise artefact, it shrinks towards zero once noise is in the model.
# Models: value ~ age_num + location (+ noise) + (1 | fetus) on one value per session, as in the
# other scripts since 2026-12-17 -- each fetus (week) is one animal whose apex and base were
# imaged as two sessions. value: per-cell metrics are transformed per cell (Fisher z for
# correlations, otherwise bestNormalize) and averaged per session; the event rate is the log of
# the session's mean rate; synchrony metrics are already one value per session (Fisher z). Additive models
# only (no age x location interaction): this is a sensitivity check, not the main analysis.
# Output: stat_noise_check.csv in the pooled folder of the dataset.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(purrr)
})
set.seed(1)

# Dataset -- same switch as DATASET in the notebook's first cell
dataset    <- "core"   # the dataset used from 2026-11-30 on
pooled_dir <- c(native  = r"(X:\Boaz_CA\Pooled_Analysis)",
                matched = r"(X:\Boaz_CA\Pooled_Analysis_matched)",
                core    = r"(X:\Boaz_CA\Pooled_Analysis_matched_core)")[[dataset]]
data_dir   <- c(native  = r"(X:\Boaz_CA\Data_new2)",
                matched = r"(X:\Boaz_CA\Data_matched)",
                core    = r"(X:\Boaz_CA\Data_matched_core)")[[dataset]]

# fetus = week + recording date: apex and base of one fetus share both
# (w18.0_apex_mid_may16_2026 and w18.0_base_may16_2026 -> w18_may16_2026)
fetus_id <- function(session, week) {
  paste0("w", week, "_", str_extract(tolower(session), "[a-z]+[0-9]+_[0-9]{4}$"))
}

cells <- read_csv(file.path(pooled_dir, "pooled_metrics.csv"), show_col_types = FALSE) |>
  mutate(age_num   = Week,
         location  = factor(tolower(Location), levels = c("apex", "base")),
         fetus     = fetus_id(Session, Week),
         log_noise = log(NoiseSD_dFF)) |>
  group_by(Session) |>
  mutate(log_noise_session = mean(log_noise, na.rm = TRUE)) |>
  ungroup()

message(dataset, ": ", nrow(cells), " cells, ", n_distinct(cells$Session), " sessions, ",
        n_distinct(cells$fetus), " fetuses")
print(cells |> distinct(fetus, Session) |> arrange(fetus), n = Inf)

transform <- function(x, metric) {
  if (str_ends(metric, "_r") || grepl("PearsonR", metric)) {
    return(atanh(pmin(pmax(x, -0.999), 0.999)))
  }
  # too few points (session-level metrics) -> raw values, as in Ca_peak_Analysis_Sync_Spks.R
  bn <- tryCatch(bestNormalize::bestNormalize(x, allow_orderNorm = FALSE, quiet = TRUE),
                 error = function(e) NULL)
  if (is.null(bn)) x else bn$x.t
}

coef_row <- function(mod, term) {
  s <- summary(mod)$coefficients
  if (!term %in% rownames(s)) return(c(est = NA, p = NA))
  c(est = s[term, "Estimate"], p = s[term, ncol(s)])
}

fit_pair <- function(d, metric, re, transformed = FALSE) {
  if (!transformed) d$y <- transform(d$value, metric)
  d$noise_c <- d$log_noise_session - mean(d$log_noise_session)
  f0 <- as.formula(paste("y ~ age_num + location +", re))
  f1 <- as.formula(paste("y ~ age_num + location + noise_c +", re))
  m0 <- suppressMessages(lmerTest::lmer(f0, data = d))
  m1 <- suppressMessages(lmerTest::lmer(f1, data = d))
  a0 <- coef_row(m0, "age_num")
  a1 <- coef_row(m1, "age_num")
  nz <- coef_row(m1, "noise_c")
  tibble(metric = metric, n = nrow(d),
         age_est = a0[["est"]], age_p = a0[["p"]],
         age_est_noise_adj = a1[["est"]], age_p_noise_adj = a1[["p"]],
         age_change_pct = 100 * (a1[["est"]] / a0[["est"]] - 1),
         noise_est = nz[["est"]], noise_p = nz[["p"]])
}

# ── 1. does noise change with age? ───────────────────────────────────────────
noise_ses <- cells |> filter(is.finite(log_noise)) |>
  group_by(Session, age_num, location, fetus) |> summarise(log_noise = mean(log_noise), .groups = "drop")
m_noise <- lmerTest::lmer(log_noise ~ age_num + location + (1 | fetus), data = noise_ses)
nz_age <- coef_row(m_noise, "age_num")
nz_loc <- coef_row(m_noise, "locationbase")
cat(sprintf("\nNoise vs age: dF/F noise SD changes %+.1f%% per week (p = %.3f); base vs apex %+.1f%% (p = %.3f)\n",
            100 * (exp(nz_age[["est"]]) - 1), nz_age[["p"]],
            100 * (exp(nz_loc[["est"]]) - 1), nz_loc[["p"]]))
print(cells |> group_by(Session, Week, location) |>
        summarise(median_noise_dFF = median(NoiseSD_dFF, na.rm = TRUE), n = n(), .groups = "drop") |>
        arrange(Week), n = Inf)

# ── 2. per-cell metrics, one value per session, with / without noise ─────────
cell_metrics <- c("EventRate_per_min", "MedianFWHM_s", "MedianPeakHeight_dFF",
                  "MedianProminence_dFF", "PopCoupling_r", "LocalPopCoupling_r",
                  "NeighbourCoupling_r")
res_cell <- map_dfr(cell_metrics, function(m) {
  d <- cells |> transmute(value = .data[[m]], age_num, location, fetus, Session,
                          log_noise_session) |>
    filter(is.finite(value), is.finite(log_noise_session))
  if (m == "EventRate_per_min") {
    d <- d |> group_by(Session, age_num, location, fetus, log_noise_session) |>
      summarise(y = log(mean(value)), .groups = "drop")
  } else {
    d$y <- transform(d$value, m)
    d <- d |> group_by(Session, age_num, location, fetus, log_noise_session) |>
      summarise(y = mean(y), .groups = "drop")
  }
  fit_pair(d, m, "(1 | fetus)", transformed = TRUE)
})

# ── 3. session-level synchrony with / without noise ──────────────────────────
sync_files <- list.files(data_dir, "_synchrony_metrics\\.csv$", recursive = TRUE, full.names = TRUE)
runs <- tibble(file = sync_files, Session = basename(dirname(dirname(sync_files))),
               run_ts = str_extract(basename(dirname(sync_files)), "^\\d{8}_\\d{4}")) |>
  group_by(Session) |> slice_max(run_ts, n = 1, with_ties = FALSE) |> ungroup()
sess <- cells |> distinct(Session, age_num, location, fetus, log_noise_session)
sync <- map_dfr(seq_len(nrow(runs)), function(i) {
  read_csv(runs$file[i], show_col_types = FALSE) |> mutate(Session = runs$Session[i])
}) |> inner_join(sess, by = "Session")
res_sync <- map_dfr(c("MeanPearsonR", "MedianPearsonR"), function(m) {
  d <- sync |> filter(Metric == m) |> transmute(value = Value, age_num, location, fetus, Session,
                                                log_noise_session)
  fit_pair(d, m, "(1 | fetus)")
})

res <- bind_rows(res_cell, res_sync) |>
  mutate(dataset = dataset,
         noise_vs_age_pct_per_week = 100 * (exp(nz_age[["est"]]) - 1),
         noise_vs_age_p = nz_age[["p"]], .before = 1)
cat("\nAge effect (transformed units per week) without and with the session's noise as covariate:\n")
print(res |> select(metric, n, age_est, age_p, age_est_noise_adj, age_p_noise_adj, age_change_pct,
                    noise_p) |>
        mutate(across(where(is.numeric), ~ signif(.x, 3))), n = Inf, width = Inf)
write_csv(res, file.path(pooled_dir, "stat_noise_check.csv"))
message("Saved -> ", file.path(pooled_dir, "stat_noise_check.csv"))
