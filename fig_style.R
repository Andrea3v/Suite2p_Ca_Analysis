# fig_style.R -- the figure standard for the pooled panels. Sourced by every pooled R script
# (Ca_peak_Analysis_FWHM_burst_Spks.R, Ca_peak_Analysis_FWHM_height.R,
# Ca_peak_Analysis_Sync_Spks.R, Pooled_Analysis/Ca_peak_Analysis_Pooled.R). fig_style.py is
# its matplotlib twin for the notebook's pooled cells: keep the constants and the palette
# of the two files identical, except the panel size (square here since 2026-12-17; the
# notebook's panels stay 45 x 32 mm). The age-fit panels (FIG$fit_*, fig_age_fit) exist only here:
# they draw the R mixed models.
#
# Standard (2026-11-30; main / supplementary split 2026-12-17):
#   * Main panels -- age fit (fig_age_fit): x = age in weeks, a continuous axis. The script's
#     mixed model (the one behind the age p in the annotation) drawn as one line per area with
#     its 95 % CI band, back-transformed to the metric's scale; solid if that area's age slope
#     has p < 0.05, dashed if not. The markers are the sessions, at their age (apex slightly
#     left, base slightly right, so both stay visible): for per-cell metrics each session's mean
#     on the model's scale, back-transformed -- what the model fits, so markers and line agree
#     (a median sits below that when the cells stay right-skewed after the transform).
#   * Supplementary panels -- the same metrics as superplots, in figures/supplementary with the
#     same file names:
#   * Superplot: every session's cells as a half-violin, with the session median as a large
#     marker on it. Sessions are the replicates the age and area effects rest on.
#     x = fetus, ordered by age (then recording date) and labelled with its age. Apex is the
#     left half and base the right half of a fetus' position; the two medians of a fetus are
#     joined by a thin line, because apex vs base is compared within each fetus. A true age
#     axis can't hold violins: w14.3/w14.4 and w18.0/w18.1 are one day apart.
#   * Session-level metrics (one value per session): the same layout without violins.
#   * Colour: hue = area (apex Oranges, base Blues), lightness = age on one scale shared by
#     both areas (light = youngest, dark = oldest). Marker: apex circle, base square.
#   * Arial; 7 pt axis titles, 6 pt tick labels and annotations; 0.5 pt axis lines. Every
#     panel is PANEL_W_MM x PANEL_H_MM. Files are at 1:1 physical size: SVG (editable text),
#     PDF and PNG (300 dpi), in <pooled folder>/figures. No legend inside the panels:
#     fig_save_legend() writes one key file.
#   * Every cell is plotted and analysed: no outlier filters, no fixed cut-offs.
#   * The annotation above a panel gives the model's age and apex-vs-base tests, and the
#     Benjamini-Hochberg p when stat_summary_BH.csv (Ca_stats_summary.R) holds the same raw p
#     (so re-run a script after the summary to get BH p on its panels).

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(stringr)
})

FIG <- new.env()
FIG$font            <- "Arial"
FIG$title_pt        <- 7      # axis titles
FIG$tick_pt         <- 6      # tick labels
FIG$annot_pt        <- 6      # stats annotation above the panel
FIG$line_pt         <- 0.5    # axis lines and ticks
FIG$tick_len_pt     <- 2
FIG$panel_w_mm      <- 40     # plotting area of every panel: square (x axis as long as the y
FIG$panel_h_mm      <- 40     # axis) since 2026-12-17, before 45 x 32; fig_style.py keeps 45 x 32
FIG$half_w          <- 0.42   # widest point of a half-violin (fetus spacing = 1)
FIG$med_dx          <- 0.13   # session median's offset from the fetus' centre line
FIG$med_pt          <- 4.5    # session median marker diameter
FIG$med_edge_pt     <- 0.4
FIG$violin_lighten  <- 0.55   # violin fill = the session colour mixed with this much white
FIG$violin_line_pt  <- 0.25
FIG$pair_line_pt    <- 0.4    # apex-base line of a fetus
FIG$pair_line_col   <- "#8C8C8C"
FIG$cell_pt         <- 1.5    # cell markers in scatter plots
FIG$fit_line_pt     <- 0.75
FIG$fit_med_pt      <- 3.5    # session markers in the age-fit panels
FIG$fit_dodge_w     <- 0.07   # weeks: apex left / base right of their age in the age-fit panels
FIG$fit_band_alpha  <- 0.18   # 95 % CI band of a fitted line
FIG$fit_col         <- c(apex = "#e25508", base = "#2e7ebc")   # fitted lines: mid tone of each ramp
FIG$area_shape      <- c(apex = 21, base = 22)
# matplotlib Oranges / Blues sampled at 45-95 % (the light ends are too pale on white)
FIG$age_ramp <- list(
  apex = c("#fd9a4e", "#fc8937", "#f67723", "#ee6511", "#e25508", "#d34601", "#b93d02", "#a13403", "#8e2d04"),
  base = c("#7fb9da", "#66abd4", "#529dcc", "#3e8ec4", "#2e7ebc", "#1e6db2", "#125da6", "#084d96", "#083c7d"))

FIG_DATASETS <- list(
  native  = c(data = r"(X:\Boaz_CA\Data_new2)",         pooled = r"(X:\Boaz_CA\Pooled_Analysis)"),
  matched = c(data = r"(X:\Boaz_CA\Data_matched)",      pooled = r"(X:\Boaz_CA\Pooled_Analysis_matched)"),
  core    = c(data = r"(X:\Boaz_CA\Data_matched_core)", pooled = r"(X:\Boaz_CA\Pooled_Analysis_matched_core)"))

# ggplot line widths are in mm-like units (lwd = linewidth * .pt, 1 lwd = 1/96 in = 0.75 pt)
fig_lw     <- function(pt) pt / (ggplot2::.pt * 72 / 96)
# point outline: lwd = stroke * .stroke / 2
fig_stroke <- function(pt) pt / (ggplot2::.stroke / 2 * 72 / 96)
# point size so that a filled circle (shape 21) is d_pt wide with a stroke_pt outline: grid
# draws it with radius 0.375 * fontsize, fontsize = size * .pt + stroke * .stroke / 2
fig_size   <- function(d_pt, stroke_pt = FIG$med_edge_pt) {
  (d_pt / 0.75 - fig_stroke(stroke_pt) * ggplot2::.stroke / 2) / ggplot2::.pt
}
fig_lighten <- function(col, f) {
  m <- grDevices::col2rgb(col) / 255
  m <- m + (1 - m) * f
  grDevices::rgb(m[1, ], m[2, ], m[3, ])
}

# Sessions of the dataset (folders with at least one analysis run) -> fetus positions and
# colours, the age scale and the output folder. Call once, before any fig_* plot.
fig_init <- function(dataset) {
  dirs <- FIG_DATASETS[[dataset]]
  ses  <- basename(list.dirs(dirs[["data"]], recursive = FALSE))
  ses  <- ses[grepl("^[wW][0-9.]+_(apex|base)_", ses)]
  ses  <- ses[vapply(ses, function(s)
    any(grepl("_Suite2p_Analysis$", list.dirs(file.path(dirs[["data"]], s), recursive = FALSE))), logical(1))]
  tok  <- str_extract(tolower(ses), "[a-z]+[0-9]+_[0-9]{4}$")
  tab  <- tibble::tibble(
    session  = ses,
    location = str_match(ses, "_(apex|base)_")[, 2],
    age_num  = as.numeric(str_match(ses, "^[wW]([0-9]+(\\.[0-9]+)?)")[, 2]),
    fetus    = paste0("w", age_num, "_", tok),
    date     = as.integer(str_extract(tok, "[0-9]{4}$")) * 10000 +
               match(substr(str_extract(tok, "^[a-z]+"), 1, 3), tolower(month.abb)) * 100 +
               as.integer(str_extract(tok, "[0-9]+(?=_)")))
  FIG$fetuses  <- tab |> distinct(fetus, age_num, date) |> arrange(age_num, date) |>
    mutate(x = row_number(), label = sprintf("%.1f", age_num))
  FIG$age_range <- range(tab$age_num)
  FIG$sessions <- tab |> left_join(select(FIG$fetuses, fetus, x), by = "fetus") |>
    mutate(colour = fig_age_colour(location, age_num), side = ifelse(location == "apex", -1, 1))
  FIG$dataset  <- dataset
  FIG$out_dir  <- file.path(dirs[["pooled"]], "figures")
  FIG$suppl_dir <- file.path(FIG$out_dir, "supplementary")
  FIG$fit_preds <- list()   # fitted lines drawn by fig_age_fit, written by fig_save_panels
  dir.create(FIG$suppl_dir, showWarnings = FALSE, recursive = TRUE)
  invisible(FIG$sessions)
}

fig_age_colour <- function(location, age) {
  r <- FIG$age_range
  f <- if (is.null(r) || diff(r) == 0) rep(0.5, length(age)) else pmin(pmax((age - r[1]) / diff(r), 0), 1)
  out <- rep("#999999", length(age))
  for (loc in names(FIG$age_ramp)) {
    i <- which(as.character(location) == loc & !is.na(f))
    if (length(i)) out[i] <- grDevices::rgb(grDevices::colorRamp(FIG$age_ramp[[loc]])(f[i]), maxColorValue = 255)
  }
  out
}

# ncol/nrow: the facet grid -- a single panel.widths value would set the total width of all
# the facets, so every facet gets its own PANEL_W_MM x PANEL_H_MM
fig_theme <- function(ncol = 1, nrow = 1) {
  theme_classic(base_size = FIG$title_pt, base_family = FIG$font) +
    theme(
      text              = element_text(colour = "black"),
      axis.line         = element_line(linewidth = fig_lw(FIG$line_pt), colour = "black", lineend = "square"),
      axis.ticks        = element_line(linewidth = fig_lw(FIG$line_pt), colour = "black"),
      axis.ticks.length = unit(FIG$tick_len_pt, "pt"),
      axis.text         = element_text(size = FIG$tick_pt, colour = "black"),
      axis.title        = element_text(size = FIG$title_pt),
      plot.title        = element_text(size = FIG$title_pt, face = "plain", hjust = 0),
      plot.subtitle     = element_text(size = FIG$annot_pt, colour = "#404040", hjust = 0,
                                       lineheight = 1.1, margin = margin(b = 3, unit = "pt")),
      strip.background  = element_blank(),
      strip.text        = element_text(size = FIG$title_pt),
      panel.spacing     = unit(4, "mm"),
      legend.position   = "none",
      panel.widths      = unit(rep(FIG$panel_w_mm, ncol), "mm"),
      panel.heights     = unit(rep(FIG$panel_h_mm, nrow), "mm"),
      plot.margin       = margin(2, 3, 2, 2, "mm"),
      plot.background   = element_rect(fill = "white", colour = NA))
}

# log-axis tick labels as plain numbers (0.001, 0.3, 1), as matplotlib's %g in fig_style.py
fig_log_labels <- function(x) format(x, scientific = FALSE, drop0trailing = TRUE, trim = TRUE)

fig_p <- function(p) ifelse(is.na(p), "p = NA", ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p)))

# BH-adjusted p from stat_summary_BH.csv, only if it was computed from this same raw p
fig_bh <- function(metric, which = c("age", "apex_base"), p_raw) {
  which <- match.arg(which)
  f <- file.path(FIG_DATASETS[[FIG$dataset]][["pooled"]], "stat_summary_BH.csv")
  if (is.na(p_raw) || !file.exists(f)) return(NA_real_)
  s <- suppressMessages(readr::read_csv(f, show_col_types = FALSE))
  s <- s[s$dataset == FIG$dataset & s$metric == metric, ]
  raw <- if (which == "age") s$age_p else s$apex_minus_base_p
  bh  <- if (which == "age") s$age_p_BH else s$apex_minus_base_p_BH
  i <- which(abs(raw - p_raw) <= 1e-6 * pmax(p_raw, 1e-12))
  if (length(i)) bh[i[1]] else NA_real_
}

# Two-line annotation from the rows of a stat_* table for one metric (columns
# comparison_type, term, estimate, p.value, p_interaction, model, as written by the scripts)
fig_stats_label <- function(st, metric) {
  if (is.null(st) || nrow(st) == 0) return(" \n ")
  model <- st$model[1]
  age <- st[st$comparison_type == "age_slope", ]
  loc <- st[st$comparison_type == "location_contrast", ]
  arrow <- function(e) ifelse(is.na(e), "", ifelse(e > 0, " \u2191", " \u2193"))
  with_bh <- function(txt, which, p) {
    b <- fig_bh(metric, which, p)
    if (is.na(b)) txt else paste0(txt, sprintf(", BH %s", sub("p [=<] ", "", fig_p(b))))
  }
  age_txt <- if (model == "interaction") {
    paste0(with_bh(paste("age \u00d7 area", fig_p(st$p_interaction[1])), "age", st$p_interaction[1]), "\n(",
           paste0(sub("age_num @ ", "", age$term), arrow(age$estimate), " ", fig_p(age$p.value), collapse = "; "), ")")
  } else if (model == "main_effect") {
    with_bh(paste0("age", arrow(age$estimate[1]), " ", fig_p(age$p.value[1])), "age", age$p.value[1])
  } else {
    with_bh(paste0("age n.s. (", fig_p(age$p.value[1]), ")"), "age", age$p.value[1])
  }
  loc_txt <- if (nrow(loc) == 0) "" else if (loc$p.value[1] < 0.05) {
    with_bh(paste("apex vs base", fig_p(loc$p.value[1])), "apex_base", loc$p.value[1])
  } else "apex vs base n.s."
  paste(age_txt, loc_txt, sep = "\n")
}

# Half-violin polygons, one per session with >= 3 values (Gaussian KDE, R's default bandwidth
# bw.nrd0, cut at the session's smallest and largest value; on log10 values if log_y)
fig_half_violins <- function(cells, log_y = FALSE) {
  S <- FIG$sessions
  out <- lapply(split(cells$value, cells$session), function(v) v)
  polys <- lapply(names(out), function(s) {
    v <- out[[s]]
    if (log_y) v <- log10(v)
    v <- v[is.finite(v)]
    if (length(v) < 3 || diff(range(v)) == 0) return(NULL)
    d  <- stats::density(v, bw = stats::bw.nrd0(v), from = min(v), to = max(v), n = 128)
    si <- S[S$session == s, ]
    w  <- d$y / max(d$y) * FIG$half_w
    y  <- if (log_y) 10^d$x else d$x
    tibble::tibble(session = s, x = c(si$x, si$x + si$side * w, si$x), y = c(y[1], y, y[length(y)]),
                   fill = fig_lighten(si$colour, FIG$violin_lighten), col = si$colour)
  })
  dplyr::bind_rows(polys)
}

# Superplot of one metric. cells: data frame (session, value), one row per cell, or NULL for
# a session-level metric; sessions: (session, value) -- the session medians of `cells` if NULL.
fig_superplot <- function(cells = NULL, sessions = NULL, y_lab, label = " \n ",
                          log_y = FALSE, percent = FALSE, zero_line = FALSE) {
  S <- FIG$sessions
  if (!is.null(cells)) {
    cells <- dplyr::filter(cells, is.finite(value), session %in% S$session)
    if (log_y) cells <- dplyr::filter(cells, value > 0)
    if (is.null(sessions)) {
      sessions <- cells |> group_by(session) |> summarise(value = median(value), .groups = "drop")
    }
  }
  sessions <- sessions |> filter(is.finite(value)) |> inner_join(S, by = "session") |>
    mutate(xm = x + side * FIG$med_dx)
  pairs <- sessions |> group_by(fetus) |> filter(n() == 2) |> ungroup()
  p <- ggplot()
  if (zero_line) {
    p <- p + geom_hline(yintercept = 0, colour = "#B3B3B3", linewidth = fig_lw(0.4), linetype = "22")
  }
  if (!is.null(cells)) {
    poly <- fig_half_violins(cells, log_y)
    if (nrow(poly)) {
      p <- p + geom_polygon(data = poly, aes(x, y, group = session, fill = fill, colour = col),
                            linewidth = fig_lw(FIG$violin_line_pt))
    }
  }
  p <- p +
    geom_line(data = pairs, aes(xm, value, group = fetus), colour = FIG$pair_line_col,
              linewidth = fig_lw(FIG$pair_line_pt)) +
    geom_point(data = sessions, aes(xm, value, shape = location, fill = colour), colour = "black",
               size = fig_size(FIG$med_pt), stroke = fig_stroke(FIG$med_edge_pt)) +
    scale_fill_identity() + scale_colour_identity() +
    scale_shape_manual(values = FIG$area_shape, guide = "none") +
    scale_x_continuous(breaks = FIG$fetuses$x, labels = FIG$fetuses$label,
                       limits = c(0.5, max(FIG$fetuses$x) + 0.5), expand = c(0, 0)) +
    labs(x = "Age (weeks)", y = y_lab, subtitle = label) +
    fig_theme()
  if (log_y) {
    p <- p + scale_y_log10(labels = fig_log_labels)
  } else if (percent) {
    p <- p + scale_y_continuous(labels = scales::label_percent())
  }
  p
}

# Model fit against continuous age, for the main panels. Population-level predictions of the
# model (random effects at 0) over the observed age range, with 95 % CIs (Satterthwaite df for
# lmer models), back-transformed with fit$inverse. The models are fitted on one value per session
# (since 2026-12-17), so the band reflects the scatter of the sessions. fit: list(mod, inverse,
# emm_args) as stored by the scripts -- mod is the model behind the reported age p (age x area if
# that interaction was kept, else age + area, also when age was then dropped as n.s.), fitted on
# the transformed scale; inverse maps that scale back (bestNormalize inverse, tanh for Fisher z,
# exp / plogis for the Poisson / binomial GLMMs); emm_args go to emmeans (offset = 0: per minute).
# A back-transformed fit is the median of a typical session, comparable with the session medians.
fig_age_pred <- function(fit, n = 60) {
  grid <- seq(min(FIG$sessions$age_num), max(FIG$sessions$age_num), length.out = n)
  args <- c(list(fit$mod, specs = ~ age_num | location, at = list(age_num = grid)), fit$emm_args)
  if (inherits(fit$mod, "lmerMod")) args$lmer.df <- "satterthwaite"
  s   <- as.data.frame(summary(suppressMessages(do.call(emmeans::emmeans, args)), infer = c(TRUE, FALSE)))
  lo  <- intersect(c("lower.CL", "asymp.LCL"), names(s))[1]
  hi  <- intersect(c("upper.CL", "asymp.UCL"), names(s))[1]
  inv <- if (is.null(fit$inverse)) identity else fit$inverse
  a <- inv(s[[lo]]); b <- inv(s[[hi]])
  tibble::tibble(location = as.character(s$location), age = s$age_num, fit = inv(s$emmean),
                 lo = pmin(a, b), hi = pmax(a, b))
}

# p of each area's age slope, from a stat_* table's rows for one metric: per area if the age x
# area interaction was kept, else the one age p for both
fig_slope_p <- function(st) {
  age <- st[st$comparison_type == "age_slope", ]
  if (st$model[1] == "interaction") {
    stats::setNames(age$p.value, sub("age_num @ ", "", age$term))
  } else {
    c(apex = age$p.value[1], base = age$p.value[1])
  }
}

# Age-fit panel of one metric. fit: as in fig_age_pred (NULL: markers only); st: the stat_*
# rows of the metric; cells (session, value; one row per cell) or sessions (session, value) as
# in fig_superplot. From cells, a session's marker is inverse(mean(forward(value))) -- its mean
# on the model's scale, back-transformed, from the same cells as the model -- if fit$forward is
# given, else its median. Linear y axis: the markers are session means in a narrow range (the
# supplementary superplots keep their log axes for the cells' skewed distributions).
fig_age_fit <- function(fit, st, cells = NULL, sessions = NULL, y_lab, label = " \n ",
                        percent = FALSE, zero_line = FALSE) {
  S <- FIG$sessions
  if (!is.null(cells)) {
    cells <- dplyr::filter(cells, is.finite(value), session %in% S$session)
    if (is.null(sessions)) {
      sessions <- if (!is.null(fit$forward)) {
        cells |> group_by(session) |>
          summarise(value = fit$inverse(mean(fit$forward(value))), .groups = "drop")
      } else {
        cells |> group_by(session) |> summarise(value = median(value), .groups = "drop")
      }
    }
  }
  sessions <- sessions |> filter(is.finite(value)) |> inner_join(S, by = "session") |>
    mutate(xa = age_num + side * FIG$fit_dodge_w)
  rng <- range(S$age_num)
  p <- ggplot()
  if (zero_line) {
    p <- p + geom_hline(yintercept = 0, colour = "#B3B3B3", linewidth = fig_lw(0.4), linetype = "22")
  }
  if (!is.null(fit)) {
    slope_p <- fig_slope_p(st)
    pred <- fig_age_pred(fit) |>
      mutate(col = unname(FIG$fit_col[location]),
             lt  = ifelse(!is.na(slope_p[location]) & slope_p[location] < 0.05, "solid", "22"))
    FIG$fit_preds[[length(FIG$fit_preds) + 1]] <-
      mutate(pred, panel = y_lab, age_slope_p = unname(slope_p[location]), .before = 1) |> select(-col, -lt)
    p <- p +
      geom_ribbon(data = pred, aes(age, ymin = lo, ymax = hi, group = location, fill = col),
                  alpha = FIG$fit_band_alpha, colour = NA) +
      geom_line(data = pred, aes(age, fit, group = location, colour = col, linetype = lt),
                linewidth = fig_lw(FIG$fit_line_pt))
  }
  p <- p +
    geom_point(data = sessions, aes(xa, value, shape = location, fill = colour), colour = "black",
               size = fig_size(FIG$fit_med_pt), stroke = fig_stroke(FIG$med_edge_pt)) +
    scale_fill_identity() + scale_colour_identity() + scale_linetype_identity() +
    scale_shape_manual(values = FIG$area_shape, guide = "none") +
    scale_x_continuous(breaks = seq(floor(rng[1]), ceiling(rng[2]), 1),
                       limits = rng + c(-0.4, 0.4), expand = c(0, 0)) +
    labs(x = "Age (weeks)", y = y_lab, subtitle = label) +
    fig_theme()
  if (percent) {
    p <- p + scale_y_continuous(labels = scales::label_percent())
  }
  p
}

# Writes <name>.svg/.pdf/.png at the plot's natural size (fixed panels + labels), in mm.
fig_save <- function(p, name, dir = FIG$out_dir, formats = c("svg", "pdf", "png")) {
  # build the layout with the SVG device open, so that text is measured with Arial's metrics
  svglite::svglite(tempfile(fileext = ".svg"), 10, 10)
  g <- if (inherits(p, "patchwork")) patchwork::patchworkGrob(p) else ggplotGrob(p)
  w <- sum(grid::convertWidth(g$widths, "mm", valueOnly = TRUE))
  h <- sum(grid::convertHeight(g$heights, "mm", valueOnly = TRUE))
  grDevices::dev.off()
  for (fmt in formats) {
    f <- file.path(dir, paste0(name, ".", fmt))
    switch(fmt,
           svg = svglite::svglite(f, width = w / 25.4, height = h / 25.4),
           pdf = grDevices::cairo_pdf(f, width = w / 25.4, height = h / 25.4, family = FIG$font),
           png = ragg::agg_png(f, width = w, height = h, units = "mm", res = 300, background = "white"))
    grid::grid.draw(g)
    grDevices::dev.off()
  }
  message(sprintf("Saved -> %s.{%s} (%.0f x %.0f mm)", file.path(dir, name), paste(formats, collapse = ","), w, h))
  invisible(c(w, h))
}

# Saves each panel as its own file (<prefix>_<name>) and all of them side by side as
# <prefix>_overview.svg/.png (SVG for assembling figures), in dir (FIG$suppl_dir for the supplementary superplots). Age-fit
# panels: their fitted lines (fit and 95 % CI per area and age, on the metric's scale) also go
# to <prefix>_age_fit.csv, for effect sizes in the text.
fig_save_panels <- function(plots, prefix, ncol = length(plots), dir = FIG$out_dir) {
  FIG$fit_preds <- list()
  for (nm in names(plots)) fig_save(plots[[nm]], paste0(prefix, "_", nm), dir = dir)
  fig_save(patchwork::wrap_plots(plots, ncol = ncol), paste0(prefix, "_overview"), dir = dir,
           formats = c("svg", "png"))
  if (length(FIG$fit_preds)) {
    readr::write_csv(dplyr::bind_rows(FIG$fit_preds), file.path(dir, paste0(prefix, "_age_fit.csv")))
    FIG$fit_preds <- list()
  }
}

# Colour key: one bar per area from the youngest to the oldest age, and the marker shapes
fig_save_legend <- function() {
  ages <- seq(FIG$age_range[1], FIG$age_range[2], length.out = 60)
  key <- tidyr::expand_grid(location = c("apex", "base"), age = ages) |>
    mutate(colour = fig_age_colour(location, age), y = ifelse(location == "apex", 2, 1))
  step <- diff(ages[1:2])
  p <- ggplot(key) +
    geom_tile(aes(age, y, fill = colour), width = step * 1.02, height = 0.55) +
    geom_point(data = tibble::tibble(location = c("apex", "base"), y = c(2, 1)),
               aes(FIG$age_range[1] - 0.45, y, shape = location),
               fill = c(FIG$age_ramp$apex[5], FIG$age_ramp$base[5]), colour = "black",
               size = fig_size(FIG$med_pt), stroke = fig_stroke(FIG$med_edge_pt)) +
    scale_fill_identity() +
    scale_shape_manual(values = FIG$area_shape) +
    scale_y_continuous(breaks = c(2, 1), labels = c("apex", "base")) +
    scale_x_continuous(breaks = pretty(FIG$age_range)) +
    labs(x = "Age (weeks)", y = NULL) +
    fig_theme() +
    theme(panel.widths = unit(30, "mm"), panel.heights = unit(8, "mm"),
          axis.line.y = element_blank(), axis.ticks.y = element_blank())
  fig_save(p, "legend_area_age")
  # line key of the age-fit panels
  k <- tibble::tibble(y = c(2, 1), lt = c("solid", "22"),
                      lab = c("model fit, age slope p < 0.05", "model fit, age slope n.s."))
  p2 <- ggplot(k) +
    geom_rect(aes(xmin = 0, xmax = 1, ymin = y - 0.28, ymax = y + 0.28), fill = "#8C8C8C",
              alpha = FIG$fit_band_alpha) +
    geom_segment(aes(x = 0, xend = 1, y = y, yend = y, linetype = lt), colour = "#404040",
                 linewidth = fig_lw(FIG$fit_line_pt)) +
    geom_text(aes(x = 1.25, y = y, label = lab), hjust = 0, size = FIG$annot_pt / ggplot2::.pt,
              family = FIG$font) +
    annotate("text", x = 0, y = 0.25, hjust = 0, label = "band: 95 % CI", size = FIG$annot_pt / ggplot2::.pt,
             family = FIG$font) +
    scale_linetype_identity() +
    scale_x_continuous(limits = c(0, 7)) + scale_y_continuous(limits = c(0, 2.5)) +
    coord_cartesian(clip = "off") +
    fig_theme() +
    theme(panel.widths = unit(40, "mm"), panel.heights = unit(9, "mm"), axis.line = element_blank(),
          axis.ticks = element_blank(), axis.text = element_blank(), axis.title = element_blank())
  fig_save(p2, "legend_fit_lines")
}
