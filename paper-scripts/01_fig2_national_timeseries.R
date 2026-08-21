# Fig2_national_timeseries
# Common figure rules for this project:
# - Use theme_bw().
# - Trait order:
#   Fruit color, Soluble solids content, Titratable acidity, Fruit firmness,
#   L/D ratio, Full bloom, Growing day length, Harvest date.
# - Scenario colors match the previous Nature Food figures.

suppressMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(patchwork)
  library(ragg)
})

BASE <- "D:/"
OUT <- file.path(BASE, "Fig2_national_timeseries")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

FONT <- "Arial"

ssp_codes <- c("SSP126", "SSP245", "SSP370", "SSP585")
ssp_labels <- c("SSP1-2.6", "SSP2-4.5", "SSP3-7.0", "SSP5-8.5")
names(ssp_labels) <- ssp_codes
ssp_colors <- c(
  SSP126 = "#173C66",
  SSP245 = "#F79420",
  SSP370 = "#E71D25",
  SSP585 = "#951B1E"
)

traits <- tibble::tribble(
  ~key,       ~label,                    ~unit,      ~csv,                                                                  ~mean_col,            ~sd_col,
  "CIRG",     "Fruit color",             "CIRG",     "D:/1-1/national_predictions_summary.csv",                             "mean_CIRG",          "sd_CIRG",
  "SSC",      "Soluble solids content",  "°Brix",    "D:/2-1/national_predictions_sugar_summary.csv",                       "mean_Sugar",         "sd_Sugar",
  "Acidity",  "Titratable acidity",      "% malic",  "D:/3_Acidity/national_predictions_acidity.csv",                       "mean_Acidity",       "sd_Acidity",
  "Firmness", "Fruit firmness",          "N/⌀11mm",  "D:/4-1/national_predictions_firmness.csv",                            "mean_Firmness",      "sd_Firmness",
  "LD",       "L/D ratio",               "",         "D:/10_LD_ratio/national_predictions_ld_ratio.csv",                    "mean_LDratio",       "sd_LDratio",
  "Bloom",    "Full bloom",              "DOY",      "D:/8_FullBloom/national_predictions_bloom.csv",                       "mean_Bloom_DOY",     "sd_Bloom_DOY",
  "GDL",      "Growing day length",      "days",     "D:/6-1/national_predictions_GDL_v4.csv",                              "mean_GDL",           "sd_GDL",
  "Harvest",  "Harvest date",            "DOY",      "D:/8_FullBloom/harvest_bloomGDL/national_predictions_harvest_bloomGDL.csv", "mean_Harvest_DOY", "sd_Harvest_DOY"
)

theme_nf_bw <- function(base_size = 7) {
  theme_bw(base_size = base_size, base_family = FONT) +
    theme(
      panel.border = element_rect(linewidth = 0.35, colour = "black"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(linewidth = 0.25, colour = "grey88"),
      axis.ticks = element_line(linewidth = 0.3),
      axis.text = element_text(size = base_size - 1, colour = "black"),
      axis.title = element_text(size = base_size),
      plot.tag = element_text(size = 8, face = "bold"),
      legend.title = element_text(size = base_size),
      legend.text = element_text(size = base_size - 1),
      legend.key.height = unit(3.0, "mm"),
      legend.key.width = unit(5.0, "mm")
    )
}

unit_suffix <- function(unit) {
  if (is.na(unit) || unit == "") "" else sprintf(" (%s)", unit)
}

read_trait <- function(tr) {
  if (!file.exists(tr$csv)) stop("Missing input CSV: ", tr$csv)
  d <- read_csv(tr$csv, show_col_types = FALSE)
  required <- c("Year", "Scenario", tr$mean_col, tr$sd_col)
  missing <- setdiff(required, names(d))
  if (length(missing)) stop("Missing columns in ", tr$csv, ": ", paste(missing, collapse = ", "))

  d |>
    transmute(
      key = tr$key,
      label = tr$label,
      unit = tr$unit,
      panel_y = paste0(tr$label, unit_suffix(tr$unit)),
      Year = Year,
      Scenario = factor(Scenario, levels = ssp_codes),
      mean = .data[[tr$mean_col]],
      sd = .data[[tr$sd_col]]
    ) |>
    filter(!is.na(Scenario), is.finite(Year), is.finite(mean))
}

panel_national <- function(d) {
  y_label <- unique(d$panel_y)

  ggplot(d, aes(Year, mean, colour = Scenario, fill = Scenario)) +
    geom_ribbon(aes(ymin = mean - sd, ymax = mean + sd), colour = NA, alpha = 0.10) +
    geom_line(alpha = 0.18, linewidth = 0.25) +
    geom_smooth(method = "loess", span = 0.35, se = FALSE, linewidth = 0.8) +
    scale_colour_manual(values = ssp_colors, breaks = ssp_codes, labels = ssp_labels, name = "Scenario") +
    scale_fill_manual(values = ssp_colors, breaks = ssp_codes, labels = ssp_labels, name = "Scenario") +
    scale_x_continuous(breaks = seq(2020, 2100, 20), limits = c(2021, 2100), expand = expansion(mult = c(0.01, 0.01))) +
    labs(x = "Year", y = y_label) +
    theme_nf_bw()
}

national <- bind_rows(lapply(seq_len(nrow(traits)), function(i) read_trait(traits[i, ])))
write_csv(national, file.path(OUT, "Fig2_national_timeseries_data.csv"))

plots <- lapply(traits$key, function(k) panel_national(filter(national, key == k)))

fig <- wrap_plots(plots, ncol = 4, guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(
    legend.position = "bottom",
    legend.margin = margin(t = 1, b = 0),
    legend.box.margin = margin(t = 0, b = 0)
  )

png_file <- file.path(OUT, "Fig2_national_timeseries.png")
tif_file <- file.path(OUT, "Fig2_national_timeseries.tif")

ggsave(
  png_file, fig,
  width = 190, height = 105, units = "mm", dpi = 900,
  device = ragg::agg_png
)
ggsave(
  tif_file, fig,
  width = 190, height = 105, units = "mm", dpi = 900,
  device = ragg::agg_tiff, compression = "lzw"
)

message("Saved: ", png_file)
message("Saved: ", tif_file)
