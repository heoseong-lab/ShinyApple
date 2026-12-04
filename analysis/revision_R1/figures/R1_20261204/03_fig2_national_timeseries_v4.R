# =====================================================================
# 03_fig2_national_timeseries_v4.R  —  Nature Food Fig.2 (v4 재작성)
#   D:/Climate_change_20260824/Figures/Fig2_National_Timeseries/01_fig2_national_timeseries.R 을 기반으로 하며 달라진 점:
#   [v4-1] 경로 상수를 00_setup_v4.R 에서 읽음 (OUT = 새 폴더)
#   [v4-2] g (GDL) 는 GDL_CSV, h (Harvest) 는 만개 + GDL(v4) 산출물 HARVEST_CSV
#   나머지(형질 순서, theme_bw, IPCC 색, LOESS 추세, 900 dpi)는 동일
# Common figure rules for this project:
# - Use theme_bw().
# - Trait order:
#   Fruit color, Soluble solids content, Titratable acidity, Fruit firmness,
#   L/D ratio, Full bloom, Growing day length, Harvest date.
# - Scenario colors match the previous Nature Food figures.
# =====================================================================
V4_DIR <- Sys.getenv("APPLE_R1_DIR", "H:/Climate_change_20260824/Figures/R1_20261204")   # 폴더를 옮기면 이 줄만 수정
setwd(V4_DIR)
source("00_setup_v4.R")
suppressMessages({ library(ggplot2); library(dplyr); library(readr); library(patchwork); library(ragg) })
check_inputs_v4(need_harvest = TRUE)
if (!file.exists(HARVEST_CSV)) stop("수확 CSV가 없습니다: ", HARVEST_CSV, "\n01_harvest_bloomGDL_v4.R 을 먼저 실행하십시오.")

OUT <- OUTDIR

traits <- tibble::tribble(
  ~key,       ~label,                    ~unit,      ~csv,                                                      ~mean_col,            ~sd_col,
  "CIRG",     "Fruit color",             "CIRG",     file.path(BASE, "04_CIRG/national_predictions_summary.csv"),   "mean_CIRG",          "sd_CIRG",
  "SSC",      "Soluble solids content",  "°Brix",    file.path(BASE, "05_SSC/national_predictions_sugar_summary.csv"), "mean_Sugar",     "sd_Sugar",
  "Acidity",  "Titratable acidity",      "% malic",  file.path(BASE, "06_Acidity/national_predictions_acidity.csv"), "mean_Acidity",   "sd_Acidity",
  "Firmness", "Fruit firmness",          "N/⌀11mm",  file.path(BASE, "07_Firmness/national_predictions_firmness.csv"),  "mean_Firmness",      "sd_Firmness",
  "LD",       "L/D ratio",               "",         file.path(BASE, "08_LD_ratio/national_predictions_ld_ratio.csv"), "mean_LDratio", "sd_LDratio",
  "Bloom",    "Full bloom",              "DOY",      BLOOM_CSV,                                                 "mean_Bloom_DOY",     "sd_Bloom_DOY",
  "GDL",      "Growing day length",      "days",     GDL_CSV,                                                   "mean_GDL",           "sd_GDL",
  "Harvest",  "Harvest date",            "DOY",      HARVEST_CSV,                                               "mean_Harvest_DOY",   "sd_Harvest_DOY"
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

unit_suffix <- function(unit) if (is.na(unit) || unit == "") "" else sprintf(" (%s)", unit)

read_trait <- function(tr) {
  if (!file.exists(tr$csv)) stop("Missing input CSV: ", tr$csv)
  d <- read_csv(tr$csv, show_col_types = FALSE)
  required <- c("Year", "Scenario", tr$mean_col, tr$sd_col)
  missing <- setdiff(required, names(d))
  if (length(missing)) stop("Missing columns in ", tr$csv, ": ", paste(missing, collapse = ", "))
  d |>
    transmute(key = tr$key, label = tr$label, unit = tr$unit,
              panel_y = paste0(tr$label, unit_suffix(tr$unit)),
              Year = Year, Scenario = factor(Scenario, levels = ssp_codes),
              mean = .data[[tr$mean_col]], sd = .data[[tr$sd_col]]) |>
    filter(!is.na(Scenario), is.finite(Year), is.finite(mean))
}

panel_national <- function(d) {
  y_label <- unique(d$panel_y)
  ggplot(d, aes(Year, mean, colour = Scenario, fill = Scenario)) +
    geom_ribbon(aes(ymin = mean - sd, ymax = mean + sd), colour = NA, alpha = 0.10) +
    geom_line(alpha = 0.18, linewidth = 0.25) +
    geom_smooth(method = "loess", span = 0.35, se = FALSE, linewidth = 0.8, formula = y ~ x) +
    scale_colour_manual(values = ssp_colors, breaks = ssp_codes, labels = ssp_labels, name = "Scenario") +
    scale_fill_manual(values = ssp_colors, breaks = ssp_codes, labels = ssp_labels, name = "Scenario") +
    scale_x_continuous(breaks = seq(2020, 2100, 20), limits = c(2021, 2100), expand = expansion(mult = c(0.01, 0.01))) +
    labs(x = "Year", y = y_label) +
    theme_nf_bw()
}

national <- bind_rows(lapply(seq_len(nrow(traits)), function(i) read_trait(traits[i, ])))
write_csv(national, file.path(OUT, "Fig2_national_timeseries_data_v4.csv"))

plots <- lapply(traits$key, function(k) panel_national(filter(national, key == k)))

fig <- wrap_plots(plots, ncol = 4, guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(legend.position = "bottom",
        legend.margin = margin(t = 1, b = 0),
        legend.box.margin = margin(t = 0, b = 0))

png_file <- file.path(OUT, "Fig2_national_timeseries_v4.png")
tif_file <- file.path(OUT, "Fig2_national_timeseries_v4.tif")
ggsave(png_file, fig, width = 190, height = 105, units = "mm", dpi = 900, device = ragg::agg_png, bg = "white")
ggsave(tif_file, fig, width = 190, height = 105, units = "mm", dpi = 900, device = ragg::agg_tiff, compression = "lzw", bg = "white")

# 콘솔 점검: 형질별 기간평균 세기말 변화 (원고 Results 대조용)
chk <- national %>%
  mutate(Period = cut(Year, c(2020, 2040, 2060, 2080, 2100),
                      labels = c("2021-2040", "2041-2060", "2061-2080", "2081-2100"))) %>%
  group_by(key, Scenario, Period) %>% summarise(m = mean(mean), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = Period, values_from = m) %>%
  mutate(change = `2081-2100` - `2021-2040`, pct = 100 * change / `2021-2040`)
print(as.data.frame(chk), digits = 4)
write_csv(chk, file.path(OUT, "Fig2_period_changes_v4.csv"))

message("Saved: ", png_file)
message("Saved: ", tif_file)
message("03_fig2_national_timeseries_v4.R done.")
