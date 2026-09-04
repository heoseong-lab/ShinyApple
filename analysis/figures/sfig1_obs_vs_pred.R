# =====================================================================
# 02_fig_obs_vs_pred_2x4_noharvest.R  —  Supplementary Fig. 1 (관측 대 예측)
# ---------------------------------------------------------------------
# 01_fig_obs_vs_pred_2x4_corrected.R (2026-06-30) 기반, 2026-08-24 수정판.
# 달라진 점:
#   (1) Harvest date 패널(h) 제거. 본문 Methods가 "수확일은 별도로 모델링하지
#       않았다(만개 + GDL의 합)"로 확정되어, 합성값의 산점도 패널을 빼고
#       구성 요소인 Full bloom(f)과 GDL(g)만 남긴다. 패널 문자 a-g는 불변.
#   (2) 입력 경로를 재구성 폴더(D:/Climate_change_20260824)로 변경.
#       DEM은 00_Common에 1부만 있으므로 그 경로를 읽는다.
#   (3) 01 판의 OUT 폴더명 오타(D:/Fig_ObsPred_... 로 저장되던 것)를
#       실제 폴더로 교정.
#   (4) 2x4 격자는 유지하고, 비게 된 여덟 번째 칸에 공용 범례를 배치.
# 출력: output/Fig_obs_vs_pred_2x4_noharvest.png / .tif (900 dpi)
#       output/obs_pred_metrics_noharvest.csv, obs_pred_points_noharvest.csv
# =====================================================================

suppressMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(tidyr)
  library(lubridate)
  library(mgcv)
  library(patchwork)
  library(ragg)
  library(sf)
  library(terra)
})

BASE <- "D:/Climate_change_20260824/"                     # 재구성 프로젝트 루트
SUPP <- "D:/supplementary_Fig_ObsPred_2x4_corrected_20260630"
OUT  <- file.path(SUPP, "output")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

DEM_PATH <- file.path(BASE, "00_Common", "Korea90m_GRS80.img")

FONT <- "Arial"
region_lv <- c(
  "Cheongsong", "Chungju", "Geochang", "Gunwi",
  "Hwaseong", "Jangsu", "Pocheon", "Yeongju"
)

theme_nf <- function(base = 7) {
  theme_bw(base_size = base, base_family = FONT) +
    theme(
      axis.ticks = element_line(linewidth = 0.3),
      panel.border = element_rect(linewidth = 0.4),
      panel.grid.minor = element_blank(),
      axis.text = element_text(size = base - 1.5, colour = "black"),
      axis.title = element_text(size = base - 2),
      plot.tag = element_text(size = 8, face = "bold"),
      legend.title = element_text(size = base),
      legend.text = element_text(size = base - 1)
    )
}

trait_dir <- function(folder) file.path(BASE, folder)

clean_by_cooks <- function(d, response, predictor = "avg_temp") {
  d$Region <- factor(d$Region)
  form <- as.formula(paste(response, "~", predictor))
  fit <- lm(form, data = d)
  outliers <- which(cooks.distance(fit) > 4 / nrow(d))
  if (length(outliers)) d <- d[-outliers, , drop = FALSE]
  d$Region <- factor(d$Region)
  d
}

safe_predict <- function(mod, d, exclude_region = FALSE) {
  if (exclude_region) {
    as.numeric(predict(mod, newdata = d, exclude = "s(Region)"))
  } else {
    as.numeric(predict(mod, newdata = d))
  }
}

metric_values <- function(obs_metric, pred_marg_metric, pred_cond_metric,
                          obs_plot, pred_plot) {
  ok_metric <- is.finite(obs_metric) & is.finite(pred_marg_metric) & is.finite(pred_cond_metric)
  ok_plot <- is.finite(obs_plot) & is.finite(pred_plot)
  sst <- sum((obs_metric[ok_metric] - mean(obs_metric[ok_metric]))^2)
  tibble(
    R2m = 1 - sum((obs_metric[ok_metric] - pred_marg_metric[ok_metric])^2) / sst,
    R2c = 1 - sum((obs_metric[ok_metric] - pred_cond_metric[ok_metric])^2) / sst,
    R2 = cor(obs_plot[ok_plot], pred_plot[ok_plot])^2,
    RMSE = sqrt(mean((obs_plot[ok_plot] - pred_plot[ok_plot])^2))
  )
}

read_gam <- function(folder, pattern) {
  rds <- list.files(trait_dir(folder), pattern = pattern, full.names = TRUE)
  if (!length(rds)) stop("Model RDS not found in ", folder, " using pattern ", pattern)
  mod <- readRDS(rds[1])
  if (is.list(mod) && !is.null(mod$gam)) mod <- mod$gam
  mod
}

standard_trait <- function(folder, csv, model_pattern, obs_col, response_for_cooks,
                           key, name, unit, metric_col = obs_col,
                           log_model = FALSE) {
  d <- read_csv(file.path(trait_dir(folder), csv), show_col_types = FALSE)
  d <- clean_by_cooks(d, response_for_cooks)
  mod <- read_gam(folder, model_pattern)

  pred_marg <- safe_predict(mod, d, exclude_region = TRUE)
  pred_cond <- safe_predict(mod, d, exclude_region = FALSE)

  obs_metric <- d[[metric_col]]
  pred_marg_metric <- pred_marg
  pred_cond_metric <- pred_cond

  if (log_model) {
    obs_plot <- d[[obs_col]]
    pred_plot <- exp(pred_cond)
    pred_marg_plot <- exp(pred_marg)
  } else {
    obs_plot <- d[[obs_col]]
    pred_plot <- pred_cond
    pred_marg_plot <- pred_marg
  }

  op <- tibble(
    key = key,
    name = name,
    unit = unit,
    Region = factor(d$Region, levels = region_lv),
    Year = if ("Year" %in% names(d)) d$Year else NA_integer_,
    Observed = as.numeric(obs_plot),
    Marg = as.numeric(pred_marg_plot),
    Cond = as.numeric(pred_plot),
    Observed_metric = as.numeric(obs_metric),
    Marg_metric = as.numeric(pred_marg_metric),
    Cond_metric = as.numeric(pred_cond_metric)
  ) |>
    filter(is.finite(Observed), is.finite(Cond), is.finite(Marg))

  mt <- metric_values(
    op$Observed_metric, op$Marg_metric, op$Cond_metric,
    op$Observed, op$Cond
  ) |>
    mutate(key = key, name = name, unit = unit, n = nrow(op), .before = 1)

  list(op = op, metrics = mt)
}

full_bloom_trait <- function() {
  data_dir <- trait_dir("01_Bloom")
  bloom_win <- 32:100
  gdd_base <- 5

  apple <- read.csv(file.path(BASE, "00_Common", "apple_fruit_quality.csv"), check.names = FALSE)
  names(apple) <- make.names(names(apple))
  apple <- apple |>
    mutate(
      Full.bloom = as.Date(Full.bloom),
      Year = lubridate::year(Full.bloom),
      Bloom_DOY = lubridate::yday(Full.bloom)
    ) |>
    filter(!is.na(Bloom_DOY))

  weather <- read.csv(file.path(BASE, "00_Common", "weather_data_all_v4.csv")) |>
    mutate(date = as.Date(date), Year = lubridate::year(date), DOY = lubridate::yday(date))

  regions <- data.frame(
    Region = c("Gunwi", "Cheongsong", "Yeongju", "Jangsu", "Geochang", "Chungju", "Pocheon", "Hwaseong"),
    lon = c(128.57, 129.16, 128.62, 127.52, 127.91, 127.99, 127.20, 126.82),
    lat = c(36.24, 36.43, 36.81, 35.65, 35.67, 36.97, 38.11, 37.20)
  )

  dem <- rast(DEM_PATH)
  pts <- st_as_sf(regions, coords = c("lon", "lat"), crs = 4326)
  regions$elevation <- tryCatch(
    terra::extract(dem, vect(st_transform(pts, crs(dem))))[, 2],
    error = function(e) c(90, 635, 135, 419, 220, 148, 217, 46)
  )

  pre <- weather |>
    filter(DOY %in% bloom_win) |>
    group_by(Region, Year) |>
    summarise(
      pre_avg_temp = mean(avg_temp, na.rm = TRUE),
      pre_max_temp = mean(max_temp, na.rm = TRUE),
      pre_min_temp = mean(min_temp, na.rm = TRUE),
      pre_gdd = sum(pmax((max_temp + min_temp) / 2 - gdd_base, 0), na.rm = TRUE),
      pre_solar = mean(solar_radiation, na.rm = TRUE),
      .groups = "drop"
    )

  indep_vars <- c("pre_avg_temp", "pre_max_temp", "pre_min_temp", "pre_gdd", "pre_solar", "elevation")
  model_data <- apple |>
    select(Region, Year, Bloom_DOY) |>
    inner_join(pre, by = c("Region", "Year")) |>
    left_join(regions, by = "Region") |>
    drop_na(Bloom_DOY, all_of(indep_vars), lon, lat)
  model_data$Region <- factor(model_data$Region)

  md_s <- model_data
  for (v in indep_vars) {
    md_s[[v]] <- (model_data[[v]] - mean(model_data[[v]])) / sd(model_data[[v]])
  }

  form <- as.formula(paste0(
    "Bloom_DOY ~ ", paste0("s(", indep_vars, ", k = 4)", collapse = " + "),
    " + s(lon, lat, k = 8) + s(Region, bs = 're')"
  ))
  mod <- gam(form, data = md_s, method = "REML", select = TRUE)

  pred_marg <- as.numeric(predict(mod, newdata = md_s, exclude = "s(Region)"))
  pred_cond <- as.numeric(predict(mod, newdata = md_s))

  op <- tibble(
    key = "Bloom",
    name = "Full bloom",
    unit = "DOY",
    Region = factor(model_data$Region, levels = region_lv),
    Year = model_data$Year,
    Observed = as.numeric(model_data$Bloom_DOY),
    Marg = pred_marg,
    Cond = pred_cond,
    Observed_metric = as.numeric(model_data$Bloom_DOY),
    Marg_metric = pred_marg,
    Cond_metric = pred_cond
  )

  mt <- metric_values(op$Observed_metric, op$Marg_metric, op$Cond_metric, op$Observed, op$Cond) |>
    mutate(key = "Bloom", name = "Full bloom", unit = "DOY", n = nrow(op), .before = 1)

  list(op = op, metrics = mt, model_data_scaled = md_s)
}

panel_scatter <- function(spec) {
  op <- spec$op
  mt <- spec$metrics
  lab <- sprintf(
    "R2m = %.3f\nR2c = %.3f\nR2 = %.3f\nRMSE = %.3g",
    mt$R2m, mt$R2c, mt$R2, mt$RMSE
  )
  rng <- range(c(op$Observed, op$Cond), na.rm = TRUE)
  unit_suffix <- if (is.na(mt$unit) || mt$unit == "") "" else sprintf(" (%s)", mt$unit)

  display_name <- gsub("l/d", "L/D", tolower(mt$name), fixed = TRUE)

  ggplot(op, aes(Observed, Cond)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.3) +
    geom_point(aes(fill = Region), shape = 21, size = 1.4, stroke = 0.2, colour = "grey20", alpha = 0.9) +
    annotate(
      "text", x = rng[1], y = rng[2], hjust = 0, vjust = 1.05,
      label = lab, size = 1.9, lineheight = 0.95
    ) +
    scale_fill_brewer(palette = "Set2", name = "Region", drop = FALSE) +
    labs(
      x = sprintf("Observed %s%s", display_name, unit_suffix),
      y = sprintf("Predicted %s%s", display_name, unit_suffix)
    ) +
    theme_nf()
}

specs <- list()
specs$CIRG <- standard_trait(
  "04_CIRG", "apple_quality_with_weather_available.csv", "best_.*gamm.*\\.rds$",
  "CIRG", "CIRG", "CIRG", "Fruit color", "CIRG"
)
specs$SSC <- standard_trait(
  "05_SSC", "apple_sugar_with_weather_available.csv", "best_.*gamm.*\\.rds$",
  "Sugar.content", "Sugar.content", "SSC", "Soluble solids content", "°Brix"
)
specs$Acidity <- standard_trait(
  "06_Acidity", "apple_acidity_with_weather.csv", "best_.*gamm.*\\.rds$",
  "Acidity", "Acidity", "Acidity", "Titratable acidity", "% malic"
)
specs$Firmness <- standard_trait(
  "07_Firmness", "apple_firmness_with_weather.csv", "best_.*gamm.*\\.rds$",
  "Firmness", "Firmness", "Firmness", "Fruit firmness", "N/⌀11mm"
)
specs$LD <- standard_trait(
  "08_LD_ratio", "apple_ld_ratio_with_weather.csv", "best_.*gamm.*\\.rds$",
  "LD.ratio", "LD.ratio", "LD", "L/D ratio", ""
)
specs$Bloom <- full_bloom_trait()
specs$GDL <- standard_trait(
  "02_GDL", "apple_gdl_with_weather_v4.csv", "best_.*gamm.*\\.rds$",
  "GDL", "log_GDL", "GDL", "Growing day length", "days",
  metric_col = "log_GDL", log_model = TRUE
)

# Harvest 패널은 두지 않는다. 수확일은 별도 모델이 아니라 만개(f) + GDL(g)의
# 합으로 정의되므로(본문 Methods), 관측 대 예측 검증은 구성 요소 두 패널로 충분하다.

ordered_specs <- specs[c("CIRG", "SSC", "Acidity", "Firmness", "LD", "Bloom", "GDL")]

metrics <- bind_rows(lapply(ordered_specs, `[[`, "metrics"))
points <- bind_rows(lapply(ordered_specs, `[[`, "op"))

write_csv(metrics, file.path(OUT, "obs_pred_metrics_noharvest.csv"))
write_csv(points, file.path(OUT, "obs_pred_points_noharvest.csv"))

# 7개 패널 + 여덟 번째 칸의 공용 범례로 2x4 격자를 유지한다.
fig <- patchwork::wrap_plots(
  c(lapply(ordered_specs, panel_scatter), list(patchwork::guide_area())),
  ncol = 4, guides = "collect"
) +
  patchwork::plot_annotation(tag_levels = "a") &
  theme(
    legend.key.height = unit(2.6, "mm"),
    legend.key.width = unit(2.6, "mm"),
    legend.spacing.y = unit(0, "mm"),
    legend.margin = margin(1, 1, 1, 1)
  )

png_file <- file.path(OUT, "Fig_obs_vs_pred_2x4_noharvest.png")
tif_file <- file.path(OUT, "Fig_obs_vs_pred_2x4_noharvest.tif")

agg_png(png_file, width = 190, height = 105, units = "mm", res = 900)
print(fig)
dev.off()

agg_tiff(tif_file, width = 190, height = 105, units = "mm", res = 900, compression = "lzw")
print(fig)
dev.off()

print(metrics)
message("No-harvest figure saved to: ", OUT)
