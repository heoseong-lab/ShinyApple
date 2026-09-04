# =====================================================================
# 04_fig6_delta_6panel_v4.R  —  원고 Fig. 6: SSP5-8.5 세기말 변화 지도 6패널 (v4 재작성)
#   D:/Climate_change_20260824/Figures/Fig6_Delta_6panel/10_delta_6panel_fig5.R 을 기반으로 하며 달라진 점:
#   [v4-1] 공통 설정을 00_setup_v4.R 에서 읽음 (OUT = 새 폴더)
#   [v4-2] e (GDL) 는 6-1/predicted_rasters_v4, f (Harvest) 는 harvest_bloomGDL_v4 래스터
#   [v4-3] 패널별 변화량의 분위수(5/25/50/75/95%)와 범위를 CSV 로 저장 → Results 문장용
#   Order: SSC, titratable acidity, L/D ratio, full bloom, growing day length, harvest date
# =====================================================================
V4_DIR <- "D:/Climate_change_20260824/Figures/Figures_v4"   # 폴더를 옮기면 이 줄만 수정
setwd(V4_DIR)
source("00_setup_v4.R")
suppressMessages({ library(ggplot2); library(dplyr); library(terra); library(sf)
                   library(ggrepel); library(patchwork); library(scales); library(ragg) })
check_inputs_v4(need_harvest = TRUE)

OUT <- OUTDIR
CRS_M <- "EPSG:5179"
MAP_XLIM <- c(125.8, 129.8)
MAP_YLIM <- c(34.2, 38.7)
MAP_TARGET_CELLS <- 8e5
SCN <- "SSP585"
BASE_YRS_SEQ <- 2021:2040
END_YRS_SEQ  <- 2081:2100

aoi_vect <- function(crs) {
  terra::project(terra::vect(terra::ext(MAP_XLIM[1], MAP_XLIM[2], MAP_YLIM[1], MAP_YLIM[2]),
                             crs = "EPSG:4326"), crs)
}
agg_to <- function(r, target = MAP_TARGET_CELLS) {
  f <- floor(sqrt(terra::ncell(r) / target))
  if (f > 1) terra::aggregate(r, fact = f, fun = "mean", na.rm = TRUE) else r
}
prep_metric <- function(r) {
  r |> terra::crop(aoi_vect(terra::crs(r))) |> terra::project(CRS_M, method = "bilinear") |> agg_to()
}
period_files <- function(dir, prefix, scn, yrs) {
  if (!dir.exists(dir)) return(character(0))
  pat <- paste0("^", prefix, "_", scn, "_(", paste(yrs, collapse = "|"), ")(_alt.*)?\\.tif$")
  list.files(dir, pattern = pat, full.names = TRUE)
}
period_mean <- function(dir, prefix, scn, yrs) {
  fs <- period_files(dir, prefix, scn, yrs)
  if (!length(fs)) return(NULL)
  terra::mean(terra::rast(fs))
}

SITES <- as.data.frame(sf::st_coordinates(
  sf::st_transform(sf::st_as_sf(regions, coords = c("lon", "lat"), crs = 4326), CRS_M)))
SITES$Region <- regions$Region

legend_title <- function(label, unit) {
  if (nzchar(unit)) sprintf("\u0394 %s\n(%s)", label, unit) else sprintf("\u0394 %s", label)
}
placeholder <- function(label) {
  ggplot() + annotate("text", x = 0, y = 0, size = 2.4, label = paste0(label, "\n(rasters not found)")) +
    theme_void(base_family = FONT)
}

DELTA_STATS <- list()   # [v4-3]

build_panel <- function(dir, prefix, label, unit, key) {
  base <- period_mean(dir, prefix, SCN, BASE_YRS_SEQ)
  endp <- period_mean(dir, prefix, SCN, END_YRS_SEQ)
  if (is.null(base) || is.null(endp)) {
    message("rasters not found: ", label, " (", dir, ")")
    return(placeholder(label))
  }
  n_base <- length(period_files(dir, prefix, SCN, BASE_YRS_SEQ))
  n_end  <- length(period_files(dir, prefix, SCN, END_YRS_SEQ))
  dr <- prep_metric(endp - base)
  dd <- as.data.frame(dr, xy = TRUE, na.rm = TRUE)
  names(dd)[3] <- "val"
  v <- dd$val
  q <- quantile(v, c(0.05, 0.25, 0.5, 0.75, 0.95), na.rm = TRUE)
  DELTA_STATS[[key]] <<- data.frame(
    panel = key, label = gsub("\n", " ", label), unit = unit, n_cells = length(v),
    n_base_years = n_base, n_end_years = n_end,
    mean = mean(v, na.rm = TRUE), min = min(v, na.rm = TRUE),
    q05 = q[[1]], q25 = q[[2]], q50 = q[[3]], q75 = q[[4]], q95 = q[[5]], max = max(v, na.rm = TRUE),
    share_negative_pct = 100 * mean(v < 0, na.rm = TRUE))
  lims <- if (mean(v < 0, na.rm = TRUE) >= 0.5) c(min(v, na.rm = TRUE), 0) else c(0, max(v, na.rm = TRUE))

  ggplot(dd, aes(x, y, fill = val)) +
    geom_raster(interpolate = TRUE) +
    scale_fill_gradient2(
      low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
      limits = lims, oob = scales::squish, na.value = "transparent",
      name = legend_title(label, unit),
      guide = guide_colourbar(barwidth = unit(3, "mm"), barheight = unit(20, "mm"),
                              ticks = TRUE, draw.ulim = TRUE, draw.llim = TRUE)) +
    coord_equal(expand = FALSE, clip = "off") +
    theme_bw(base_size = 7, base_family = FONT) +
    theme(axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
          axis.line = element_blank(), panel.border = element_blank(), panel.grid = element_blank(),
          legend.position = "right", legend.justification = "top",
          legend.title = element_text(size = 5, lineheight = 0.85), legend.text = element_text(size = 4.6),
          legend.margin = margin(1, 1, 1, 1), plot.margin = margin(3, 2, 3, 3))
}

# [v4-2] 입력 래스터 폴더 (a-d 는 기존과 동일, e-f 는 v4)
spec <- list(
  list(file.path(BASE, "05_SSC/predicted_rasters_sugar"),  "Sugar",       "Soluble solids\ncontent", "\u00B0Brix", "a_SSC"),
  list(file.path(BASE, "06_Acidity/predicted_rasters"),  "Acidity",     "Titratable\nacidity",     "% malic",    "b_Acidity"),
  list(file.path(BASE, "08_LD_ratio/predicted_rasters"),"LDratio",     "L/D\nratio",              "",           "c_LDratio"),
  list(BLOOM_RASTER_DIR,                                "BloomDOY",    "Full\nbloom",             "DOY",        "d_Bloom"),
  list(GDL_RASTER_DIR,                                  "GDL",         "Growing day\nlength",     "days",       "e_GDL"),
  list(HARVEST_RASTER_DIR,                              "HarvestDOYg", "Harvest\ndate",           "DOY",        "f_Harvest")
)

panels <- lapply(spec, function(x) build_panel(x[[1]], x[[2]], x[[3]], x[[4]], x[[5]]))

fig <- patchwork::wrap_plots(panels, nrow = 2, ncol = 3) +
  patchwork::plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 8, face = "bold", family = FONT))

ggsave(file.path(OUT, "Fig6_delta_6panel_SSP585_v4.png"), fig, width = 180, height = 120, units = "mm",
       dpi = 600, device = ragg::agg_png, bg = "white")
ggsave(file.path(OUT, "Fig6_delta_6panel_SSP585_v4.tif"), fig, width = 180, height = 120, units = "mm",
       dpi = 600, device = ragg::agg_tiff, compression = "lzw", bg = "white")

# [v4-3] 패널별 변화량 요약 (Results 의 Fig. 6 서술 수치)
stats <- bind_rows(DELTA_STATS)
if (nrow(stats)) {
  cat("\n[Fig. 6 변화량 요약: 2081-2100 - 2021-2040, SSP5-8.5, 본토 격자]\n")
  print(stats %>% mutate(across(where(is.numeric), ~ round(.x, 3))), row.names = FALSE)
  write.csv(stats, file.path(OUT, "Fig6_delta_quantiles_v4.csv"), row.names = FALSE)
}
message("04_fig6_delta_6panel_v4.R done.")
