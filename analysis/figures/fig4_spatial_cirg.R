# =====================================================================
# fig4_spatial_color_20260819.R  —  fig4_spatial_color.R 업데이트판
#   CIRG 공간지도 4기간 (SSP5-8.5)
#   [20260819 변경 사항]
#   - 첫 패널(2021-2040)에 산맥 라벨 추가:
#       Taebaek Mountains (능선 축 -71도), Sobaek Mountains (58도)
#     * 라벨 각도/위치는 상위 10% CIRG 셀의 능선 축 회귀로 산출
#   - Results 서술용 면적 통계(area_share) 계산·출력 추가
#     (임계 CIRG 이상 국토 비율 및 면적, 기간별)
#   - 출력 파일명 *_labeled 로 변경 (기존 산출물 보존)
#   [이전 사양 유지]
#   - 범례 축소 + 우측상단 배치, 색 range 최대값 2.5, 축척바/축선 제거
# =====================================================================
source("D:/Climate_change_20260824/Figures/_common/00_setup_fig1.R")   # regions, terra, sf, theme_nf
suppressMessages({library(ggrepel); library(tidyr)})
OUT <- "D:/Climate_change_20260824/Figures/Fig4_Spatial_CIRG/output"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

SCN <- "SSP585"; CRS_M <- "EPSG:5179"
MAP_XLIM <- c(125.8, 129.8); MAP_YLIM <- c(34.2, 38.7)   # 제주 제외
RDIR <- "D:/Climate_change_20260824/04_CIRG/predicted_rasters"; PREFIX <- "CIRG"
period_years <- list("2021-2040"=2021:2040, "2041-2060"=2041:2060,
                     "2061-2080"=2061:2080, "2081-2100"=2081:2100)

aoi_vect <- function(crs) terra::project(
  terra::vect(terra::ext(MAP_XLIM[1],MAP_XLIM[2],MAP_YLIM[1],MAP_YLIM[2]), crs = "EPSG:4326"), crs)
agg_to <- function(r, target = 8e5) { f <- floor(sqrt(terra::ncell(r)/target))
  if (f > 1) terra::aggregate(r, fact = f, fun = "mean", na.rm = TRUE) else r }

# 기간 평균 래스터 -> 스택
pr <- lapply(period_years, function(yrs) {
  fs <- file.path(RDIR, sprintf("%s_%s_%d.tif", PREFIX, SCN, yrs)); fs <- fs[file.exists(fs)]
  terra::mean(terra::rast(fs)) })
st <- terra::rast(pr); names(st) <- names(period_years)
st <- terra::crop(st, aoi_vect(terra::crs(st)))
st <- terra::project(st, CRS_M, method = "bilinear")
st <- agg_to(st)

dfl <- as.data.frame(st, xy = TRUE, na.rm = TRUE) %>%
  tidyr::pivot_longer(-c(x, y), names_to = "lyr", values_to = "val") %>%
  mutate(lyr = factor(lyr, levels = names(period_years)))
xr <- range(dfl$x); yr <- range(dfl$y)

# ---------------------------------------------------------------------
# [추가] Results 서술용 면적 통계
#   임계 CIRG 이상을 유지하는 국토 비율(%)과 면적(km2)을 기간별로 출력
#   셀 면적은 투영 격자 해상도에서 자동 산출
# ---------------------------------------------------------------------
cell_km2 <- prod(terra::res(st)) / 1e6
area_share <- function(df, thr) {
  df |>
    dplyr::group_by(lyr) |>
    dplyr::summarise(share_pct = 100 * mean(val >= thr),
                     area_km2  = sum(val >= thr) * cell_km2,
                     .groups = "drop") |>
    dplyr::mutate(thr = thr, .before = 1)
}
stats_tbl <- dplyr::bind_rows(lapply(c(2.0, 1.6, 1.4, 1.2), area_share, df = dfl))
print(stats_tbl, n = Inf)
write.csv(stats_tbl, file.path(OUT, "Fig4_area_share_by_threshold.csv"), row.names = FALSE)

# 지점 좌표(투영)
SITES <- as.data.frame(sf::st_coordinates(
  sf::st_transform(sf::st_as_sf(regions, coords = c("lon","lat"), crs = 4326), CRS_M)))
SITES$Region <- regions$Region

# ---------------------------------------------------------------------
# [추가] 산맥 라벨 (2021-2040 첫 패널에만 표시)
#   위치·각도: 위도 8 km 구간별 상위 10% CIRG 셀 중앙값에 대한 축 회귀 결과
#   Taebaek: (128.61E, 37.67N) -71도 / Sobaek: (128.05E, 36.56N) 58도
# ---------------------------------------------------------------------
RANGES <- data.frame(
  label = c("Taebaek Mountains", "Sobaek Mountains"),
  lon   = c(128.61, 128.05),
  lat   = c(37.67,  36.56),
  angle = c(-71, 58)
)
RANGES_p <- as.data.frame(sf::st_coordinates(
  sf::st_transform(sf::st_as_sf(RANGES, coords = c("lon","lat"), crs = 4326), CRS_M)))
RANGES_p$label <- RANGES$label
RANGES_p$angle <- RANGES$angle
RANGES_p$lyr   <- factor("2021-2040", levels = names(period_years))

p4 <- ggplot(dfl, aes(x, y, fill = val)) +
  geom_raster(interpolate = TRUE) +
  facet_wrap(~ lyr, ncol = 4) +
  geom_point(data = SITES, aes(X, Y), inherit.aes = FALSE,
             shape = 21, fill = "white", colour = "black", size = 0.9, stroke = 0.25) +
  ggrepel::geom_text_repel(data = SITES, aes(X, Y, label = Region), inherit.aes = FALSE,
    size = 1.9, colour = "white", bg.color = "black", bg.r = 0.12,
    segment.colour = NA, min.segment.length = Inf, box.padding = 0.3, max.overlaps = Inf, seed = 1) +
  # [추가] 산맥 라벨 레이어 -----------------------------------------------
  ggrepel::geom_text_repel(
    data = RANGES_p, aes(X, Y, label = label, angle = angle), inherit.aes = FALSE,
    family = "Arial", fontface = "italic", size = 2.1,
    colour = "white", bg.color = "black", bg.r = 0.10,
    force = 0, force_pull = 1e6, min.segment.length = Inf,
    segment.colour = NA, box.padding = 0, max.overlaps = Inf, seed = 1) +
  # -----------------------------------------------------------------------
  scale_fill_viridis_c(option = "magma", direction = -1, limits = c(0.8, 2.2),
                       oob = scales::squish, na.value = "transparent",
                       name = "Estimated\nfruit color\n(CIRG)",
                       guide = guide_colourbar(barwidth = unit(3, "mm"), barheight = unit(20, "mm"),
                                               ticks = TRUE, draw.ulim = TRUE, draw.llim = TRUE)) +
  coord_equal(expand = FALSE, clip = "off") +
  theme_bw(base_size = 7, base_family = "Arial") +
  theme(axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
        axis.line = element_blank(), panel.border = element_blank(), panel.grid = element_blank(),
        strip.background = element_blank(), strip.text = element_text(size = 7, face = "bold"),
        legend.position = "right", legend.justification = "top",   # 패널 밖 우측상단(겹침 방지)
        legend.title = element_text(size = 5, lineheight = 0.85), legend.text = element_text(size = 4.6),
        legend.margin = margin(1,1,1,1), plot.margin = margin(3,2,3,3))

ggsave(file.path(OUT, "Fig4_spatial_color_labeled.png"), p4, width = 180, height = 72, units = "mm",
       dpi = 600, device = ragg::agg_png, bg = "white")
ggsave(file.path(OUT, "Fig4_spatial_color_labeled.tif"), p4, width = 180, height = 72, units = "mm",
       dpi = 600, device = ragg::agg_tiff, compression = "lzw", bg = "white")
message("fig4_spatial_color_20260819.R done.")
