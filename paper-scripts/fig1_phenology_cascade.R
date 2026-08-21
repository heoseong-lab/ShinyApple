# =====================================================================
# fig1_phenology_cascade.R  —  Nature Food Fig.1
#   "Climate-driven phenology shift cascades into apple-quality change"
# ---------------------------------------------------------------------
#   a  Study orchards (n=8)  — 남한 DEM + 8개 과수원
#   b  Growing-season shift  — 만개->수확 달력 타임라인 (현재 vs 세기말, SSP5-8.5)
#   c  Late-century quality cascade — 형질별 세기말 %변화 (4개 SSP)
# =====================================================================
setwd("D:/Fig1_phenology_cascade")
source("00_setup_fig1.R")
cowplot::set_null_device(cowplot::png_null_device)

MAP_XLIM <- c(125.59, 129.91); MAP_YLIM <- c(33.0, 38.9)   # 본토 + 제주도 포함 확장

# =====================================================================
# panel a : 남한 외곽선(shp) + 8개 과수원 (배경 흰색, 색=고도)
# =====================================================================
# 남한 외곽선(shp)
suppressMessages(sf::sf_use_s2(FALSE))                          # 평면(GEOS) 연산: degenerate edge 회피
kor <- sf::st_read(file.path(BASE, "map", "ctprvn.shp"), quiet = TRUE)
if (is.na(sf::st_crs(kor))) kor <- sf::st_set_crs(kor, 5179)   # 한국 표준(가정), 단위 m
kor <- sf::st_make_valid(kor)
kor_outline <- kor |>
  sf::st_buffer(50) |> sf::st_union() |> sf::st_buffer(-50) |>  # 시·도 경계 봉합 → 외곽선
  sf::st_transform(4326)

# DEM (경위도) — 배경 음영. 바다(<0)=NA=흰색. 캐시 사용.
dem_cache <- file.path(OUTDIR, "dem_overview_ll_aligned.tif")
if (file.exists(dem_cache)) {
  dem <- terra::rast(dem_cache)
} else {
  dem0 <- terra::rast(file.path(trait_dir("1-1"), "Korea90m_GRS80.img"))
  aoi  <- terra::project(terra::vect(terra::ext(MAP_XLIM[1], MAP_XLIM[2], MAP_YLIM[1], MAP_YLIM[2]),
                                     crs = "EPSG:4326"), terra::crs(dem0))
  dem  <- terra::project(terra::crop(dem0, aoi), "EPSG:4326")
  f <- floor(sqrt(terra::ncell(dem) / 2e6)); if (f > 1) dem <- terra::aggregate(dem, f, "mean", na.rm = TRUE)
  dem[dem < 0] <- NA
  terra::writeRaster(dem, dem_cache, overwrite = TRUE)
}
names(dem) <- "elev"
dem[dem <= 0] <- NA          # 바다(0 m)도 NA -> 흰색 (음수만 제거하던 것 확장)
demdf <- as.data.frame(dem, xy = TRUE, na.rm = TRUE)
# 음영기복(hillshade): 경사/사면 -> 북서(315°) 40° 광원 그림자로 입체감 부여
slope  <- terra::terrain(dem, "slope",  unit = "radians")
aspect <- terra::terrain(dem, "aspect", unit = "radians")
hs <- terra::shade(slope, aspect, angle = 40, direction = 315); names(hs) <- "shade"
hsdf <- as.data.frame(hs, xy = TRUE, na.rm = TRUE)

# Nudge Hwaseong's label inland to avoid overlapping with coastline features (adjusted to be closer to point)
regions_nudged <- regions %>%
  mutate(
    nd_x = ifelse(Region == "Hwaseong", 0.32, 0),
    nd_y = ifelse(Region == "Hwaseong", 0.05, 0)
  )

pa <- ggplot() +
  geom_raster(data = demdf, aes(x, y, fill = elev), interpolate = TRUE) +
  scale_fill_gradient(low = "grey85", high = "grey30",                 # 저지대 grey85(흰 바다와 구분)
                      na.value = "white", guide = "none") +
  ggnewscale::new_scale_fill() +
  geom_raster(data = hsdf, aes(x, y, fill = shade), alpha = 0.5, interpolate = TRUE) +  # 음영기복 overlay
  scale_fill_gradient(low = "grey10", high = "white", na.value = NA, guide = "none") +
  geom_sf(data = kor_outline, fill = NA, colour = "grey35", linewidth = 0.2) +   # 외곽선 얇게
  ggnewscale::new_scale_fill() +
  geom_point(data = regions_nudged, aes(lon, lat, colour = elevation_m),
             shape = 16, size = 2.2) +
  scale_colour_viridis_c(option = "viridis", name = "Elevation\n(m)") +   # 단위 줄바꿈
  ggrepel::geom_text_repel(
    data = regions_nudged, aes(lon, lat, label = Region),
    size = 2.4, colour = "black", family = FONT,
    nudge_x = regions_nudged$nd_x,
    nudge_y = regions_nudged$nd_y,
    segment.colour = NA, min.segment.length = Inf,
    box.padding = 0.15, point.padding = 0.2,
    max.overlaps = Inf, seed = 2) +
  scale_x_continuous(breaks = seq(126, 130, 2)) +
  scale_y_continuous(breaks = seq(33, 38, 1)) +
  coord_sf(xlim = MAP_XLIM, ylim = MAP_YLIM, expand = FALSE) +
  labs(x = "Longitude (°E)", y = "Latitude (°N)") +
  theme_nf() +                                    # theme_bw 적용(격자선·테두리 표시)
  theme(panel.background = element_rect(fill = "white", colour = NA),
        legend.position = c(0.99, 0.99), legend.justification = c(1, 1),
        legend.background = element_rect(fill = scales::alpha("white", 0.7), colour = NA),
        legend.key.size = unit(3.2, "mm"),
        legend.title = element_text(size = 6), legend.text = element_text(size = 5),
        plot.margin = margin(0, 0, 0, 0, "pt"))

# =====================================================================
# panel b : Growing-season shift (만개->수확 달력 타임라인, SSP5-8.5)
# =====================================================================
bloom_f <- file.path(trait_dir("8_FullBloom"), "national_predictions_bloom.csv")
harv_f  <- file.path(trait_dir("8_FullBloom"), "harvest_bloomGDL",
                     "national_predictions_harvest_bloomGDL.csv")
gdl_f   <- file.path(trait_dir("6-1"), "national_predictions_GDL_v4.csv")

pm_bloom <- period_means(bloom_f, "value")   # 만개 DOY
pm_harv  <- period_means(harv_f , "value")   # 수확 DOY
gdl_pct  <- read_pct(gdl_f, "GDL")           # 생육일수 %변화

SC <- "SSP585"
bl <- pm_bloom %>% filter(Scenario == SC); hv <- pm_harv %>% filter(Scenario == SC)
b_now <- bl$value[bl$period=="2021-2040"]; b_end <- bl$value[bl$period=="2081-2100"]
h_now <- hv$value[hv$period=="2021-2040"]; h_end <- hv$value[hv$period=="2081-2100"]
gdl_abs <- gdl_pct$abs_change[gdl_pct$Scenario==SC]
gdl_p   <- gdl_pct$pct[gdl_pct$Scenario==SC]

# 4개 기간(SSP5-8.5) 만개->수확 막대(=GDL). 축 분절 양끝 확대(broken-axis dual zoom)로
# 생육기간이 길어지는 것이 보이도록: 가운데 생육기는 생략하고 만개/수확 끝만 확대.
doy_date <- function(d) {  # locale 비의존 영문 날짜
  dt <- as.Date(round(d) - 1, origin = "2023-01-01")
  mon <- c("Jan","Feb","Mar","Apr","May","Jun","Jul","Aug","Sep","Oct","Nov","Dec")
  sprintf("%s %d", mon[as.integer(format(dt, "%m"))], as.integer(format(dt, "%d")))
}
periods4 <- c("2021-2040", "2041-2060", "2061-2080", "2081-2100")
period_doy <- function(path) {
  read_series(path, "v") %>% filter(Scenario == "SSP585") %>%
    mutate(period = cut(Year, breaks = c(2020,2040,2060,2080,2100),
                        labels = periods4, right = TRUE)) %>%
    group_by(period) %>% summarise(doy = mean(v, na.rm = TRUE), .groups = "drop")
}
sm <- dplyr::left_join(period_doy(bloom_f) %>% rename(bloom = doy),
                       period_doy(harv_f)  %>% rename(harv  = doy), by = "period") %>%
  mutate(period = factor(period, periods4), y = 4:1,
         col = c("#D6E6F2", "#8FBAD9", "#4D86B7", "#173C66"))

# 단일 패널 broken x축: 만개창[108.5,115] -> plot-x[0,0.46], gap[0.46,0.54],
#   수확창[299,305] -> plot-x[0.54,1]. theme_bw 가 깨끗한 박스(4변)를 자동으로 그림.
B0 <- 108.5; B1 <- 115; H0 <- 299; H1 <- 305; XBR <- 0.46; XHL <- 0.54
txb <- function(d) (d - B0) / (B1 - B0) * XBR              # 만개 -> plot-x
txh <- function(d) XHL + (d - H0) / (H1 - H0) * (1 - XHL)  # 수확 -> plot-x

segdf <- sm %>% transmute(y, col, xb = txb(bloom), xh = txh(harv))
ptsdf <- dplyr::bind_rows(sm %>% transmute(y, col, x = txb(bloom)),
                          sm %>% transmute(y, col, x = txh(harv)))
ab <- sm %>% dplyr::arrange(dplyr::desc(y)) %>% transmute(y, x = txb(bloom))  # 만개 점 연결
ah <- sm %>% dplyr::arrange(dplyr::desc(y)) %>% transmute(y, x = txh(harv))   # 수확 점 연결
xbrk <- c(txb(c(109,111,113)), txh(c(300,302,304)))
xlab <- doy_date(c(109,111,113, 300,302,304))
b_d <- sm$bloom[sm$y==4] - sm$bloom[sm$y==1]
h_d <- sm$harv[sm$y==1]  - sm$harv[sm$y==4]

  # Shorten the paths at the bottom (y=1) so the arrowhead stops just before the dot
  ab_arrow <- ab
  ab_arrow$y[4] <- 1.15
  ab_arrow$x[4] <- ab$x[4] + (ab$x[3] - ab$x[4]) * 0.15

  ah_arrow <- ah
  ah_arrow$y[4] <- 1.15
  ah_arrow$x[4] <- ah$x[4] + (ah$x[3] - ah$x[4]) * 0.15

pb <- ggplot() +
  # 만개쪽 / 수확쪽 / 가운데 연결 막대 (각 시기 = 하나의 연속 막대)
  geom_segment(data = segdf, aes(x = xb,  xend = XBR, y = y, yend = y, colour = col), linewidth = 3.0, lineend = "butt") +
  geom_segment(data = segdf, aes(x = XHL, xend = xh,  y = y, yend = y, colour = col), linewidth = 3.0, lineend = "butt") +
  geom_segment(data = segdf, aes(x = XBR, xend = XHL, y = y, yend = y, colour = col), linewidth = 3.0, lineend = "butt") +
  scale_colour_identity() +
  # Draw shortened paths first with thin dashed lines and arrows
  geom_path(data = ab_arrow, aes(x, y), linewidth = 0.3, linetype = "dashed", colour = "grey20",
            arrow = arrow(length = unit(1.8, "mm"), type = "closed", ends = "last")) +
  geom_path(data = ah_arrow, aes(x, y), linewidth = 0.3, linetype = "dashed", colour = "grey20",
            arrow = arrow(length = unit(1.8, "mm"), type = "closed", ends = "last")) +
  # Draw points on top so the middle dots cover the dashed line cleanly
  geom_point(data = ptsdf, aes(x, y, fill = col), shape = 21, size = 2.3, stroke = 0.35, colour = "black") +
  scale_fill_identity() +
  annotate("text", x = txb((B0+B1)/2), y = 4.62, label = "Full bloom", size = 1.95, colour = "grey35") +
  annotate("text", x = txh((H0+H1)/2), y = 4.62, label = "Harvest",    size = 1.95, colour = "grey35") +
  annotate("text", x = txb((B0+B1)/2), y = 0.45, label = sprintf("bloom %.1f d earlier", b_d), size = 2, colour = "grey15") +
  annotate("text", x = txh((H0+H1)/2), y = 0.45, label = sprintf("harvest %.1f d later", h_d), size = 2, colour = "grey15") +
  annotate("text", x = 0.5, y = 0.15, label = "//", size = 4, colour = "grey45") +   # x축 분절기호
  scale_x_continuous(breaks = xbrk, labels = xlab, limits = c(0, 1),
                     expand = expansion(mult = c(0.03, 0.03))) +
  scale_y_continuous(breaks = 4:1, labels = periods4, limits = c(0.15, 4.85),
                     expand = expansion(mult = c(0, 0.06))) +   # 하단=x축선(y=0.15)
  coord_cartesian(clip = "off") +                               # //가 축선 위로 그려지게
  labs(x = " ", y = NULL) +
  theme_nf() +
  theme(panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3),   # 날짜마다 세로 격자
        panel.border = element_rect(fill = NA, colour = "grey20", linewidth = 0.2),
        axis.title.x = element_text(colour = "transparent"),
        plot.margin = margin(0, 0, 0, 0, "pt"))  # a/c 와 두께 일치

# =====================================================================
# panel c : Late-century quality cascade (형질별 세기말 %변화, 4개 SSP)
# =====================================================================
qtraits <- tibble::tribble(
  ~name,                  ~path,
  "Fruit\nfirmness",       file.path(trait_dir("4-1"),       "national_predictions_firmness.csv"),
  "Soluble\nsolids\ncontent",file.path(trait_dir("2-1"),     "national_predictions_sugar_summary.csv"),
  "Titratable\nacidity",   file.path(trait_dir("3_Acidity"), "national_predictions_acidity.csv"),
  "Fruit\ncolor",          file.path(trait_dir("1-1"),       "national_predictions_summary.csv"),
  "L/D\nratio",            file.path(trait_dir("10_LD_ratio"),"national_predictions_ld_ratio.csv")
)
pct <- do.call(rbind, Map(function(n,p) read_pct(p, n), qtraits$name, qtraits$path))

# SSP5-8.5 크기순 정렬
ord <- pct %>% filter(Scenario=="SSP585") %>% arrange(pct) %>% pull(name)
pct$name <- factor(pct$name, levels = ord)
# Adjusted case_when threshold from -20 to -21 to keep "Fruit color" (-20.1) in default (next to point)
lab585 <- pct %>% filter(Scenario=="SSP585") %>%
  mutate(lab = sprintf("%+.0f%%", pct),
         lab_x = dplyr::case_when(
           pct > 20  ~ 36,
           pct < -21 ~ -33,
           TRUE      ~ pct
         ),
         hj = dplyr::case_when(
           pct > 20  ~ 1,
           pct < -21 ~ 0,
           pct >= 0  ~ -0.25,
           TRUE      ~ 1.25
         ))

pc <- ggplot(pct, aes(pct, name)) +
  geom_vline(xintercept = 0, colour = "grey55", linewidth = 0.3, linetype = "dashed") +
  geom_line(aes(group = name), colour = "grey80", linewidth = 0.5) +
  geom_point(aes(colour = Scenario), size = 1.9) +
  geom_text(data = lab585, aes(x = lab_x, label = lab, hjust = hj),
            size = 2, colour = "grey20") +
  scale_colour_manual(values = ssp_colors, breaks = ssp_codes,
                      labels = ssp_labels, name = "Scenario") +
  scale_x_continuous(limits = c(-34, 37), breaks = c(-20, 0, 20),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = "Projected change by 2081-2100 (%)", y = NULL) +
  theme_nf() +
  theme(legend.position = c(0.68, 0.27),
        legend.justification = c(0, 0.5),
        legend.background = element_rect(fill = scales::alpha("white", 0.72), colour = NA),
        legend.key.size = unit(3, "mm"),
        panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
        axis.text.y = element_text(lineheight = 0.85, hjust = 0.5),
        plot.margin = margin(0, 0, 0, 0, "pt"))

# =====================================================================
# 조립 + 저장 (소제목 없음, 패널 라벨 a/b/c 수동 부여)
# =====================================================================
pa <- pa + labs(tag = NULL)
pc <- pc + labs(tag = NULL)

# Direct placement: panel a occupies the first column, while panels b and c
# are stacked in the second column.
fig1 <- cowplot::ggdraw() +
  cowplot::draw_plot(pa, x = 0.025, y = 0.105, width = 0.445, height = 0.795) +
  cowplot::draw_plot(pb, x = 0.515, y = 0.554, width = 0.455, height = 0.346) +
  cowplot::draw_plot(pc, x = 0.515, y = 0.105, width = 0.455, height = 0.434) +
  cowplot::draw_label("a", x = 0.025, y = 0.920, hjust = 0, vjust = 1,
                      fontface = "bold", size = 8, fontfamily = FONT) +
  cowplot::draw_label("b", x = 0.515, y = 0.920, hjust = 0, vjust = 1,
                      fontface = "bold", size = 8, fontfamily = FONT) +
  cowplot::draw_label("c", x = 0.515, y = 0.544, hjust = 0, vjust = 1,
                      fontface = "bold", size = 8, fontfamily = FONT)

save_fig(fig1, "Fig1_phenology_cascade", width_mm = 180, height_mm = 170)

# 콘솔 점검용 수치
cat(sprintf("\n[panel b] bloom %.1f->%.1f (%.1f d), harvest %.1f->%.1f (%.1f d), GDL +%.1f d (+%.1f%%)\n",
            b_now, b_end, b_now-b_end, h_now, h_end, h_now-h_end, gdl_abs, gdl_p))
cat("[panel c] SSP585 % change:\n")
print(pct %>% filter(Scenario=="SSP585") %>% select(name, pct) %>% arrange(pct))
message("fig1_phenology_cascade.R done.")
