# =====================================================================
# 02_fig1_phenology_cascade_v4.R  —  Nature Food Fig.1 (v4 재작성)
#   "Climate-driven phenology shift cascades into apple-quality change"
# ---------------------------------------------------------------------
#   D:/Climate_change_20260824/Figures/Fig1_Phenology_Cascade/fig1_phenology_cascade.R 을 기반으로 하며 달라진 점:
#   [v4-1] 공통 설정을 00_setup_v4.R 에서 읽음 (OUTDIR = 새 폴더)
#   [v4-2] panel b 의 수확일을 harvest_bloomGDL_v4 (만개 + GDL v4) 에서 읽음
#   [v4-3] panel b 의 만개/수확 축 창(B0,B1,H0,H1)과 눈금을 자료 범위에서 자동 결정
#          (v4 에서는 SSP5-8.5 세기말 수확이 305 DOY 를 넘어 기존 고정 창을 벗어남)
#   [v4-4] DEM 캐시는 기존 폴더의 dem_overview_ll_aligned.tif 가 있으면 재사용
#   a  Study orchards (n=8)  — 남한 DEM + 8개 과수원
#   b  Growing-season shift  — 만개->수확 달력 타임라인 (4기간, SSP5-8.5)
#   c  Late-century quality cascade — 형질별 세기말 %변화 (4개 SSP)
# =====================================================================
V4_DIR <- Sys.getenv("APPLE_R1_DIR", "H:/Climate_change_20260824/Figures/R1_20261204")   # 폴더를 옮기면 이 줄만 수정
setwd(V4_DIR)
source("00_setup_v4.R")
cowplot::set_null_device(cowplot::png_null_device)
check_inputs_v4(need_harvest = TRUE)

MAP_XLIM <- c(125.59, 129.91); MAP_YLIM <- c(33.0, 38.9)   # 본토 + 제주도 포함 확장

# =====================================================================
# panel a : 남한 외곽선(shp) + 8개 과수원 (배경 흰색, 색=고도)
# =====================================================================
suppressMessages(sf::sf_use_s2(FALSE))
kor <- sf::st_read(file.path(MAP_DIR, "ctprvn.shp"), quiet = TRUE)
if (is.na(sf::st_crs(kor))) kor <- sf::st_set_crs(kor, 5179)
kor <- sf::st_make_valid(kor)
kor_outline <- kor |>
  sf::st_buffer(50) |> sf::st_union() |> sf::st_buffer(-50) |>
  sf::st_transform(4326)

# [v4-4] DEM 캐시: 기존 Fig1 폴더의 캐시를 우선 사용, 없으면 새 폴더에 생성
dem_cache_old <- file.path(BASE, "Figures", "Fig1_Phenology_Cascade", "dem_overview_ll_aligned.tif")
dem_cache     <- if (file.exists(dem_cache_old)) dem_cache_old else file.path(OUTDIR, "dem_overview_ll_aligned.tif")
if (file.exists(dem_cache)) {
  dem <- terra::rast(dem_cache)
} else {
  dem0 <- terra::rast(DEM_PATH)
  aoi  <- terra::project(terra::vect(terra::ext(MAP_XLIM[1], MAP_XLIM[2], MAP_YLIM[1], MAP_YLIM[2]),
                                     crs = "EPSG:4326"), terra::crs(dem0))
  dem  <- terra::project(terra::crop(dem0, aoi), "EPSG:4326")
  f <- floor(sqrt(terra::ncell(dem) / 2e6)); if (f > 1) dem <- terra::aggregate(dem, f, "mean", na.rm = TRUE)
  dem[dem < 0] <- NA
  terra::writeRaster(dem, dem_cache, overwrite = TRUE)
}
names(dem) <- "elev"
dem[dem <= 0] <- NA
demdf <- as.data.frame(dem, xy = TRUE, na.rm = TRUE)
slope  <- terra::terrain(dem, "slope",  unit = "radians")
aspect <- terra::terrain(dem, "aspect", unit = "radians")
hs <- terra::shade(slope, aspect, angle = 40, direction = 315); names(hs) <- "shade"
hsdf <- as.data.frame(hs, xy = TRUE, na.rm = TRUE)

regions_nudged <- regions %>%
  mutate(nd_x = ifelse(Region == "Hwaseong", 0.32, 0),
         nd_y = ifelse(Region == "Hwaseong", 0.05, 0))

pa <- ggplot() +
  geom_raster(data = demdf, aes(x, y, fill = elev), interpolate = TRUE) +
  scale_fill_gradient(low = "grey85", high = "grey30", na.value = "white", guide = "none") +
  ggnewscale::new_scale_fill() +
  geom_raster(data = hsdf, aes(x, y, fill = shade), alpha = 0.5, interpolate = TRUE) +
  scale_fill_gradient(low = "grey10", high = "white", na.value = NA, guide = "none") +
  geom_sf(data = kor_outline, fill = NA, colour = "grey35", linewidth = 0.2) +
  ggnewscale::new_scale_fill() +
  geom_point(data = regions_nudged, aes(lon, lat, colour = elevation_m), shape = 16, size = 2.2) +
  scale_colour_viridis_c(option = "viridis", name = "Elevation\n(m)") +
  ggrepel::geom_text_repel(
    data = regions_nudged, aes(lon, lat, label = Region),
    size = 2.4, colour = "black", family = FONT,
    nudge_x = regions_nudged$nd_x, nudge_y = regions_nudged$nd_y,
    segment.colour = NA, min.segment.length = Inf,
    box.padding = 0.15, point.padding = 0.2, max.overlaps = Inf, seed = 2) +
  scale_x_continuous(breaks = seq(126, 130, 2)) +
  scale_y_continuous(breaks = seq(33, 38, 1)) +
  coord_sf(xlim = MAP_XLIM, ylim = MAP_YLIM, expand = FALSE) +
  labs(x = "Longitude (°E)", y = "Latitude (°N)") +
  theme_nf() +
  theme(panel.background = element_rect(fill = "white", colour = NA),
        legend.position = c(0.99, 0.99), legend.justification = c(1, 1),
        legend.background = element_rect(fill = scales::alpha("white", 0.7), colour = NA),
        legend.key.size = unit(3.2, "mm"),
        legend.title = element_text(size = 6), legend.text = element_text(size = 5),
        plot.margin = margin(0, 0, 0, 0, "pt"))

# =====================================================================
# panel b : Growing-season shift (만개->수확 달력 타임라인, SSP5-8.5)
# =====================================================================
bloom_f <- BLOOM_CSV
harv_f  <- HARVEST_CSV          # [v4-2] 만개 + GDL(v4)
gdl_f   <- GDL_CSV
if (!file.exists(harv_f)) stop("수확 CSV가 없습니다: ", harv_f, "\n01_harvest_bloomGDL_v4.R 을 먼저 실행하십시오.")

pm_bloom <- period_means(bloom_f, "value")
pm_harv  <- period_means(harv_f , "value")
gdl_pct  <- read_pct(gdl_f, "GDL")

SC <- "SSP585"
bl <- pm_bloom %>% filter(Scenario == SC); hv <- pm_harv %>% filter(Scenario == SC)
b_now <- bl$value[bl$period=="2021-2040"]; b_end <- bl$value[bl$period=="2081-2100"]
h_now <- hv$value[hv$period=="2021-2040"]; h_end <- hv$value[hv$period=="2081-2100"]
gdl_abs <- gdl_pct$abs_change[gdl_pct$Scenario==SC]
gdl_p   <- gdl_pct$pct[gdl_pct$Scenario==SC]

doy_date <- function(d) {
  dt <- as.Date(round(d) - 1, origin = "2023-01-01")
  mon <- c("Jan","Feb","Mar","Apr","May","Jun","Jul","Aug","Sep","Oct","Nov","Dec")
  sprintf("%s %d", mon[as.integer(format(dt, "%m"))], as.integer(format(dt, "%d")))
}
periods4 <- c("2021-2040", "2041-2060", "2061-2080", "2081-2100")
period_doy <- function(path) {
  read_series(path, "v") %>% filter(Scenario == "SSP585") %>%
    mutate(period = cut(Year, breaks = c(2020,2040,2060,2080,2100), labels = periods4, right = TRUE)) %>%
    group_by(period) %>% summarise(doy = mean(v, na.rm = TRUE), .groups = "drop")
}
sm <- dplyr::left_join(period_doy(bloom_f) %>% rename(bloom = doy),
                       period_doy(harv_f)  %>% rename(harv  = doy), by = "period") %>%
  mutate(period = factor(period, periods4), y = 4:1,
         col = c("#D6E6F2", "#8FBAD9", "#4D86B7", "#173C66"))

# [v4-3] 단일 패널 broken x축: 창 범위와 눈금을 자료에서 자동 결정
pad <- 1.5
B0 <- floor(min(sm$bloom)) - pad; B1 <- ceiling(max(sm$bloom)) + pad
H0 <- floor(min(sm$harv))  - pad; H1 <- ceiling(max(sm$harv))  + pad
XBR <- 0.46; XHL <- 0.54
txb <- function(d) (d - B0) / (B1 - B0) * XBR
txh <- function(d) XHL + (d - H0) / (H1 - H0) * (1 - XHL)
tick_in <- function(lo, hi) {
  t <- pretty(c(lo, hi), n = 3)
  if (sum(t > lo & t < hi) < 2) t <- pretty(c(lo, hi), n = 5)
  t[t > lo & t < hi]
}
bt <- tick_in(B0, B1); ht <- tick_in(H0, H1)

segdf <- sm %>% transmute(y, col, xb = txb(bloom), xh = txh(harv))
ptsdf <- dplyr::bind_rows(sm %>% transmute(y, col, x = txb(bloom)),
                          sm %>% transmute(y, col, x = txh(harv)))
ab <- sm %>% dplyr::arrange(dplyr::desc(y)) %>% transmute(y, x = txb(bloom))
ah <- sm %>% dplyr::arrange(dplyr::desc(y)) %>% transmute(y, x = txh(harv))
xbrk <- c(txb(bt), txh(ht))
xlab <- doy_date(c(bt, ht))
b_d <- sm$bloom[sm$y==4] - sm$bloom[sm$y==1]
h_d <- sm$harv[sm$y==1]  - sm$harv[sm$y==4]

ab_arrow <- ab; ab_arrow$y[4] <- 1.15; ab_arrow$x[4] <- ab$x[4] + (ab$x[3] - ab$x[4]) * 0.15
ah_arrow <- ah; ah_arrow$y[4] <- 1.15; ah_arrow$x[4] <- ah$x[4] + (ah$x[3] - ah$x[4]) * 0.15

pb <- ggplot() +
  geom_segment(data = segdf, aes(x = xb,  xend = XBR, y = y, yend = y, colour = col), linewidth = 3.0, lineend = "butt") +
  geom_segment(data = segdf, aes(x = XHL, xend = xh,  y = y, yend = y, colour = col), linewidth = 3.0, lineend = "butt") +
  geom_segment(data = segdf, aes(x = XBR, xend = XHL, y = y, yend = y, colour = col), linewidth = 3.0, lineend = "butt") +
  scale_colour_identity() +
  geom_path(data = ab_arrow, aes(x, y), linewidth = 0.3, linetype = "dashed", colour = "grey20",
            arrow = arrow(length = unit(1.8, "mm"), type = "closed", ends = "last")) +
  geom_path(data = ah_arrow, aes(x, y), linewidth = 0.3, linetype = "dashed", colour = "grey20",
            arrow = arrow(length = unit(1.8, "mm"), type = "closed", ends = "last")) +
  geom_point(data = ptsdf, aes(x, y, fill = col), shape = 21, size = 2.3, stroke = 0.35, colour = "black") +
  scale_fill_identity() +
  annotate("text", x = txb((B0+B1)/2), y = 4.62, label = "Full bloom", size = 1.95, colour = "grey35") +
  annotate("text", x = txh((H0+H1)/2), y = 4.62, label = "Harvest",    size = 1.95, colour = "grey35") +
  annotate("text", x = txb((B0+B1)/2), y = 0.45, label = sprintf("bloom %.1f d earlier", b_d), size = 2, colour = "grey15") +
  annotate("text", x = txh((H0+H1)/2), y = 0.45, label = sprintf("harvest %.1f d later", h_d), size = 2, colour = "grey15") +
  annotate("text", x = 0.5, y = 0.15, label = "//", size = 4, colour = "grey45") +
  scale_x_continuous(breaks = xbrk, labels = xlab, limits = c(0, 1),
                     expand = expansion(mult = c(0.03, 0.03))) +
  scale_y_continuous(breaks = 4:1, labels = periods4, limits = c(0.15, 4.85),
                     expand = expansion(mult = c(0, 0.06))) +
  coord_cartesian(clip = "off") +
  labs(x = " ", y = NULL) +
  theme_nf() +
  theme(panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3),
        panel.border = element_rect(fill = NA, colour = "grey20", linewidth = 0.2),
        axis.title.x = element_text(colour = "transparent"),
        plot.margin = margin(0, 0, 0, 0, "pt"))

# =====================================================================
# panel c : Late-century quality cascade (형질별 세기말 %변화, 4개 SSP)
# =====================================================================
qtraits <- tibble::tribble(
  ~name,                    ~path,
  "Fruit\nfirmness",         file.path(trait_dir("4-1"),        "national_predictions_firmness.csv"),
  "Soluble\nsolids\ncontent",file.path(trait_dir("2-1"),        "national_predictions_sugar_summary.csv"),
  "Titratable\nacidity",     file.path(trait_dir("3_Acidity"),  "national_predictions_acidity.csv"),
  "Fruit\ncolor",            file.path(trait_dir("1-1"),        "national_predictions_summary.csv"),
  "L/D\nratio",              file.path(trait_dir("10_LD_ratio"),"national_predictions_ld_ratio.csv")
)
pct <- do.call(rbind, Map(function(n,p) read_pct(p, n), qtraits$name, qtraits$path))

ord <- pct %>% filter(Scenario=="SSP585") %>% arrange(pct) %>% pull(name)
pct$name <- factor(pct$name, levels = ord)
lab585 <- pct %>% filter(Scenario=="SSP585") %>%
  mutate(lab = sprintf("%+.0f%%", pct),
         lab_x = dplyr::case_when(pct > 20 ~ 36, pct < -21 ~ -33, TRUE ~ pct),
         hj = dplyr::case_when(pct > 20 ~ 1, pct < -21 ~ 0, pct >= 0 ~ -0.25, TRUE ~ 1.25))

pc <- ggplot(pct, aes(pct, name)) +
  geom_vline(xintercept = 0, colour = "grey55", linewidth = 0.3, linetype = "dashed") +
  geom_line(aes(group = name), colour = "grey80", linewidth = 0.5) +
  geom_point(aes(colour = Scenario), size = 1.9) +
  geom_text(data = lab585, aes(x = lab_x, label = lab, hjust = hj), size = 2, colour = "grey20") +
  scale_colour_manual(values = ssp_colors, breaks = ssp_codes, labels = ssp_labels, name = "Scenario") +
  scale_x_continuous(limits = c(-34, 37), breaks = c(-20, 0, 20), expand = expansion(mult = c(0, 0))) +
  labs(x = "Projected change by 2081-2100 (%)", y = NULL) +
  theme_nf() +
  theme(legend.position = c(0.68, 0.27), legend.justification = c(0, 0.5),
        legend.background = element_rect(fill = scales::alpha("white", 0.72), colour = NA),
        legend.key.size = unit(3, "mm"),
        panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
        axis.text.y = element_text(lineheight = 0.85, hjust = 0.5),
        plot.margin = margin(0, 0, 0, 0, "pt"))

# =====================================================================
# 조립 + 저장
# =====================================================================
pa <- pa + labs(tag = NULL)
pc <- pc + labs(tag = NULL)
fig1 <- cowplot::ggdraw() +
  cowplot::draw_plot(pa, x = 0.025, y = 0.105, width = 0.445, height = 0.795) +
  cowplot::draw_plot(pb, x = 0.515, y = 0.554, width = 0.455, height = 0.346) +
  cowplot::draw_plot(pc, x = 0.515, y = 0.105, width = 0.455, height = 0.434) +
  cowplot::draw_label("a", x = 0.025, y = 0.920, hjust = 0, vjust = 1, fontface = "bold", size = 8, fontfamily = FONT) +
  cowplot::draw_label("b", x = 0.515, y = 0.920, hjust = 0, vjust = 1, fontface = "bold", size = 8, fontfamily = FONT) +
  cowplot::draw_label("c", x = 0.515, y = 0.544, hjust = 0, vjust = 1, fontface = "bold", size = 8, fontfamily = FONT)

save_fig(fig1, "Fig1_phenology_cascade_v4", width_mm = 180, height_mm = 170)

# 콘솔 점검용 수치 (원고 Results / Fig. 1 legend 에 그대로 사용)
cat(sprintf("\n[panel b] bloom %.1f->%.1f (%.1f d earlier), harvest %.1f->%.1f (%.1f d later), GDL +%.1f d (+%.1f%%)\n",
            b_now, b_end, b_now-b_end, h_now, h_end, h_end-h_now, gdl_abs, gdl_p))
cat(sprintf("[panel b] axis windows: bloom %.1f-%.1f, harvest %.1f-%.1f DOY\n", B0, B1, H0, H1))
cat("[panel c] SSP585 % change:\n")
print(pct %>% filter(Scenario=="SSP585") %>% select(name, pct) %>% arrange(pct))
message("02_fig1_phenology_cascade_v4.R done.")
