# =====================================================================
# fig4_response_surface_CIRG.R  —  반응표면 (CIRG ~ 고도 x 위도) 수정판
#   - theme_bw 적용
#   - 색: 작은값=초록 -> 노랑 -> 큰값=빨강 (RdYlGn 역순)
#   - 지역명 연결선 제거 / 라벨 배경·테두리 제거(바탕색 그대로)
#   - 지역명은 각 point에 가깝게, 그래프 안쪽에 배치
#   - legend는 그래프 우측 상단에 투명 배치
# =====================================================================
suppressMessages({library(ggplot2); library(dplyr); library(readr)
                  library(ggrepel); library(ragg)})
FONT <- "Arial"
OUT  <- "D:/Fig4_ResponseSurface_20260630/output"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

cirg_from_lab <- function(L, a, b) {
  C <- sqrt(a^2 + b^2); h <- atan2(b, a) * 180/pi; h <- ifelse(h < 0, h + 360, h)
  (180 - h) / (L + C)
}

d <- read_csv("D:/1-1/apple_quality_with_weather_available.csv", show_col_types = FALSE)
d$CIRG <- cirg_from_lab(d$`L.`, d$`a.`, d$`b.`)
d <- d %>% mutate(elevation = as.numeric(elevation), lat = as.numeric(lat)) %>%
  filter(is.finite(CIRG), is.finite(elevation), is.finite(lat))

# 2차 반응표면 적합 + 예측 격자
rsm  <- lm(CIRG ~ poly(elevation, 2) + poly(lat, 2) + elevation:lat, data = d)
grid <- expand.grid(
  elevation = seq(min(d$elevation), max(d$elevation), length.out = 120),
  lat       = seq(min(d$lat),       max(d$lat),       length.out = 120))
grid$CIRG <- predict(rsm, newdata = grid)
xr <- range(grid$elevation); yr <- range(grid$lat)

site_lab <- d %>% distinct(Region, elevation, lat)

# 초록(저) -> 노랑 -> 빨강(고)
gyr <- c("#006837","#1A9850","#66BD63","#A6D96A","#D9EF8B",
         "#FFFFBF","#FEE08B","#FDAE61","#F46D43","#D73027","#A50026")

p4 <- ggplot(grid, aes(elevation, lat)) +
  geom_raster(aes(fill = CIRG)) +
  geom_contour(aes(z = CIRG), colour = "grey30", linewidth = 0.25) +
  geom_point(data = site_lab, aes(elevation, lat), inherit.aes = FALSE,
             size = 1.1, colour = "black") +
  # 지역명: 연결선 없음, 배경/테두리 없음(text), point에 가깝게, 패널 안쪽 제한
  ggrepel::geom_text_repel(
    data = site_lab, aes(elevation, lat, label = Region), inherit.aes = FALSE,
    size = 2.1, colour = "black", fontface = "bold",
    min.segment.length = Inf, segment.colour = NA,
    box.padding = 0.18, point.padding = 0.12, force = 0.4, max.overlaps = Inf,
    xlim = xr, ylim = yr, seed = 1) +
  scale_fill_gradientn(colours = gyr, name = "CIRG") +
  scale_x_continuous(expand = expansion(mult = 0.02)) +
  scale_y_continuous(expand = expansion(mult = 0.02)) +
  labs(x = "Elevation (m)", y = "Latitude (°N)") +
  theme_bw(base_size = 8, base_family = FONT) +
  theme(panel.grid = element_blank(),
        legend.position = c(0.99, 0.99), legend.justification = c(1, 1),
        legend.background = element_rect(fill = NA, colour = NA),  # 투명
        legend.key = element_rect(fill = NA, colour = NA),
        legend.title = element_text(size = 7), legend.text = element_text(size = 6),
        legend.key.width = unit(2.5, "mm"), legend.key.height = unit(8, "mm"))

ggsave(file.path(OUT, "Fig4_response_surface_CIRG.png"), p4,
       width = 110, height = 90, units = "mm", dpi = 900, device = ragg::agg_png)
ggsave(file.path(OUT, "Fig4_response_surface_CIRG.tif"), p4,
       width = 110, height = 90, units = "mm", dpi = 900,
       device = ragg::agg_tiff, compression = "lzw")
message("fig4_response_surface_CIRG.R done.")
