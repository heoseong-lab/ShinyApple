## [2026-08-24 폴더 재구성] 작업 폴더
setwd("D:/Climate_change_20260824/03_Harvest")

# =====================================================================
# 09_delta_bloom_harvest.R  —  만개일·(일관)수확일 Δ(기말−기준) 공간지도
# ---------------------------------------------------------------------
# 04와 동일 양식: EPSG:5179 재투영 + geom_raster(고해상),
#   제주 제외(본토), 라벨-점 연결선 없음, 방위표 N 없음, 축척바,
#   0기준 한쪽 발산색(RdBu), TIFF+PNG(00_setup save_fig).
# 입력(07·08 산출): BloomDOY_*.tif / HarvestDOYc_*.tif (SSP585)
# =====================================================================
source("00_setup.R")

CRS_M <- "EPSG:5179"
MAP_XLIM <- c(125.8, 129.8); MAP_YLIM <- c(34.2, 38.7)   # 본토만(제주 제외)
MAP_TARGET_CELLS <- 2e6
SCN <- "SSP585"
BASE_YRS <- 2021:2040; END_YRS <- 2081:2100

BLOOM_DIR <- "D:/Climate_change_20260824/01_Bloom/predicted_rasters_bloom"
HARV_DIR  <- "D:/Climate_change_20260824/03_Harvest/predicted_rasters_harvest_bloomGDL"

aoi_vect <- function(crs)
  terra::project(terra::vect(terra::ext(MAP_XLIM[1],MAP_XLIM[2],MAP_YLIM[1],MAP_YLIM[2]),
                             crs = "EPSG:4326"), crs)
agg_to <- function(r, target = MAP_TARGET_CELLS) {
  f <- floor(sqrt(terra::ncell(r)/target)); if (f > 1) terra::aggregate(r, f, "mean", na.rm = TRUE) else r }
prep_metric <- function(r) { r <- terra::crop(r, aoi_vect(terra::crs(r)))
  agg_to(terra::project(r, CRS_M, method = "bilinear")) }
period_mean <- function(dir, prefix, scn, yrs) {
  fs <- file.path(dir, sprintf("%s_%s_%d.tif", prefix, scn, yrs)); fs <- fs[file.exists(fs)]
  if (!length(fs)) stop("래스터 없음: ", dir, " ", prefix); terra::mean(terra::rast(fs)) }
SITES <- { s <- sf::st_transform(sf::st_as_sf(regions, coords = c("lon","lat"), crs = 4326), CRS_M)
  cbind(as.data.frame(sf::st_coordinates(s)), Region = regions$Region) }
map_decor <- function(xr, yr) list(
  geom_point(data = SITES, aes(X, Y), inherit.aes = FALSE, shape = 21,
             fill = "white", colour = "black", size = 0.9, stroke = 0.25),
  ggrepel::geom_text_repel(data = SITES, aes(X, Y, label = Region), inherit.aes = FALSE,
      size = 1.9, colour = "black", bg.color = "white", bg.r = 0.12,
      segment.colour = NA, min.segment.length = Inf, box.padding = 0.3,
      max.overlaps = Inf, seed = 1),
  annotate("segment", x = xr[1]+0.06*diff(xr), xend = xr[1]+0.06*diff(xr)+1e5,
           y = yr[1]+0.05*diff(yr), yend = yr[1]+0.05*diff(yr), linewidth = 0.4),
  annotate("text", x = xr[1]+0.06*diff(xr)+5e4, y = yr[1]+0.018*diff(yr)+yr[1]*0,
           label = "100 km", size = 1.8))

delta_map <- function(dir, prefix, label, outname) {
  base <- period_mean(dir, prefix, SCN, BASE_YRS)
  end  <- period_mean(dir, prefix, SCN, END_YRS)
  dr <- prep_metric(end - base)
  dd <- as.data.frame(dr, xy = TRUE, na.rm = TRUE); names(dd)[3] <- "val"
  v <- dd$val; lims <- if (mean(v < 0) >= 0.5) c(min(v), 0) else c(0, max(v))
  xr <- range(dd$x); yr <- range(dd$y)
  p <- ggplot(dd, aes(x, y, fill = val)) + geom_raster(interpolate = TRUE) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0, limits = lims, oob = scales::squish,
                         na.value = "transparent", name = label) +
    map_decor(xr, yr) + coord_equal(expand = FALSE) + theme_nf() +
    theme(legend.position = "right", axis.title = element_blank(),
          axis.text = element_blank(), axis.ticks = element_blank())
  save_fig(p, outname, 90, 90)
}

delta_map(BLOOM_DIR, "BloomDOY",    "Δ Full bloom\n(DOY)",   "Delta_spatial_FullBloom_SSP585")
delta_map(HARV_DIR,  "HarvestDOYg", "Δ Harvest date\n(DOY)", "Delta_spatial_Harvest_SSP585")
message("09_delta_bloom_harvest.R done.")
