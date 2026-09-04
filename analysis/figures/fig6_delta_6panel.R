# =====================================================================
# Fig5: six-panel spatial delta maps under SSP5-8.5
# Order: SSC, titratable acidity, L/D ratio, full bloom,
#        growing day length, harvest date
# Map annotation and legend sizing follow D:/Climate_change_20260824/Figures/Fig4_Spatial_CIRG.
# =====================================================================

source("D:/Climate_change_20260824/Figures/_common/00_setup_fig1.R")
suppressMessages({
  library(ggplot2)
  library(dplyr)
  library(terra)
  library(sf)
  library(ggrepel)
  library(patchwork)
  library(scales)
  library(ragg)
})

OUT <- "D:/Climate_change_20260824/Figures/Fig6_Delta_6panel"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

CRS_M <- "EPSG:5179"
MAP_XLIM <- c(125.8, 129.8)
MAP_YLIM <- c(34.2, 38.7)
MAP_TARGET_CELLS <- 8e5
SCN <- "SSP585"
BASE_YRS <- 2021:2040
END_YRS <- 2081:2100

aoi_vect <- function(crs) {
  terra::project(
    terra::vect(
      terra::ext(MAP_XLIM[1], MAP_XLIM[2], MAP_YLIM[1], MAP_YLIM[2]),
      crs = "EPSG:4326"
    ),
    crs
  )
}

agg_to <- function(r, target = MAP_TARGET_CELLS) {
  f <- floor(sqrt(terra::ncell(r) / target))
  if (f > 1) terra::aggregate(r, fact = f, fun = "mean", na.rm = TRUE) else r
}

prep_metric <- function(r) {
  r |>
    terra::crop(aoi_vect(terra::crs(r))) |>
    terra::project(CRS_M, method = "bilinear") |>
    agg_to()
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
  sf::st_transform(sf::st_as_sf(regions, coords = c("lon", "lat"), crs = 4326), CRS_M)
))
SITES$Region <- regions$Region

map_decor <- function() {
  list()
}

legend_title <- function(label, unit) {
  if (nzchar(unit)) {
    sprintf("\u0394 %s\n(%s)", label, unit)
  } else {
    sprintf("\u0394 %s", label)
  }
}

placeholder <- function(label) {
  ggplot() +
    annotate("text", x = 0, y = 0, size = 2.4, label = paste0(label, "\n(rasters not found)")) +
    theme_void(base_family = FONT)
}

build_panel <- function(rel_dir, prefix, label, unit) {
  dir <- file.path(BASE, rel_dir)
  base <- period_mean(dir, prefix, SCN, BASE_YRS)
  endp <- period_mean(dir, prefix, SCN, END_YRS)

  if (is.null(base) || is.null(endp)) {
    message("rasters not found: ", label)
    return(placeholder(label))
  }

  dr <- prep_metric(endp - base)
  dd <- as.data.frame(dr, xy = TRUE, na.rm = TRUE)
  names(dd)[3] <- "val"

  v <- dd$val
  lims <- if (mean(v < 0, na.rm = TRUE) >= 0.5) c(min(v, na.rm = TRUE), 0) else c(0, max(v, na.rm = TRUE))

  ggplot(dd, aes(x, y, fill = val)) +
    geom_raster(interpolate = TRUE) +
    scale_fill_gradient2(
      low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
      limits = lims, oob = scales::squish, na.value = "transparent",
      name = legend_title(label, unit),
      guide = guide_colourbar(
        barwidth = unit(3, "mm"), barheight = unit(20, "mm"),
        ticks = TRUE, draw.ulim = TRUE, draw.llim = TRUE
      )
    ) +
    map_decor() +
    coord_equal(expand = FALSE, clip = "off") +
    theme_bw(base_size = 7, base_family = FONT) +
    theme(
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      axis.line = element_blank(),
      panel.border = element_blank(),
      panel.grid = element_blank(),
      legend.position = "right",
      legend.justification = "top",
      legend.title = element_text(size = 5, lineheight = 0.85),
      legend.text = element_text(size = 4.6),
      legend.margin = margin(1, 1, 1, 1),
      plot.margin = margin(3, 2, 3, 3)
    )
}

spec <- list(
  list("05_SSC/predicted_rasters_sugar", "Sugar", "Soluble solids\ncontent", "\u00B0Brix"),
  list("06_Acidity/predicted_rasters", "Acidity", "Titratable\nacidity", "% malic"),
  list("08_LD_ratio/predicted_rasters", "LDratio", "L/D\nratio", ""),
  list("01_Bloom/predicted_rasters_bloom", "BloomDOY", "Full\nbloom", "DOY"),
  list("02_GDL/predicted_rasters", "GDL", "Growing day\nlength", "days"),
  list("03_Harvest/predicted_rasters_harvest_bloomGDL", "HarvestDOYg", "Harvest\ndate", "DOY")
)

panels <- lapply(spec, function(x) build_panel(x[[1]], x[[2]], x[[3]], x[[4]]))

fig <- patchwork::wrap_plots(panels, nrow = 2, ncol = 3) +
  patchwork::plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 8, face = "bold", family = FONT))

ggsave(file.path(OUT, "Fig5_delta_6panel_SSP585.png"), fig,
       width = 180, height = 120, units = "mm", dpi = 600,
       device = ragg::agg_png, bg = "white")
ggsave(file.path(OUT, "Fig5_delta_6panel_SSP585.tif"), fig,
       width = 180, height = 120, units = "mm", dpi = 600,
       device = ragg::agg_tiff, compression = "lzw", bg = "white")

message("Fig5 delta 6-panel map done.")
