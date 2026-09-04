# Shared constants, trait registry, and data loaders for ShinyApple.

ssp_codes  <- c("SSP126", "SSP245", "SSP370", "SSP585")
ssp_labels <- c(SSP126 = "SSP1-2.6", SSP245 = "SSP2-4.5",
                SSP370 = "SSP3-7.0", SSP585 = "SSP5-8.5")
ssp_colors <- c(SSP126 = "#173C66", SSP245 = "#F79420",
                SSP370 = "#E71D25", SSP585 = "#951B1E")

period_levels <- c("2021-2040", "2041-2060", "2061-2080", "2081-2100")
BASE_YRS <- c(2021, 2040)
END_YRS  <- c(2081, 2100)
FONT <- "sans"

regions <- tibble::tribble(
  ~Region,      ~lon,     ~lat,      ~elevation_m,
  "Gunwi",      128.57,   36.2399,   80.7,
  "Cheongsong", 129.16,   36.4332,   635.5,
  "Yeongju",    128.62,   36.8138,   135.5,
  "Jangsu",     127.52,   35.6664,   418.7,
  "Geochang",   127.91,   35.6836,   220.4,
  "Chungju",    127.99,   36.9770,   147.6,
  "Pocheon",    127.20,   37.8921,   216.8,
  "Hwaseong",   126.82,   37.1968,   45.7
)
region_by_elev <- regions$Region[order(-regions$elevation_m)]
region_by_lat  <- regions$Region[order(regions$lat)]

traits <- tibble::tribble(
  ~key,       ~label,                    ~unit,      ~fig2, ~fig5,
  "CIRG",     "Fruit color",             "CIRG",     TRUE,  FALSE,
  "SSC",      "Soluble solids content",  "\u00B0Brix", TRUE,  TRUE,
  "Acidity",  "Titratable acidity",      "% malic",  TRUE,  TRUE,
  "Firmness", "Fruit firmness",          "N/\u230011mm", TRUE,  FALSE,
  "LD",       "L/D ratio",               "",         TRUE,  TRUE,
  "Bloom",    "Full bloom",              "DOY",      TRUE,  TRUE,
  "GDL",      "Growing day length",      "days",     TRUE,  TRUE,
  "Harvest",  "Harvest date",            "DOY",      TRUE,  TRUE
)

theme_nf <- function(base_size = 12) {
  ggplot2::theme_bw(base_size = base_size, base_family = FONT) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      axis.ticks  = ggplot2::element_line(linewidth = 0.3),
      legend.key.size = grid::unit(4, "mm"),
      plot.tag = ggplot2::element_text(size = 14, face = "bold"),
      strip.background = ggplot2::element_rect(fill = "grey92", colour = "grey70")
    )
}

scale_scn_col <- function() {
  ggplot2::scale_colour_manual(
    values = ssp_colors, breaks = ssp_codes,
    labels = unname(ssp_labels[ssp_codes]), name = "Scenario"
  )
}
scale_scn_fill <- function() {
  ggplot2::scale_fill_manual(
    values = ssp_colors, breaks = ssp_codes,
    labels = unname(ssp_labels[ssp_codes]), name = "Scenario"
  )
}

app_root <- function() {
  if (nzchar(Sys.getenv("SHINYAPPLE_ROOT"))) return(Sys.getenv("SHINYAPPLE_ROOT"))
  if (file.exists(file.path(getwd(), "data", "national", "CIRG.csv"))) return(getwd())
  if (file.exists("data/national/CIRG.csv")) return(".")
  stop("Cannot find ShinyApple data/ directory. Setwd() to the app folder.")
}

data_path <- function(...) file.path(app_root(), "data", ...)

add_period <- function(df, year_col = "Year") {
  df$Period <- cut(
    df[[year_col]],
    breaks = c(2020, 2040, 2060, 2080, 2100),
    labels = period_levels, right = TRUE
  )
  df
}

unit_suffix <- function(unit) {
  # 벡터 입력 허용: app.R 은 traits$unit (길이 8) 을 그대로 넘긴다.
  # R 4.3 부터 `||` 가 길이 1 만 받으므로 ifelse 로 벡터화한다.
  ifelse(is.na(unit) | !nzchar(unit), "", sprintf(" (%s)", unit))
}

trait_label <- function(key) {
  row <- traits[traits$key == key, ]
  if (!nrow(row)) return(key)
  paste0(row$label, unit_suffix(row$unit))
}

load_national_one <- function(key) {
  d <- readr::read_csv(data_path("national", paste0(key, ".csv")), show_col_types = FALSE)
  mcol <- grep("^mean_", names(d), value = TRUE)[1]
  scol <- grep("^sd_",   names(d), value = TRUE)[1]
  d |>
    dplyr::transmute(
      key = key,
      Year = Year,
      Scenario = factor(Scenario, levels = ssp_codes),
      mean = .data[[mcol]],
      sd = if (length(scol)) .data[[scol]] else NA_real_
    ) |>
    dplyr::filter(!is.na(Scenario), is.finite(Year), is.finite(mean))
}

load_site_one <- function(key) {
  d <- readr::read_csv(data_path("site", paste0(key, ".csv")), show_col_types = FALSE)
  pcol <- grep("^Predicted_", names(d), value = TRUE)[1]
  d |>
    dplyr::transmute(
      key = key,
      Region = Region,
      Year = Year,
      Scenario = factor(Scenario, levels = ssp_codes),
      predicted = .data[[pcol]]
    ) |>
    add_period() |>
    dplyr::filter(!is.na(Scenario), !is.na(Period), is.finite(predicted))
}

cirg_from_lab <- function(L, a, b) {
  C <- sqrt(a^2 + b^2)
  h <- atan2(b, a) * 180 / pi
  h <- ifelse(h < 0, h + 360, h)
  (180 - h) / (L + C)
}

load_observations <- function() {
  d <- readr::read_csv(
    data_path("observations", "apple_quality_with_weather_available.csv"),
    show_col_types = FALSE
  )
  d$CIRG <- cirg_from_lab(d$`L.`, d$`a.`, d$`b.`)
  d |>
    dplyr::mutate(
      elevation = as.numeric(elevation),
      lat = as.numeric(lat)
    ) |>
    dplyr::filter(is.finite(CIRG), is.finite(elevation), is.finite(lat))
}

korea_outline <- function() {
  tryCatch(
    ggplot2::map_data("world", region = "South Korea"),
    error = function(e) {
      warning("Install the maps package for the Korea outline: ", conditionMessage(e))
      data.frame(long = numeric(), lat = numeric(), group = integer(), order = integer())
    }
  )
}

read_pct <- function(d, name) {
  d$Scenario <- factor(d$Scenario, ssp_codes)
  base <- d |>
    dplyr::filter(Year >= BASE_YRS[1], Year <= BASE_YRS[2]) |>
    dplyr::group_by(Scenario) |>
    dplyr::summarise(b = mean(mean, na.rm = TRUE), .groups = "drop")
  endp <- d |>
    dplyr::filter(Year >= END_YRS[1], Year <= END_YRS[2]) |>
    dplyr::group_by(Scenario) |>
    dplyr::summarise(e = mean(mean, na.rm = TRUE), .groups = "drop")
  dplyr::inner_join(base, endp, by = "Scenario") |>
    dplyr::mutate(pct = (e / b - 1) * 100, abs_change = e - b, name = name)
}

load_app_data <- function() {
  national <- dplyr::bind_rows(lapply(traits$key, load_national_one))
  site <- dplyr::bind_rows(lapply(traits$key, load_site_one))
  obs <- load_observations()
  area <- readr::read_csv(data_path("fig4_area", "Fig4_area_statistics.csv"),
                          show_col_types = FALSE)
  area$Scenario <- factor(area$Scenario, ssp_codes)
  area$lyr <- factor(area$lyr, period_levels)
  list(
    national = national,
    site = site,
    observations = obs,
    fig4_area = area,
    fig4_by_thr = readr::read_csv(
      data_path("fig4_area", "Fig4_area_by_threshold.csv"),
      show_col_types = FALSE
    ),
    korea = korea_outline()
  )
}

APP <- load_app_data()
