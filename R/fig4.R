plot_fig4_rsm <- function() {
  d <- APP$observations
  rsm <- stats::lm(CIRG ~ poly(elevation, 2) + poly(lat, 2) + elevation:lat, data = d)
  grid <- expand.grid(
    elevation = seq(min(d$elevation), max(d$elevation), length.out = 120),
    lat       = seq(min(d$lat),       max(d$lat),       length.out = 120)
  )
  grid$CIRG <- stats::predict(rsm, newdata = grid)
  site_lab <- d |> dplyr::distinct(Region, elevation, lat)
  gyr <- c("#006837", "#1A9850", "#66BD63", "#A6D96A", "#D9EF8B",
           "#FFFFBF", "#FEE08B", "#FDAE61", "#F46D43", "#D73027", "#A50026")

  ggplot(grid, aes(elevation, lat)) +
    geom_raster(aes(fill = CIRG)) +
    geom_contour(aes(z = CIRG), colour = "grey30", linewidth = 0.25) +
    geom_point(data = site_lab, aes(elevation, lat), inherit.aes = FALSE,
               size = 1.6, colour = "black") +
    ggrepel::geom_text_repel(
      data = site_lab, aes(elevation, lat, label = Region), inherit.aes = FALSE,
      size = 3.2, fontface = "bold", min.segment.length = Inf,
      max.overlaps = Inf, seed = 1
    ) +
    scale_fill_gradientn(colours = gyr, name = "CIRG") +
    labs(x = "Elevation (m)", y = "Latitude (\u00B0N)", tag = "a") +
    theme_nf() +
    theme(legend.position = "right", panel.grid = element_blank())
}

plot_fig4_area <- function() {
  midyr <- c("2021-2040" = 2030, "2041-2060" = 2050,
             "2061-2080" = 2070, "2081-2100" = 2090)
  area <- APP$fig4_area |>
    dplyr::mutate(
      mid = unname(midyr[as.character(lyr)]),
      thr_lab = factor(
        sprintf("CIRG \u2265 %.1f", threshold),
        levels = sprintf("CIRG \u2265 %.1f", sort(unique(threshold)))
      )
    )
  base <- area |>
    dplyr::distinct(Scenario, lyr, mid, mean_cirg, below_1.0_pct)

  pa <- ggplot(area, aes(mid, share_pct, colour = Scenario)) +
    geom_line(linewidth = 0.6) + geom_point(size = 1.4) +
    facet_wrap(~ thr_lab, nrow = 1, scales = "free_y") +
    scale_scn_col() +
    scale_x_continuous(breaks = unname(midyr), labels = c("2030", "2050", "2070", "2090")) +
    labs(x = NULL, y = "Land area above threshold (% of domain)", tag = "b") +
    theme_nf() + theme(legend.position = "none")

  pb <- ggplot(base, aes(mid, mean_cirg, colour = Scenario)) +
    geom_hline(yintercept = 1.4, linetype = "22", linewidth = 0.35, colour = "grey45") +
    geom_line(linewidth = 0.6) + geom_point(size = 1.4) +
    scale_scn_col() +
    scale_x_continuous(breaks = unname(midyr), labels = c("2030", "2050", "2070", "2090")) +
    labs(x = "Period (mid-year)", y = "Domain-mean CIRG", tag = "c") +
    theme_nf() + theme(legend.position = "bottom")

  pa / pb
}

plot_fig4_sites <- function(ssp = "SSP585", period = "2081-2100") {
  d <- APP$site |>
    dplyr::filter(key == "CIRG", Scenario == ssp, Period == period) |>
    dplyr::group_by(Region) |>
    dplyr::summarise(CIRG = mean(predicted, na.rm = TRUE), .groups = "drop") |>
    dplyr::left_join(regions, by = "Region")
  kor <- APP$korea

  p <- ggplot()
  if (nrow(kor)) {
    p <- p + geom_polygon(
      data = kor, aes(long, lat, group = group),
      fill = "grey95", colour = "grey40", linewidth = 0.3
    )
  }
  p +
    geom_point(data = d, aes(lon, lat, fill = CIRG),
               shape = 21, size = 5, colour = "grey20") +
    ggrepel::geom_text_repel(
      data = d, aes(lon, lat, label = sprintf("%s\n%.2f", Region, CIRG)),
      size = 3, max.overlaps = Inf, seed = 1
    ) +
    scale_fill_gradientn(
      colours = c("#006837", "#FFFFBF", "#A50026"), name = "CIRG"
    ) +
    coord_quickmap(xlim = c(125.6, 129.9), ylim = c(33.9, 38.9), expand = FALSE) +
    labs(
      x = "Longitude (\u00B0E)", y = "Latitude (\u00B0N)", tag = "d",
      caption = sprintf(
        "%s, %s. Site means (national raster maps are not bundled with this app).",
        ssp_labels[[ssp]], period
      )
    ) +
    theme_nf()
}

plot_fig4 <- function(ssp = "SSP585", period = "2081-2100") {
  (plot_fig4_rsm() | plot_fig4_sites(ssp, period)) / plot_fig4_area()
}
