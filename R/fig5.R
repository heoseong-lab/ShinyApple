site_delta <- function(key, ssp = "SSP585") {
  d <- APP$site |> dplyr::filter(.data$key == .env$key, Scenario == ssp)
  base <- d |>
    dplyr::filter(Period == "2021-2040") |>
    dplyr::group_by(Region) |>
    dplyr::summarise(base = mean(predicted, na.rm = TRUE), .groups = "drop")
  endp <- d |>
    dplyr::filter(Period == "2081-2100") |>
    dplyr::group_by(Region) |>
    dplyr::summarise(endp = mean(predicted, na.rm = TRUE), .groups = "drop")
  dplyr::inner_join(base, endp, by = "Region") |>
    dplyr::mutate(delta = endp - base) |>
    dplyr::left_join(regions, by = "Region")
}

plot_fig5_panel <- function(key, ssp = "SSP585") {
  d <- site_delta(key, ssp)
  kor <- APP$korea
  p <- ggplot()
  if (nrow(kor)) {
    p <- p + geom_polygon(
      data = kor, aes(long, lat, group = group),
      fill = "grey95", colour = "grey40", linewidth = 0.25
    )
  }
  p +
    geom_point(data = d, aes(lon, lat, fill = delta),
               shape = 21, size = 4.2, colour = "grey20") +
    ggrepel::geom_text_repel(
      data = d, aes(lon, lat, label = Region),
      size = 2.4, max.overlaps = Inf, seed = 1, segment.size = 0.2
    ) +
    scale_fill_gradient2(
      low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
      name = paste0("\u0394 ", trait_label(key))
    ) +
    coord_quickmap(xlim = c(125.6, 129.9), ylim = c(33.9, 38.9), expand = FALSE) +
    labs(x = NULL, y = NULL) +
    theme_nf(base_size = 10) +
    theme(
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      legend.position = "right"
    )
}

plot_fig5 <- function(ssp = "SSP585") {
  keys <- traits$key[traits$fig5]
  panels <- lapply(keys, plot_fig5_panel, ssp = ssp)
  patchwork::wrap_plots(panels, ncol = 3) +
    patchwork::plot_annotation(
      tag_levels = "a",
      caption = sprintf(
        "%s orchard-level change (2081-2100 minus 2021-2040). Raster \u0394 maps are not bundled.",
        ssp_labels[[ssp]]
      )
    )
}
