doy_date <- function(d) {
  dt <- as.Date(round(d) - 1, origin = "2023-01-01")
  mon <- c("Jan", "Feb", "Mar", "Apr", "May", "Jun",
           "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")
  sprintf("%s %d", mon[as.integer(format(dt, "%m"))], as.integer(format(dt, "%d")))
}

plot_fig1_map <- function() {
  kor <- APP$korea
  sites <- regions
  p <- ggplot()
  if (nrow(kor)) {
    p <- p + geom_polygon(
      data = kor, aes(long, lat, group = group),
      fill = "grey92", colour = "grey35", linewidth = 0.3
    )
  }
  p +
    geom_point(data = sites, aes(lon, lat, colour = elevation_m), size = 3.4) +
    ggrepel::geom_text_repel(
      data = sites, aes(lon, lat, label = Region),
      size = 3.2, min.segment.length = 0.15, max.overlaps = Inf, seed = 1
    ) +
    scale_colour_viridis_c(option = "D", name = "Elevation (m)") +
    coord_quickmap(xlim = c(125.6, 129.9), ylim = c(33.9, 38.9), expand = FALSE) +
    labs(x = "Longitude (\u00B0E)", y = "Latitude (\u00B0N)", tag = "a") +
    theme_nf() +
    theme(legend.position = "bottom")
}

plot_fig1_timeline <- function(ssp = "SSP585") {
  bloom <- APP$national |> dplyr::filter(key == "Bloom", Scenario == ssp)
  harv  <- APP$national |> dplyr::filter(key == "Harvest", Scenario == ssp)
  stopifnot(nrow(bloom) > 0, nrow(harv) > 0)

  period_doy <- function(d) {
    add_period(d) |>
      dplyr::filter(!is.na(Period)) |>
      dplyr::group_by(Period) |>
      dplyr::summarise(doy = mean(mean, na.rm = TRUE), .groups = "drop")
  }
  sm <- dplyr::left_join(
    period_doy(bloom) |> dplyr::rename(bloom = doy),
    period_doy(harv)  |> dplyr::rename(harv  = doy),
    by = "Period"
  ) |>
    dplyr::mutate(Period = factor(Period, rev(period_levels)))

  b_d <- sm$bloom[sm$Period == "2021-2040"] - sm$bloom[sm$Period == "2081-2100"]
  h_d <- sm$harv[sm$Period == "2081-2100"] - sm$harv[sm$Period == "2021-2040"]
  cap <- sprintf(
    "%s: bloom %.1f d earlier, harvest %.1f d later",
    ssp_labels[[ssp]], b_d, h_d
  )

  ggplot(sm, aes(y = Period)) +
    geom_segment(aes(x = bloom, xend = harv, yend = Period),
                 linewidth = 3.2, colour = ssp_colors[[ssp]], lineend = "butt") +
    geom_point(aes(x = bloom), size = 2.6, colour = "black", fill = ssp_colors[[ssp]], shape = 21) +
    geom_point(aes(x = harv),  size = 2.6, colour = "black", fill = ssp_colors[[ssp]], shape = 21) +
    annotate("text", x = min(sm$bloom), y = 4.45, label = "Full bloom",
             hjust = 0, size = 3.2, colour = "grey35") +
    annotate("text", x = max(sm$harv), y = 4.45, label = "Harvest",
             hjust = 1, size = 3.2, colour = "grey35") +
    scale_x_continuous(labels = doy_date) +
    labs(x = "Day of year", y = NULL, tag = "b", caption = cap) +
    theme_nf() +
    theme(plot.caption = element_text(hjust = 0, size = 10))
}

plot_fig1_cascade <- function() {
  qkeys <- c("Firmness", "SSC", "Acidity", "CIRG", "LD")
  qlabs <- c(
    Firmness = "Fruit\nfirmness",
    SSC = "Soluble\nsolids",
    Acidity = "Titratable\nacidity",
    CIRG = "Fruit\ncolor",
    LD = "L/D\nratio"
  )
  pct <- dplyr::bind_rows(lapply(qkeys, function(k) {
    read_pct(dplyr::filter(APP$national, key == k), qlabs[[k]])
  }))
  ord <- pct |>
    dplyr::filter(Scenario == "SSP585") |>
    dplyr::arrange(pct) |>
    dplyr::pull(name)
  pct$name <- factor(pct$name, levels = ord)
  lab585 <- pct |>
    dplyr::filter(Scenario == "SSP585") |>
    dplyr::mutate(lab = sprintf("%+.0f%%", pct))

  ggplot(pct, aes(pct, name)) +
    geom_vline(xintercept = 0, colour = "grey55", linewidth = 0.3, linetype = "dashed") +
    geom_line(aes(group = name), colour = "grey80", linewidth = 0.6) +
    geom_point(aes(colour = Scenario), size = 2.6) +
    geom_text(data = lab585, aes(label = lab),
              nudge_y = 0.28, size = 3.1, colour = "grey20") +
    scale_scn_col() +
    labs(x = "Projected change by 2081-2100 (%)", y = NULL, tag = "c") +
    theme_nf() +
    theme(
      legend.position = "bottom",
      axis.text.y = element_text(lineheight = 0.9, hjust = 0.5)
    )
}

plot_fig1 <- function(ssp = "SSP585") {
  pa <- plot_fig1_map()
  pb <- plot_fig1_timeline(ssp)
  pc <- plot_fig1_cascade()
  pa | (pb / pc)
}
