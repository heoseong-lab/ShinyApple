plot_fig3 <- function(key = "CIRG") {
  d <- APP$site |>
    dplyr::filter(.data$key == .env$key) |>
    dplyr::mutate(Region = factor(Region, levels = region_by_elev)) |>
    dplyr::group_by(Region, Scenario, Period) |>
    dplyr::summarise(
      mean = mean(predicted, na.rm = TRUE),
      sd   = stats::sd(predicted, na.rm = TRUE),
      .groups = "drop"
    )

  ggplot(d, aes(Period, mean, colour = Scenario, group = Scenario)) +
    geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.15,
                  linewidth = 0.35, position = position_dodge(width = 0.4)) +
    geom_line(linewidth = 0.45, position = position_dodge(width = 0.4)) +
    geom_point(size = 1.4, position = position_dodge(width = 0.4)) +
    facet_wrap(~ Region, ncol = 4) +
    scale_scn_col() +
    labs(
      x = "Period",
      y = trait_label(key),
      caption = "Facets ordered by orchard elevation (high to low)."
    ) +
    theme_nf() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "bottom"
    )
}
