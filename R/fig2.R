plot_fig2_panel <- function(d) {
  key <- unique(d$key)
  ggplot(d, aes(Year, mean, colour = Scenario, fill = Scenario)) +
    geom_ribbon(aes(ymin = mean - sd, ymax = mean + sd), colour = NA, alpha = 0.10) +
    geom_line(alpha = 0.22, linewidth = 0.35) +
    geom_smooth(method = "loess", span = 0.35, se = FALSE, linewidth = 0.9) +
    scale_scn_col() + scale_scn_fill() +
    scale_x_continuous(breaks = seq(2020, 2100, 20),
                       limits = c(2021, 2100),
                       expand = expansion(mult = c(0.01, 0.01))) +
    labs(x = "Year", y = trait_label(key)) +
    theme_nf()
}

plot_fig2 <- function(keys = traits$key) {
  keys <- intersect(keys, traits$key)
  if (!length(keys)) {
    return(ggplot() + annotate("text", x = 0, y = 0, label = "Select at least one trait") + theme_void())
  }
  plots <- lapply(keys, function(k) {
    plot_fig2_panel(dplyr::filter(APP$national, key == k))
  })
  ncol <- if (length(plots) <= 4) length(plots) else 4
  patchwork::wrap_plots(plots, ncol = ncol, guides = "collect") +
    patchwork::plot_annotation(tag_levels = "a") &
    theme(legend.position = "bottom")
}
