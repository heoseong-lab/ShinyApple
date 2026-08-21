# =====================================================================
# fig3_site_color_by_elevation.R
#   Fig3 (과피색 CIRG 지점별, facet_wrap) — 고도 높->낮 순 배치
#   + facet strip 배경색 = Fig1a의 region 색(고도 viridis)
#   + Cheongsong 패널 좌측하단에 고도 colorbar legend 삽입(축소)
# =====================================================================
source("D:/Fig1_Phenology_Cascade_20260629/00_setup_fig1.R")  # regions, ssp_*, theme_nf
suppressMessages({library(grid); library(cowplot); library(viridisLite)})

OUT <- "D:/Fig3_SiteColor_Elevation_20260630/output"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ---- 고도순(고->저) + Fig1a 와 동일한 viridis 색 ----------------------
region_by_elev <- regions$Region[order(-regions$elevation_m)]
elev <- setNames(regions$elevation_m, regions$Region)
elev_col <- function(v) scales::gradient_n_pal(viridisLite::viridis(256, option = "D"))(
  scales::rescale(v, from = range(regions$elevation_m)))
region_cols <- elev_col(elev[region_by_elev])               # facet 순서대로
lum <- function(hex){ c <- col2rgb(hex)/255; 0.299*c[1]+0.587*c[2]+0.114*c[3] }
text_cols  <- ifelse(vapply(region_cols, lum, 0) < 0.5, "white", "black")

# ---- 데이터 + 기간 요약 ----------------------------------------------
periods4 <- c("2021-2040", "2041-2060", "2061-2080", "2081-2100")
d <- readr::read_csv("D:/1-1/future_predictions_available.csv", show_col_types = FALSE) %>%
  mutate(Scenario = factor(Scenario, ssp_codes),
         Region   = factor(Region, levels = region_by_elev),
         Period   = cut(Year, breaks = c(2020,2040,2060,2080,2100),
                        labels = periods4, right = TRUE)) %>%
  filter(!is.na(Period)) %>%
  group_by(Region, Scenario, Period) %>%
  summarise(mean = mean(Predicted_CIRG, na.rm = TRUE),
            sd   = sd(Predicted_CIRG,   na.rm = TRUE), .groups = "drop")

p <- ggplot(d, aes(Period, mean, colour = Scenario, group = Scenario)) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.15,
                linewidth = 0.3, position = position_dodge(width = 0.4)) +
  geom_line(linewidth = 0.4, position = position_dodge(width = 0.4)) +
  geom_point(size = 0.9, position = position_dodge(width = 0.4)) +
  facet_wrap(~ Region, ncol = 4) +
  scale_colour_manual(values = ssp_colors, breaks = ssp_codes,
                      labels = ssp_labels, name = "Scenario") +
  labs(x = "Period", y = "Fruit color (CIRG)") +
  theme_nf() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 5),
        legend.position = "bottom",
        strip.text = element_text(face = "bold"),
        # theme_nf 의 strip.background=element_blank() 를 실제 rect 로 복원(아래 gtable에서 색 채움)
        strip.background = element_rect(fill = "grey85", colour = "grey20", linewidth = 0.5))

# ---- facet strip 배경/글자색을 region 색으로 (gtable 편집) ------------
gp <- ggplotGrob(p)
sid <- which(grepl("^strip-t", gp$layout$name))
sid <- sid[order(gp$layout$t[sid], gp$layout$l[sid])]   # 행우선(facet 순서)
for (k in seq_along(sid)) {
  gt <- gp$grobs[[sid[k]]]$grobs[[1]]                    # strip.gTree
  ch <- gt$children
  bnm <- grep("strip.background", names(ch), value = TRUE)[1]   # 배경 rect
  if (!is.na(bnm)) {
    r <- ch[[bnm]]; r$gp$fill <- region_cols[k]; r$gp$col <- "grey20"; r$gp$lwd <- 0.8
    ch[[bnm]] <- r
  }
  for (nm in grep("strip.text", names(ch), value = TRUE)) {     # 글자색 대비
    tg <- ch[[nm]]
    if (!is.null(tg$children)) { tc <- tg$children
      for (cj in seq_along(tc)) if (inherits(tc[[cj]], "text")) tc[[cj]]$gp$col <- text_cols[k]
      tg$children <- tc }
    ch[[nm]] <- tg
  }
  gt$children <- ch
  gp$grobs[[sid[k]]]$grobs[[1]] <- gt
}

# ---- 고도 colorbar legend grob (축소) --------------------------------
pcb <- ggplot(data.frame(x = 1, e = regions$elevation_m), aes(x, e, fill = e)) +
  geom_tile() +
  scale_fill_viridis_c(option = "D", name = "Elevation (m)",
                       guide = guide_colourbar(barwidth = unit(1.8, "mm"),
                                               barheight = unit(11, "mm"))) +
  theme(legend.title = element_text(size = 5.5), legend.text = element_text(size = 4.8),
        legend.background = element_rect(fill = scales::alpha("white", 0.6), colour = NA),
        legend.margin = margin(1, 1, 1, 1))
legend_grob <- cowplot::get_legend(pcb)

# ---- 합성: 전체 그림 + Cheongsong 좌하단에 legend 삽입 ----------------
final <- cowplot::ggdraw() +
  cowplot::draw_grob(gp) +
  cowplot::draw_grob(legend_grob, x = 0.045, y = 0.62, width = 0.12, height = 0.14)

ggsave(file.path(OUT, "Fig3_site_color_by_elevation.png"), final,
       width = 180, height = 110, units = "mm", dpi = 900, device = ragg::agg_png)
ggsave(file.path(OUT, "Fig3_site_color_by_elevation.tif"), final,
       width = 180, height = 110, units = "mm", dpi = 900,
       device = ragg::agg_tiff, compression = "lzw")
cat("고도순:", paste(region_by_elev, collapse = " > "), "\n")
message("fig3_site_color_by_elevation.R done.")
