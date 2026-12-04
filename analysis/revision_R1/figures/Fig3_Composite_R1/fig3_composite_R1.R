# =====================================================================
# fig3_composite.R  —  Fig3 = a(지점별 과피색) + b(반응표면) + c(flavour-phenology)
#   a: 고도순 facet + strip 고도색 + 고도 legend (수정판)
#   b: 반응표면 CIRG, 초록->빨강, 라벨박스 제거 (수정판)
#   c: SSC×Acidity tradeoff + PCA inset — theme_bw, 단위(% malic / °Brix), 글씨 축소
# =====================================================================
source(file.path(Sys.getenv("APPLE_FIG_SRC", "H:/Climate_change_20260824/Figures/Fig3_Composite/R1"), "00_setup_fig1_R1.R"))   # theme_nf, regions, ssp_*
suppressMessages({library(grid); library(cowplot); library(viridisLite)
                  library(ggrepel); library(tidyr); library(scales)})
RS <- Sys.getenv("APPLE_FIG_TAB", file.path(BASE, "Figures/Fig3_Composite/tables_R1"))

# =====================================================================
# PANEL A : 지점별 과피색 (고도순 facet + strip 고도색 + 고도 legend)
# =====================================================================
region_by_elev <- regions$Region[order(-regions$elevation_m)]
elev <- setNames(regions$elevation_m, regions$Region)
elev_col <- function(v) scales::gradient_n_pal(viridisLite::viridis(256, option = "D"))(
  scales::rescale(v, from = range(regions$elevation_m)))
region_cols <- elev_col(elev[region_by_elev])
lum <- function(h){ c <- col2rgb(h)/255; 0.299*c[1]+0.587*c[2]+0.114*c[3] }
text_cols <- ifelse(vapply(region_cols, lum, 0) < 0.5, "white", "black")

periods4 <- c("2021-2040","2041-2060","2061-2080","2081-2100")
da <- readr::read_csv(file.path(BASE, "04_CIRG/future_predictions_available.csv"), show_col_types = FALSE) %>%
  mutate(Scenario = factor(Scenario, ssp_codes),
         Region = factor(Region, levels = region_by_elev),
         Period = cut(Year, c(2020,2040,2060,2080,2100), labels = periods4, right = TRUE)) %>%
  filter(!is.na(Period)) %>% group_by(Region, Scenario, Period) %>%
  summarise(mean = mean(Predicted_CIRG, na.rm = TRUE),
            sd = sd(Predicted_CIRG, na.rm = TRUE), .groups = "drop")

pa0 <- ggplot(da, aes(Period, mean, colour = Scenario, group = Scenario)) +
  geom_errorbar(aes(ymin = mean-sd, ymax = mean+sd), width = .15, linewidth = .3,
                position = position_dodge(.4)) +
  geom_line(linewidth = .4, position = position_dodge(.4)) +
  geom_point(size = .9, position = position_dodge(.4)) +
  facet_wrap(~Region, ncol = 4) +
  scale_colour_manual(values = ssp_colors, breaks = ssp_codes, labels = ssp_labels, name = "Scenario") +
  labs(x = "Period", y = "Fruit color (CIRG)") +
  theme_nf() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 5), legend.position = "bottom",
        strip.text = element_text(face = "bold"),
        strip.background = element_rect(fill = "grey85", colour = "grey20", linewidth = 0.5))

gpa <- ggplotGrob(pa0)
sid <- which(grepl("^strip-t", gpa$layout$name)); sid <- sid[order(gpa$layout$t[sid], gpa$layout$l[sid])]
for (k in seq_along(sid)) {
  gt <- gpa$grobs[[sid[k]]]$grobs[[1]]; ch <- gt$children
  bnm <- grep("strip.background", names(ch), value = TRUE)[1]
  if (!is.na(bnm)) { r <- ch[[bnm]]; r$gp$fill <- region_cols[k]; r$gp$col <- "grey20"; r$gp$lwd <- .8; ch[[bnm]] <- r }
  for (nm in grep("strip.text", names(ch), value = TRUE)) { tg <- ch[[nm]]
    if (!is.null(tg$children)) { tc <- tg$children
      for (cj in seq_along(tc)) if (inherits(tc[[cj]], "text")) tc[[cj]]$gp$col <- text_cols[k]
      tg$children <- tc }; ch[[nm]] <- tg }
  gt$children <- ch; gpa$grobs[[sid[k]]]$grobs[[1]] <- gt
}
elev_leg <- cowplot::get_legend(
  ggplot(data.frame(x = 1, e = regions$elevation_m), aes(x, e, fill = e)) + geom_tile() +
    scale_fill_viridis_c(option = "D", name = "Elev. (m)",
      guide = guide_colourbar(barwidth = unit(1.3,"mm"), barheight = unit(7,"mm"))) +
    theme(legend.title = element_text(size = 4.6), legend.text = element_text(size = 4.0),
          legend.background = element_rect(fill = scales::alpha("white", .6), colour = NA),
          legend.margin = margin(0.5,0.5,0.5,0.5)))
panel_a <- cowplot::ggdraw() + cowplot::draw_grob(gpa) +
  cowplot::draw_grob(elev_leg, x = 0.060, y = 0.66, width = 0.07, height = 0.090)  # Cheongsong 좌측하단
panel_a
# =====================================================================
# PANEL B : 반응표면 (CIRG ~ 고도 x 위도), 초록->빨강
# =====================================================================
cirg_lab <- function(L,a,b){ C<-sqrt(a^2+b^2); h<-atan2(b,a)*180/pi; h<-ifelse(h<0,h+360,h); (180-h)/(L+C) }
db <- readr::read_csv(file.path(BASE, "04_CIRG/apple_quality_with_weather_available.csv"), show_col_types = FALSE)
db$CIRG <- cirg_lab(db$`L.`, db$`a.`, db$`b.`)
db <- db %>% mutate(elevation = as.numeric(elevation), lat = as.numeric(lat)) %>%
  filter(is.finite(CIRG), is.finite(elevation), is.finite(lat)) %>%
  filter(!(Region == "Chungju" & Year == 2024))   # [R1] invalid color record (CIRG 0.21) excluded: 62 valid site-years
message("panel b: site-years used = ", nrow(db))
rsm <- lm(CIRG ~ poly(elevation,2) + poly(lat,2) + elevation:lat, data = db)
gsurf <- expand.grid(elevation = seq(min(db$elevation), max(db$elevation), length.out = 120),
                     lat = seq(min(db$lat), max(db$lat), length.out = 120))
gsurf$CIRG <- predict(rsm, newdata = gsurf)
xr <- range(gsurf$elevation); yr <- range(gsurf$lat)
site_b <- db %>% distinct(Region, elevation, lat)
gyr <- c("#66BD63","#A6D96A","#D9EF8B","#FFFFBF","#FEE08B","#FDAE61","#F46D43","#D73027","#A50026")  # 옅은 녹색 시작
pb <- ggplot(gsurf, aes(elevation, lat)) +
  geom_raster(aes(fill = CIRG)) +
  geom_contour(aes(z = CIRG), colour = "grey30", linewidth = .22) +
  geom_point(data = site_b, aes(elevation, lat), inherit.aes = FALSE, size = 2, colour = "black") +
  ggrepel::geom_text_repel(data = site_b, aes(elevation, lat, label = Region), inherit.aes = FALSE,
    size = 2.0, colour = "black", min.segment.length = Inf, segment.colour = NA,
    box.padding = .18, point.padding = .12, force = .4, max.overlaps = Inf, xlim = xr, ylim = yr, seed = 1) +
  scale_fill_gradientn(colours = gyr, name = "Estimated\nfruit color\n(CIRG)") +
  scale_x_continuous(expand = expansion(mult = .02)) + scale_y_continuous(expand = expansion(mult = .02)) +
  labs(x = "Elevation (m)", y = "Latitude (°N)") +
  theme_bw(base_size = 7, base_family = "Arial") +
  theme(panel.grid = element_blank(), aspect.ratio = 1,  # x·y 비율 동일(정사각 패널)
        axis.title = element_text(size = 7), axis.text = element_text(size = 6),  # b·c 통일
        legend.position = c(.92,.92), legend.justification = c(1,1),
        legend.background = element_rect(fill = "white"), legend.key = element_rect(fill = NA),
        legend.title = element_text(size = 6, lineheight = .9), legend.text = element_text(size = 6),
        legend.key.width = unit(1,"mm"), legend.key.height = unit(3.5,"mm"))  # 크기 절반

# =====================================================================
# PANEL C : SSC × Acidity tradeoff + PCA inset  (theme_bw, 단위/글씨 수정)
# =====================================================================
sc <- readr::read_csv(file.path(RS, "fig4_scatter_ssc_acidity_ldratio_from_R.csv"), show_col_types = FALSE)
# [주의] lpos 좌표는 구판 산도 기준의 잔존 코드이며 현재 그림에 쓰이지 않는다
lpos <- tibble::tribble(~Region,~label_x,~label_y,
  "Pocheon",13.70,0.3102,"Cheongsong",13.86,0.2980,"Chungju",13.04,0.2876,"Jangsu",12.99,0.2820,
  "Gunwi",12.63,0.2754,"Geochang",12.30,0.2740,"Yeongju",12.18,0.2793,"Hwaseong",12.60,0.2210)
sc <- dplyr::left_join(sc, lpos, by = "Region")
cirg_lim <- range(sc$cirg_change, na.rm = TRUE); ld_lim <- range(sc$ld_ratio_change, na.rm = TRUE)

# [2026-08-27 축 자동화] 패널 c 의 축 범위를 데이터에서 계산한다.
#   기존에는 coord_cartesian(ylim = c(.219,.312)) 처럼 구판 산도 값에 고정돼 있어,
#   산도 gdd 수정으로 값이 약 +0.05 이동하자 8개 중 7개 점이 축 밖으로 나갔다.
#   여백 비율(약 6%)과 인셋 3개의 상대 위치는 원래 배치를 그대로 재현한다.
.xr <- range(sc$`SSC_2081-2100`,     na.rm = TRUE)
.yr <- range(sc$`Acidity_2081-2100`, na.rm = TRUE)
XLIM_C <- .xr + c(-.067, .059) * diff(.xr)
YLIM_C <- .yr + c(-.058, .050) * diff(.yr)
fx <- function(a, b) XLIM_C[1] + c(a, b) * diff(XLIM_C)
fy <- function(a, b) YLIM_C[1] + c(a, b) * diff(YLIM_C)
.cb <- c(fx(.026, .215), fy(.833, .995))    # 색 범례 (좌상)
.ld <- c(fx(.231, .456), fy(.801, 1.000))   # 크기 범례 (중상)
.pi <- c(fx(.462, 1.026), fy(-.022, .559))  # PCA 삽입도 (우하)

message(sprintf("[Fig3c] x %.2f-%.2f, y %.3f-%.3f | 모든 점이 범위 안: %s",
        XLIM_C[1], XLIM_C[2], YLIM_C[1], YLIM_C[2],
        all(sc$`SSC_2081-2100` >= XLIM_C[1] & sc$`SSC_2081-2100` <= XLIM_C[2] &
            sc$`Acidity_2081-2100` >= YLIM_C[1] & sc$`Acidity_2081-2100` <= YLIM_C[2])))

# --- PCA inset 재구성 (저장된 scores/loadings 사용) ---
pscore <- readr::read_csv(file.path(RS, "fig4_pca_scores_from_R.csv"), show_col_types = FALSE) %>%
  mutate(Period = factor(Period, c("Baseline","Late-century")))
pload  <- readr::read_csv(file.path(RS, "fig4_pca_loadings_from_R.csv"), show_col_types = FALSE)
pvar <- c(var(pscore$PC1), var(pscore$PC2)) / 4 * 100        # 4 표준화변수 -> 총분산 4
lscale <- min(max(abs(pscore$PC1))/max(abs(pload$PC1)), max(abs(pscore$PC2))/max(abs(pload$PC2))) * 0.84
plo <- pload %>% mutate(PC1_end = PC1*lscale, PC2_end = PC2*lscale)
rcodes <- c(Pocheon="P",Cheongsong="Cs",Chungju="Cj",Jangsu="J",Gunwi="Gw",Geochang="Gc",Yeongju="Y",Hwaseong="H")
sc$label <- paste0(sc$Region, " (", rcodes[sc$Region], ")")   # 지역명 + 약자
# [2026-08-27 라벨 충돌 방지] ggrepel 은 annotation_custom 으로 얹은 인셋(범례·PCA)의
#   존재를 모르므로 라벨을 그 위로 밀어 넣는다(Chungju 가 크기 범례와 겹쳤음).
#   인셋 영역을 빈 라벨의 '차단점' 격자로 채워 넣어 ggrepel 이 그 구역을 피하게 한다.
.blk_box <- function(b, nx = 7, ny = 5) {
  g <- expand.grid(x = seq(b[1], b[2], length.out = nx),
                   y = seq(b[3], b[4], length.out = ny))
  g$label <- ""; g
}
sc_lab <- rbind(
  data.frame(x = sc$`SSC_2081-2100`, y = sc$`Acidity_2081-2100`, label = sc$label),
  .blk_box(.cb), .blk_box(.ld), .blk_box(.pi)
)
pbase <- pscore %>% filter(Period == "Baseline") %>% mutate(code = rcodes[as.character(Region)])
parr <- pscore %>% mutate(key = if_else(Period=="Baseline","b","l")) %>%
  select(Region, key, PC1, PC2) %>% pivot_wider(names_from = key, values_from = c(PC1,PC2)) %>%
  mutate(dx = PC1_l-PC1_b, dy = PC2_l-PC2_b, dist = sqrt(dx^2+dy^2), g = 0.18,
         x2 = if_else(dist>g, PC1_l-dx/dist*g, PC1_l), y2 = if_else(dist>g, PC2_l-dy/dist*g, PC2_l))
xlim_p <- range(c(pscore$PC1, plo$PC1_end)); ylim_p <- range(c(pscore$PC2, plo$PC2_end))
xlim_p <- xlim_p + c(-.14,.14)*diff(xlim_p); ylim_p <- ylim_p + c(-.18,.18)*diff(ylim_p)

pca_inset <- ggplot() +
  geom_hline(yintercept = 0, colour = "grey78", linewidth = .16) +
  geom_vline(xintercept = 0, colour = "grey78", linewidth = .16) +
  geom_segment(data = parr, aes(PC1_b, PC2_b, xend = x2, yend = y2),
    arrow = arrow(length = unit(2.3,"pt"), type = "closed"), linewidth = .18, colour = "grey45", alpha = .9) +
  geom_segment(data = plo, aes(0, 0, xend = PC1_end, yend = PC2_end),
    arrow = arrow(length = unit(3,"pt"), type = "closed"), linewidth = .22, colour = "#B2182B") +
  ggrepel::geom_text_repel(data = plo, aes(PC1_end, PC2_end, label = trait_label),
    family = "Arial", fontface = "bold", size = 1.35, colour = "#B2182B", seed = 2,
    min.segment.length = Inf, box.padding = .12, segment.colour = "#B2182B", segment.size = .15, max.overlaps = Inf) +
  geom_point(data = pscore, aes(PC1, PC2, fill = Period), shape = 21, colour = "grey15", stroke = .2, size = 3.0) +
  geom_text(data = pbase, aes(PC1, PC2, label = code), colour = "grey10", family = "Arial",
            fontface = "bold", size = 1.7) +
  scale_fill_manual(values = c(Baseline = "white", `Late-century` = "grey15"),
    labels = c(Baseline = "2018-2025", `Late-century` = "2081-2100 (SSP5-8.5)"), name = NULL) +
  coord_cartesian(xlim = xlim_p, ylim = ylim_p, clip = "off") +
  labs(x = sprintf("PC1 (%.0f%%)", pvar[1]), y = sprintf("PC2 (%.0f%%)", pvar[2])) +
  theme_classic(base_family = "Arial", base_size = 5) +
  theme(axis.title = element_text(size = 4.6), axis.text = element_text(size = 4.2, colour = "grey25"),
        axis.line = element_line(linewidth = .18, colour = "grey35"), axis.ticks = element_line(linewidth = .18),
        legend.position = "bottom", legend.key.size = unit(3,"pt"), legend.text = element_text(size = 4.2),
        plot.background = element_rect(fill = "white", colour = "grey70", linewidth = .25),
        plot.margin = margin(2,3,1,3))

mk_cb <- function() ggplot(tibble::tibble(x = seq(0,1,length.out = 80),
    cirg_change = seq(cirg_lim[1], cirg_lim[2], length.out = 80)), aes(x, .48, fill = cirg_change)) +
  geom_tile(width = .014, height = .16) +
  scale_fill_gradient(low = "#2166AC", high = "#D73027", limits = cirg_lim, guide = "none") +
  annotate("text", x = .5, y = .82, label = "CIRG change", family = "Arial", fontface = "bold", size = 1.9) +
  annotate("text", x = c(0,1), y = .18, label = label_number(accuracy = .01)(cirg_lim), family = "Arial", size = 1.6) +
  coord_cartesian(xlim = c(-.12,1.12), ylim = c(0,1), clip = "off") + theme_void(base_family = "Arial") +
  theme(plot.background = element_rect(fill = scales::alpha("white",.9), colour = NA),
        plot.margin = margin(1,2,1,2))
mk_ld <- function() ggplot(tibble::tibble(x = c(.14,.5,.86), y = .46, ld_ratio_change = c(.03,.04,.05),
    label = c("0.03","0.04","0.05")), aes(x, y)) +
  geom_point(aes(size = ld_ratio_change), shape = 21, fill = "white", colour = "grey15", stroke = .22) +
  geom_text(aes(y = .14, label = label), family = "Arial", size = 1.6) +
  annotate("text", x = .5, y = .85, label = "L/D ratio\nchange", family = "Arial", fontface = "bold", size = 1.8, lineheight = .78) +
  scale_size_continuous(range = c(1.8,4.6), limits = ld_lim, guide = "none") +
  coord_cartesian(xlim = c(0,1), ylim = c(0,1), clip = "off") + theme_void(base_family = "Arial") +
  theme(plot.background = element_rect(fill = scales::alpha("white",.9), colour = NA),
        plot.margin = margin(1,2,1,2))

pc <- ggplot(sc, aes(`SSC_2081-2100`, `Acidity_2081-2100`)) +
  geom_point(aes(fill = cirg_change, size = ld_ratio_change), shape = 21, colour = "grey15", stroke = .25, alpha = .95) +
  ggrepel::geom_text_repel(data = sc_lab, aes(x, y, label = label), inherit.aes = FALSE,
    family = "Arial", size = 2.0, colour = "grey10",
    min.segment.length = 0, segment.colour = "grey50", segment.size = 0.3, segment.alpha = 0.8,
    box.padding = 0.8, point.padding = 0.5, force = 2, max.overlaps = Inf, seed = 1) +
  scale_fill_gradient(low = "#2166AC", high = "#D73027", limits = cirg_lim, guide = "none") +
  scale_size_continuous(range = c(1.8,4.6), limits = ld_lim, guide = "none") +
  labs(x = "Soluble solids content (°Brix)", y = "Titratable acidity (% malic)") +
  coord_cartesian(xlim = XLIM_C, ylim = YLIM_C, clip = "on") +
  annotation_custom(ggplotGrob(mk_cb()),   .cb[1], .cb[2], .cb[3], .cb[4]) +
  annotation_custom(ggplotGrob(mk_ld()),   .ld[1], .ld[2], .ld[3], .ld[4]) +
  annotation_custom(ggplotGrob(pca_inset), .pi[1], .pi[2], .pi[3], .pi[4]) +
  theme_bw(base_size = 7, base_family = "Arial") +
  theme(aspect.ratio = 1,  # x·y 비율 동일(정사각 패널)
        axis.title = element_text(size = 7), axis.text = element_text(size = 6),  # b·c 통일
        panel.grid.major = element_line(colour = "grey88", linewidth = .2), panel.grid.minor = element_blank())

# =====================================================================
# 합성
# =====================================================================
bottom <- cowplot::plot_grid(pb, pc, ncol = 2, labels = c("b","c"), label_size = 11, rel_widths = c(1, 1))
fig3 <- cowplot::plot_grid(panel_a, bottom, ncol = 1, rel_heights = c(1, 1.0),
                           labels = c("a",""), label_size = 11)

OUT <- OUTDIR
ggsave(file.path(OUT, "Fig3_composite_R1.png"), fig3, width = 180, height = 178, units = "mm",
       dpi = 600, device = ragg::agg_png, bg = "white")
ggsave(file.path(OUT, "Fig3_composite_R1.tif"), fig3, width = 180, height = 178, units = "mm",
       dpi = 600, device = ragg::agg_tiff, compression = "lzw", bg = "white")
message("fig3_composite.R done.")
