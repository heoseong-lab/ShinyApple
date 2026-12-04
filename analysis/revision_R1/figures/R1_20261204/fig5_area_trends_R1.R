# =====================================================================
# fig4b_area_trends.R  --  Fig 4b: CIRG 임계값 초과 면적 추이 (4 SSP x 4 기간)
# ---------------------------------------------------------------------
#  - fig4_spatial_color.R 과 "완전히 동일한" 전처리(crop -> project -> agg)를
#    거친 격자에서 면적 통계를 산출한다. (EPSG:5179, 제주 제외)
#  - 산출물
#      output/Fig4_area_statistics.csv   전체 통계표 (시나리오 x 기간 x 지표)
#      output/Fig4_area_by_threshold.csv 본문 인용용 wide 표
#      output/Fig4b_area_trends.png/.tif 새 그래프
# =====================================================================
R1_DIR <- Sys.getenv("APPLE_R1_DIR", "H:/Climate_change_20260824/Figures/R1_20261204"); setwd(R1_DIR); source("00_setup_v4.R")   # regions, terra, sf, theme_nf, ssp_*
suppressMessages({library(tidyr); library(patchwork)})

OUT <- file.path(R1_DIR, "fig5_output"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

CRS_M    <- "EPSG:5179"
MAP_XLIM <- c(125.8, 129.8); MAP_YLIM <- c(34.2, 38.7)   # 제주 제외 (Fig4 와 동일)
RDIR     <- file.path(BASE, "04_CIRG", "predicted_rasters"); PREFIX <- "CIRG"
period_years <- list("2021-2040"=2021:2040, "2041-2060"=2041:2060,
                     "2061-2080"=2061:2080, "2081-2100"=2081:2100)
THRESH <- c(1.2, 1.4, 1.6, 2.0)      # 1.4 = 2021-2040 SSP5-8.5 영역평균(현재 착색 수준)

aoi_vect <- function(crs) terra::project(
  terra::vect(terra::ext(MAP_XLIM[1],MAP_XLIM[2],MAP_YLIM[1],MAP_YLIM[2]), crs = "EPSG:4326"), crs)
agg_to <- function(r, target = 8e5) { f <- floor(sqrt(terra::ncell(r)/target))
  if (f > 1) terra::aggregate(r, fact = f, fun = "mean", na.rm = TRUE) else r }

## ---- 1. 시나리오별 기간평균 스택 --------------------------------------
build_stack <- function(scn) {
  pr <- lapply(period_years, function(yrs) {
    fs <- file.path(RDIR, sprintf("%s_%s_%d.tif", PREFIX, scn, yrs)); fs <- fs[file.exists(fs)]
    terra::mean(terra::rast(fs)) })
  st <- terra::rast(pr); names(st) <- names(period_years)
  st <- terra::crop(st, aoi_vect(terra::crs(st)))
  st <- terra::project(st, CRS_M, method = "bilinear")
  agg_to(st)
}

## ---- 2. 격자 단위 면적 통계 -------------------------------------------
stats_one <- function(scn) {
  st  <- build_stack(scn)
  cell_km2 <- prod(terra::res(st)) / 1e6          # 투영 격자이므로 셀 면적 균일
  dfl <- as.data.frame(st, xy = TRUE, na.rm = TRUE) %>%
    tidyr::pivot_longer(-c(x, y), names_to = "lyr", values_to = "val") %>%
    mutate(lyr = factor(lyr, levels = names(period_years)))

  base <- dfl %>% group_by(lyr) %>%
    summarise(n_cells   = n(),
              land_km2  = n() * cell_km2,
              mean_cirg = mean(val),
              median_cirg = median(val),
              p90_cirg  = quantile(val, 0.90),
              max_cirg  = max(val),
              below_1.0_pct = 100 * mean(val < 1.0), .groups = "drop")

  thr <- lapply(THRESH, function(t) dfl %>% group_by(lyr) %>%
    summarise(threshold = t, share_pct = 100 * mean(val >= t),
              area_km2  = sum(val >= t) * cell_km2, .groups = "drop")) %>% bind_rows()

  list(base = base %>% mutate(Scenario = scn, cell_km2 = cell_km2, .before = 1),
       thr  = thr  %>% mutate(Scenario = scn, .before = 1))
}

message("computing area statistics for 4 scenarios x 4 periods ...")
res <- lapply(ssp_codes, function(s) { message("  - ", s); stats_one(s) })
BASE_TAB <- bind_rows(lapply(res, `[[`, "base"))
THR_TAB  <- bind_rows(lapply(res, `[[`, "thr")) %>%
  mutate(Scenario = factor(Scenario, ssp_codes),
         thr_lab  = factor(sprintf("CIRG \u2265 %.1f", threshold),
                           levels = sprintf("CIRG \u2265 %.1f", THRESH)))
BASE_TAB <- BASE_TAB %>% mutate(Scenario = factor(Scenario, ssp_codes))

## ---- 3. 표 저장 --------------------------------------------------------
readr::write_csv(
  full_join(THR_TAB %>% select(Scenario, lyr, threshold, share_pct, area_km2),
            BASE_TAB %>% select(Scenario, lyr, n_cells, cell_km2, land_km2,
                                mean_cirg, median_cirg, p90_cirg, max_cirg, below_1.0_pct),
            by = c("Scenario", "lyr")) %>% arrange(Scenario, threshold, lyr),
  file.path(OUT, "Fig4_area_statistics.csv"))

readr::write_csv(
  THR_TAB %>% mutate(cell = sprintf("%.2f%% (%.0f km2)", share_pct, area_km2)) %>%
    select(Scenario, threshold, lyr, cell) %>%
    tidyr::pivot_wider(names_from = lyr, values_from = cell) %>% arrange(Scenario, desc(threshold)),
  file.path(OUT, "Fig4_area_by_threshold.csv"))

cat("\n--- SSP5-8.5 (Fig.4 본문 인용값) ---\n")
print(THR_TAB %>% filter(Scenario == "SSP585") %>%
        select(thr_lab, lyr, share_pct, area_km2) %>%
        mutate(share_pct = round(share_pct, 2), area_km2 = round(area_km2)) %>% as.data.frame())
cat("\n--- 영역 요약 ---\n"); print(as.data.frame(BASE_TAB %>% mutate(across(where(is.numeric), ~round(.x, 3)))))

## ---- 4. 그래프 ---------------------------------------------------------
midyr <- c("2021-2040"=2030, "2041-2060"=2050, "2061-2080"=2070, "2081-2100"=2090)
THR_TAB  <- THR_TAB  %>% mutate(mid = midyr[as.character(lyr)])
BASE_TAB <- BASE_TAB %>% mutate(mid = midyr[as.character(lyr)])

sc_lab <- scale_colour_manual(values = ssp_colors, labels = ssp_labels, name = NULL)
x_ax   <- scale_x_continuous(breaks = midyr, labels = c("2030","2050","2070","2090"),
                             limits = c(2022, 2098), expand = expansion(mult = 0.02))

pa <- ggplot(THR_TAB, aes(mid, share_pct, colour = Scenario)) +
  geom_line(linewidth = 0.5) + geom_point(size = 0.9) +
  facet_wrap(~ thr_lab, nrow = 1, scales = "free_y") +
  sc_lab + x_ax +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "Land area above threshold (% of domain)", tag = "a") +
  theme_nf() + theme(legend.position = "none")

pb <- ggplot(BASE_TAB, aes(mid, mean_cirg, colour = Scenario)) +
  geom_hline(yintercept = 1.4, linetype = "22", linewidth = 0.3, colour = "grey45") +
  annotate("text", x = 2097, y = 1.412, label = "present-day domain mean (1.4)",
           hjust = 1, vjust = 0, size = 1.8, colour = "grey35", family = FONT) +
  geom_line(linewidth = 0.5) + geom_point(size = 0.9) +
  sc_lab + x_ax +
  scale_y_continuous(expand = expansion(mult = c(0.10, 0.06))) +
  labs(x = "Period (mid-year)", y = "Domain-mean CIRG", tag = "b") +
  theme_nf() + theme(legend.position = "none")

pc <- ggplot(BASE_TAB, aes(mid, below_1.0_pct, colour = Scenario)) +
  geom_line(linewidth = 0.5) + geom_point(size = 0.9) +
  sc_lab + x_ax +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Period (mid-year)", y = "Land below 1.0 CIRG (% of domain)", tag = "c") +
  theme_nf() +
  theme(legend.position = "inside", legend.position.inside = c(0.03, 0.97),
        legend.justification = c(0, 1), legend.background = element_blank(),
        legend.key = element_blank(), legend.key.size = unit(3, "mm"),
        legend.text = element_text(size = 5.5))

p <- pa / (pb | pc) + plot_layout(heights = c(1, 1))

ggsave(file.path(OUT, "Fig4b_area_trends.png"), p, width = 180, height = 105, units = "mm",
       dpi = 600, device = ragg::agg_png, bg = "white")
ggsave(file.path(OUT, "Fig4b_area_trends.tif"), p, width = 180, height = 105, units = "mm",
       dpi = 600, device = ragg::agg_tiff, compression = "lzw", bg = "white")
message("fig4b_area_trends.R done -> ", OUT)
