# =====================================================================
# 01_harvest_bloomGDL_v4.R  —  수확일(DOY) = 만개일 + GDL(v4 래스터)
# ---------------------------------------------------------------------
# 정의: Harvest_DOY = Bloom_DOY(8_FullBloom/predicted_rasters_bloom)
#                  + GDL(6-1/predicted_rasters_v4, 06_gdl_v4_project_only.R 산출)
#   - 기존 08_harvest_consistent.R 과 같은 셀 단위 덧셈
#   - 먼저 GDL v4 래스터의 국가 평균이 GDL_CSV(Fig. 2g 입력)와 일치하는지 검증
#   - 결과는 HARVEST_DIR(harvest_bloomGDL_v4)에 저장 (기존 harvest_bloomGDL 은 보존)
# =====================================================================
V4_DIR <- "D:/Climate_change_20260824/Figures/Figures_v4"   # 폴더를 옮기면 이 줄만 수정
setwd(V4_DIR)
source("00_setup_v4.R")

ROUT <- HARVEST_RASTER_DIR
dir.create(ROUT, showWarnings = FALSE, recursive = TRUE)
years <- 2021:2100
pts_nc <- terra::vect(sf::st_as_sf(regions, coords = c("lon", "lat"), crs = 4326))

ff <- function(dir, prefix, scn, yr) {
  f <- file.path(dir, sprintf("%s_%s_%d.tif", prefix, scn, yr))
  if (file.exists(f)) return(f)
  a <- list.files(dir, pattern = sprintf("^%s_%s_%d(_alt.*)?\\.tif$", prefix, scn, yr), full.names = TRUE)
  if (length(a)) a[1] else NA_character_
}

if (!dir.exists(BLOOM_RASTER_DIR)) stop("만개 래스터 폴더가 없습니다: ", BLOOM_RASTER_DIR)
if (!dir.exists(GDL_RASTER_DIR))   stop("GDL v4 래스터 폴더가 없습니다: ", GDL_RASTER_DIR,
                                        "\n06_gdl_v4_project_only.R 을 먼저 실행하십시오.")
check_inputs_v4(need_harvest = FALSE)

# ---------------------------------------------------------------------
# 0. 검증: GDL v4 래스터 국가 평균 vs GDL_CSV
# ---------------------------------------------------------------------
gdl_csv <- read.csv(GDL_CSV)
chk <- data.frame()
for (scn in ssp_codes) for (yr in c(2021, 2040, 2060, 2080, 2100)) {
  gf <- ff(GDL_RASTER_DIR, "GDL", scn, yr); if (is.na(gf)) next
  m_r <- as.numeric(terra::global(terra::rast(gf), "mean", na.rm = TRUE)[1, 1])
  m_c <- gdl_csv$mean_GDL[gdl_csv$Scenario == scn & gdl_csv$Year == yr]
  m_c <- if (length(m_c)) m_c[1] else NA_real_
  chk <- bind_rows(chk, data.frame(Scenario = scn, Year = yr, raster_mean = m_r, csv_mean = m_c, diff = m_r - m_c))
}
cat("\n[검증] GDL v4 래스터 vs ", basename(GDL_CSV), "\n"); print(chk, digits = 5)
if (nrow(chk) == 0) stop("GDL 래스터를 찾지 못했습니다.")
if (max(abs(chk$diff), na.rm = TRUE) > 0.05)
  stop("GDL 래스터가 CSV와 다릅니다 (최대 차 ", round(max(abs(chk$diff), na.rm = TRUE), 3),
       " d). 00_setup_v4.R 의 GDL_CSV 를 national_predictions_GDL_v4_rerun.csv 로 바꾸거나 래스터를 확인하십시오.")
cat("검증 통과: 래스터와 CSV가 같은 투영입니다.\n")

# ---------------------------------------------------------------------
# 1. 수확일 래스터 = 만개 + GDL
# ---------------------------------------------------------------------
future <- data.frame(); national <- data.frame(); n_done <- 0; missing <- character(0)
for (scn in ssp_codes) for (yr in years) {
  bf <- ff(BLOOM_RASTER_DIR, "BloomDOY", scn, yr); gf <- ff(GDL_RASTER_DIR, "GDL", scn, yr)
  if (is.na(bf) || is.na(gf)) { missing <- c(missing, sprintf("%s_%d", scn, yr)); next }
  br <- terra::rast(bf); gr <- terra::rast(gf)
  if (!terra::compareGeom(br, gr, stopOnError = FALSE)) gr <- terra::resample(gr, br)
  hv <- br + gr                                   # 수확 DOY = 만개 DOY + GDL
  names(hv) <- "Predicted_Harvest_DOY"
  terra::writeRaster(hv, file.path(ROUT, sprintf("HarvestDOYg_%s_%d.tif", scn, yr)), overwrite = TRUE)
  ev <- terra::extract(hv, pts_nc)
  future <- bind_rows(future, data.frame(Region = regions$Region, Year = yr,
                                         Scenario = scn, Predicted_Harvest_DOY = ev[, 2]))
  national <- bind_rows(national, data.frame(Year = yr, Scenario = scn,
                 mean_Harvest_DOY = as.numeric(terra::global(hv, "mean", na.rm = TRUE)[1, 1]),
                 sd_Harvest_DOY   = as.numeric(terra::global(hv, "sd",   na.rm = TRUE)[1, 1])))
  n_done <- n_done + 1
  cat(sprintf("  %s %d\r", scn, yr))
}
cat(sprintf("\n래스터 %d개 생성", n_done))
if (length(missing)) cat(", 누락:", paste(missing, collapse = ", "))
cat("\n")
if (n_done == 0) stop("생성된 래스터가 없습니다. 파일명 접두사(BloomDOY_, GDL_)를 확인하십시오.")

write.csv(future,   file.path(HARVEST_DIR, "future_predictions_harvest_bloomGDL.csv"),   row.names = FALSE)
write.csv(national, HARVEST_CSV, row.names = FALSE)

# ---------------------------------------------------------------------
# 2. 원고 수치 요약: 기간평균과 2081-2100 - 2021-2040 (만개, GDL, 수확)
# ---------------------------------------------------------------------
bloom_csv <- read.csv(BLOOM_CSV)
add_period <- function(d) d %>% mutate(Period = cut(Year, c(2020, 2040, 2060, 2080, 2100),
                                        labels = c("2021-2040", "2041-2060", "2061-2080", "2081-2100")))
pm <- bind_rows(
  add_period(bloom_csv) %>% group_by(Scenario, Period) %>% summarise(value = mean(mean_Bloom_DOY),   .groups = "drop") %>% mutate(var = "bloom"),
  add_period(gdl_csv)   %>% group_by(Scenario, Period) %>% summarise(value = mean(mean_GDL),         .groups = "drop") %>% mutate(var = "GDL"),
  add_period(national)  %>% group_by(Scenario, Period) %>% summarise(value = mean(mean_Harvest_DOY), .groups = "drop") %>% mutate(var = "harvest"))
wide <- pm %>% tidyr::pivot_wider(names_from = Period, values_from = value) %>%
  mutate(change_2081_2100_minus_2021_2040 = `2081-2100` - `2021-2040`) %>%
  arrange(var, Scenario)
cat("\n[기간평균과 세기말 변화]\n"); print(as.data.frame(wide), digits = 5)
write.csv(wide, file.path(OUTDIR, "phenology_period_summary_v4.csv"), row.names = FALSE)

g <- function(v, s) wide$change_2081_2100_minus_2021_2040[wide$var == v & wide$Scenario == s]
cat(sprintf("\nFig. 1b 라벨(SSP5-8.5): bloom %.1f d earlier, harvest %.1f d later, GDL +%.1f d\n",
            -g("bloom", "SSP585"), g("harvest", "SSP585"), g("GDL", "SSP585")))
cat("01 (harvest = bloom + GDL v4) done ->", HARVEST_DIR, "\n")
