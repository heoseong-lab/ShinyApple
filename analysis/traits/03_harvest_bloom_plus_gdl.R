## [2026-08-24 폴더 재구성] 작업 폴더
setwd("D:/Climate_change_20260824/03_Harvest")

# =====================================================================
# 08_harvest_bloomGDL_v4.R  —  수확일(DOY) = 만개일 + GDL(v4), D 드라이브 경로
# ---------------------------------------------------------------------
# 정의: Harvest_DOY = Bloom_DOY(07_full_bloom) + GDL(6-1, v4 래스터)
#   기존 08_harvest_consistent.R 과 같은 구성이지만
#   (1) E:/ 대신 D:/ 경로를 쓰고,
#   (2) GDL 래스터를 v4(predicted_rasters_v4)로 바꾸며,
#   (3) 그 래스터가 Fig. 2g 가 읽는 national_predictions_GDL_v4.csv 와
#       같은 투영인지 먼저 검증하고,
#   (4) 기존 산출물(harvest_bloomGDL)을 덮어쓰지 않도록 harvest_bloomGDL_v4 에 저장한다.
# 사전 작업: E:\6-1\predicted_rasters_v4 를 D:\6-1\predicted_rasters_v4 로 복사
# 실행 후: fig1 / fig2 / Fig5(원고 Fig. 6) 스크립트의 경로 3곳을 _v4 폴더로 바꾸고 재실행
# =====================================================================
suppressMessages({ library(dplyr); library(terra); library(sf) })

BLOOM_DIR <- "D:/Climate_change_20260824/01_Bloom/predicted_rasters_bloom"      # BloomDOY_<SSP>_<year>.tif
GDL_DIR   <- "D:/Climate_change_20260824/02_GDL/predicted_rasters_v4"                  # GDL_<SSP>_<year>.tif (v4)
GDL_CSV   <- "D:/Climate_change_20260824/02_GDL/national_predictions_GDL_v4.csv"       # Fig. 2g 입력 (검증용)
BLOOM_CSV <- "D:/Climate_change_20260824/01_Bloom/national_predictions_bloom.csv"
OUT  <- "D:/Climate_change_20260824/03_Harvest_v4"
ROUT <- file.path(OUT, "predicted_rasters_harvest_bloomGDL")
dir.create(ROUT, showWarnings = FALSE, recursive = TRUE)

scenarios <- c("SSP126", "SSP245", "SSP370", "SSP585")
years     <- 2021:2100

regions <- data.frame(
  Region = c("Gunwi", "Cheongsong", "Yeongju", "Jangsu", "Geochang", "Chungju", "Pocheon", "Hwaseong"),
  lon = c(128.57, 129.16, 128.62, 127.52, 127.91, 127.99, 127.20, 126.82),
  lat = c(36.24, 36.43, 36.81, 35.65, 35.67, 36.97, 38.11, 37.20))
pts_nc <- vect(st_as_sf(regions, coords = c("lon", "lat"), crs = 4326))

# 정확명 우선, 없으면 _alt 파일 허용
ff <- function(dir, prefix, scn, yr) {
  f <- file.path(dir, sprintf("%s_%s_%d.tif", prefix, scn, yr))
  if (file.exists(f)) return(f)
  a <- list.files(dir, pattern = sprintf("^%s_%s_%d(_alt.*)?\\.tif$", prefix, scn, yr), full.names = TRUE)
  if (length(a)) a[1] else NA_character_
}

if (!dir.exists(BLOOM_DIR)) stop("만개 래스터 폴더가 없습니다: ", BLOOM_DIR)
if (!dir.exists(GDL_DIR))   stop("GDL v4 래스터 폴더가 없습니다: ", GDL_DIR,
                                 "\nE:\\6-1\\predicted_rasters_v4 를 D:\\6-1 로 복사한 뒤 다시 실행하십시오.")

# ---------------------------------------------------------------------
# 0. 검증: GDL v4 래스터의 국가 평균이 Fig. 2g의 CSV와 일치하는가
#    (6-1 스크립트는 같은 래스터에서 global mean 으로 CSV를 만들므로 차이가 ~0 이어야 함)
# ---------------------------------------------------------------------
gdl_csv <- read.csv(GDL_CSV)
chk <- data.frame()
for (scn in scenarios) for (yr in c(2021, 2040, 2060, 2080, 2100)) {
  gf <- ff(GDL_DIR, "GDL", scn, yr); if (is.na(gf)) next
  m_r <- as.numeric(global(rast(gf), "mean", na.rm = TRUE)[1, 1])
  m_c <- gdl_csv$mean_GDL[gdl_csv$Scenario == scn & gdl_csv$Year == yr]
  chk <- bind_rows(chk, data.frame(Scenario = scn, Year = yr, raster_mean = m_r,
                                   csv_mean = if (length(m_c)) m_c else NA, diff = m_r - (if (length(m_c)) m_c else NA)))
}
cat("\n[검증] GDL v4 래스터 vs national_predictions_GDL_v4.csv\n"); print(chk, digits = 5)
if (nrow(chk) == 0) stop("GDL 래스터를 찾지 못했습니다.")
if (max(abs(chk$diff), na.rm = TRUE) > 0.05)
  stop("GDL 래스터가 v4 CSV와 다릅니다 (최대 차 ", round(max(abs(chk$diff), na.rm = TRUE), 3),
       " d). predicted_rasters_v4 복사본이 맞는지 확인하십시오.")
cat("검증 통과: 래스터와 CSV가 같은 투영입니다.\n")

# ---------------------------------------------------------------------
# 1. 수확일 래스터 = 만개 + GDL
# ---------------------------------------------------------------------
future <- data.frame(); national <- data.frame(); n_done <- 0; missing <- character(0)
for (scn in scenarios) for (yr in years) {
  bf <- ff(BLOOM_DIR, "BloomDOY", scn, yr); gf <- ff(GDL_DIR, "GDL", scn, yr)
  if (is.na(bf) || is.na(gf)) { missing <- c(missing, sprintf("%s_%d", scn, yr)); next }
  br <- rast(bf); gr <- rast(gf)
  if (!compareGeom(br, gr, stopOnError = FALSE)) gr <- resample(gr, br)
  hv <- br + gr                                   # 수확 DOY = 만개 DOY + GDL
  names(hv) <- "Predicted_Harvest_DOY"
  writeRaster(hv, file.path(ROUT, sprintf("HarvestDOYg_%s_%d.tif", scn, yr)), overwrite = TRUE)
  ev <- terra::extract(hv, pts_nc)
  future <- bind_rows(future, data.frame(Region = regions$Region, Year = yr,
                                         Scenario = scn, Predicted_Harvest_DOY = ev[, 2]))
  national <- bind_rows(national, data.frame(Year = yr, Scenario = scn,
                 mean_Harvest_DOY = as.numeric(global(hv, "mean", na.rm = TRUE)[1, 1]),
                 sd_Harvest_DOY   = as.numeric(global(hv, "sd",   na.rm = TRUE)[1, 1])))
  n_done <- n_done + 1
  cat(sprintf("  %s %d\r", scn, yr))
}
cat(sprintf("\n래스터 %d개 생성", n_done))
if (length(missing)) cat(", 누락:", paste(missing, collapse = ", "))
cat("\n")
if (n_done == 0) stop("생성된 래스터가 없습니다. 파일명 접두사(BloomDOY_, GDL_)를 확인하십시오.")

write.csv(future,   file.path(OUT, "future_predictions_harvest_bloomGDL.csv"),   row.names = FALSE)
write.csv(national, file.path(OUT, "national_predictions_harvest_bloomGDL.csv"), row.names = FALSE)

# ---------------------------------------------------------------------
# 2. 원고 수치 요약: 기간평균과 2081-2100 - 2021-2040 (만개, GDL, 수확)
# ---------------------------------------------------------------------
bloom_csv <- read.csv(BLOOM_CSV)
add_period <- function(d) d %>% mutate(Period = cut(Year, c(2020, 2040, 2060, 2080, 2100),
                                        labels = c("2021-2040", "2041-2060", "2061-2080", "2081-2100")))
pm <- bind_rows(
  add_period(bloom_csv) %>% group_by(Scenario, Period) %>% summarise(value = mean(mean_Bloom_DOY), .groups = "drop") %>% mutate(var = "bloom"),
  add_period(gdl_csv)   %>% group_by(Scenario, Period) %>% summarise(value = mean(mean_GDL),       .groups = "drop") %>% mutate(var = "GDL"),
  add_period(national)  %>% group_by(Scenario, Period) %>% summarise(value = mean(mean_Harvest_DOY), .groups = "drop") %>% mutate(var = "harvest"))
wide <- pm %>% tidyr::pivot_wider(names_from = Period, values_from = value) %>%
  mutate(change_2081_2100_minus_2021_2040 = `2081-2100` - `2021-2040`) %>%
  arrange(var, Scenario)
cat("\n[기간평균과 세기말 변화]\n"); print(as.data.frame(wide), digits = 5)
write.csv(wide, file.path(OUT, "phenology_period_summary_v4.csv"), row.names = FALSE)

cat(sprintf("\nFig. 1b 라벨(SSP5-8.5): bloom %.1f d earlier, harvest %.1f d later, GDL +%.1f d\n",
            -wide$change_2081_2100_minus_2021_2040[wide$var == "bloom"   & wide$Scenario == "SSP585"],
             wide$change_2081_2100_minus_2021_2040[wide$var == "harvest" & wide$Scenario == "SSP585"],
             wide$change_2081_2100_minus_2021_2040[wide$var == "GDL"     & wide$Scenario == "SSP585"]))
cat("08 (harvest = bloom + GDL v4) done ->", OUT, "\n")
cat("다음 단계: fig1 line 92-93, fig2 line 42, Fig5 spec 의 경로를 _v4 폴더로 바꾼 뒤 재실행\n")
