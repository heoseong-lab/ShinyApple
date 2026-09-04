## [2026-08-24 폴더 재구성] 작업 폴더
setwd("D:/Climate_change_20260824/03_Harvest")

# =====================================================================
# 08_harvest_consistent.R  —  수확일(DOY) = 만개일 + GDL
# ---------------------------------------------------------------------
# 정의: Harvest_DOY = Bloom_DOY(07) + GDL(6-1, 만개→수확 일수)
#   → GDL 증가가 수확일에 반영됨(일관). DAFB(7-1) 모형은 더 이상 사용하지 않음.
# 입력: 8_FullBloom/predicted_rasters_bloom/BloomDOY_*.tif (DOY)
#       6-1/predicted_rasters/GDL_*.tif (days)
# 출력: 8_FullBloom/harvest_bloomGDL/ (HarvestDOYg_*.tif + future/national CSV)
# =====================================================================
suppressMessages({ library(dplyr); library(terra); library(sf) })

BLOOM_DIR <- "D:/Climate_change_20260824/01_Bloom/predicted_rasters_bloom"   # BloomDOY (DOY)
GDL_DIR   <- "D:/Climate_change_20260824/02_GDL/predicted_rasters"                 # GDL (days)
OUT  <- "D:/Climate_change_20260824/03_Harvest"
ROUT <- file.path(OUT, "predicted_rasters_harvest_bloomGDL")
dir.create(ROUT, showWarnings = FALSE, recursive = TRUE)
scenarios <- c("SSP126","SSP245","SSP370","SSP585"); years <- 2021:2100

regions <- data.frame(
  Region = c("Gunwi","Cheongsong","Yeongju","Jangsu","Geochang","Chungju","Pocheon","Hwaseong"),
  lon = c(128.57,129.16,128.62,127.52,127.91,127.99,127.20,126.82),
  lat = c(36.24,36.43,36.81,35.65,35.67,36.97,38.11,37.20))
pts_nc <- vect(st_as_sf(regions, coords = c("lon","lat"), crs = 4326))

# 정확명 우선, 없으면 _alt 파일 허용
ff <- function(dir, prefix, scn, yr) {
  f <- file.path(dir, sprintf("%s_%s_%d.tif", prefix, scn, yr))
  if (file.exists(f)) return(f)
  a <- list.files(dir, pattern = sprintf("^%s_%s_%d(_alt.*)?\\.tif$", prefix, scn, yr), full.names = TRUE)
  if (length(a)) a[1] else NA_character_
}

future <- data.frame(); national <- data.frame()
for (scn in scenarios) for (yr in years) {
  bf <- ff(BLOOM_DIR, "BloomDOY", scn, yr); gf <- ff(GDL_DIR, "GDL", scn, yr)
  if (is.na(bf) || is.na(gf)) next
  br <- tryCatch(rast(bf), error = function(e) NULL)
  gr <- tryCatch(rast(gf), error = function(e) NULL)
  if (is.null(br) || is.null(gr)) next
  if (!compareGeom(br, gr, stopOnError = FALSE)) gr <- resample(gr, br)
  hv <- br + gr                                    # 수확 DOY = 만개 DOY + GDL
  names(hv) <- "Predicted_Harvest_DOY"
  writeRaster(hv, file.path(ROUT, sprintf("HarvestDOYg_%s_%d.tif", scn, yr)), overwrite = TRUE)
  ev <- terra::extract(hv, pts_nc)
  future <- bind_rows(future, data.frame(Region = regions$Region, Year = yr,
                                         Scenario = scn, Predicted_Harvest_DOY = ev[,2]))
  national <- bind_rows(national, data.frame(Year = yr, Scenario = scn,
                 mean_Harvest_DOY = as.numeric(global(hv,"mean",na.rm=TRUE)[1,1]),
                 sd_Harvest_DOY   = as.numeric(global(hv,"sd",na.rm=TRUE)[1,1])))
}

if (nrow(future) == 0) {                            # 래스터 없으면 CSV 조인 폴백
  message("래스터를 찾지 못해 CSV 조인으로 폴백합니다.")
  b <- read.csv("D:/Climate_change_20260824/01_Bloom/future_predictions_bloom.csv")
  g <- read.csv("D:/Climate_change_20260824/02_GDL/future_predictions_GDL_v4.csv")
  future <- inner_join(b, g, by = c("Region","Year","Scenario")) %>%
    transmute(Region, Year, Scenario, Predicted_Harvest_DOY = Predicted_Bloom_DOY + Predicted_GDL)
  national <- future %>% group_by(Year, Scenario) %>%
    summarise(mean_Harvest_DOY = mean(Predicted_Harvest_DOY, na.rm = TRUE),
              sd_Harvest_DOY   = sd(Predicted_Harvest_DOY, na.rm = TRUE), .groups = "drop")
}

write.csv(future,   file.path(OUT, "future_predictions_harvest_bloomGDL.csv"), row.names = FALSE)
write.csv(national, file.path(OUT, "national_predictions_harvest_bloomGDL.csv"), row.names = FALSE)
cat("08 (harvest = bloom + GDL) done →", OUT, "\n")
