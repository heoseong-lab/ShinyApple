## [2026-08-24 폴더 재구성] 작업 폴더
setwd("D:/Climate_change_20260824/01_Bloom")

# =====================================================================
# 07_full_bloom.R  —  만개일(Full bloom DOY) GAMM + 미래 시나리오 투영
# ---------------------------------------------------------------------
# 설계: 봄 가온(forcing) 중심. 만개 전 '고정 달력창'(BLOOM_WIN)의 기상으로
#       만개 DOY를 예측 → 순환참조 방지(만개일 자체를 창 정의에 쓰지 않음).
# 출력: D:/Climate_change_20260824/01_Bloom/ 에 모델 적합 그림 + future/national CSV + 래스터
#       (다른 형질과 동일한 GAMM·래스터 투영 틀, 7-1 코드 구조를 따름)
# 실행: R에서 source("07_full_bloom.R"). 무거운 netCDF 처리 → 시간 소요.
# =====================================================================
suppressMessages({
  library(dplyr); library(lubridate); library(tidyr)
  library(terra); library(sf); library(mgcv); library(ggplot2)
})

## ---- 설정 -----------------------------------------------------------
PROJ     <- "D:/Climate_change_20260824"   # 프로젝트 루트 (끝 슬래시 금지)
NC_BASE  <- "D:"                     # SSP NetCDF 상위 폴더: D:/SSP1-26 ...
DATA_DIR <- file.path(PROJ, "00_Common")                      # apple/weather/dem 보유 폴더
OUT_DIR  <- file.path(PROJ, "01_Bloom")
RAS_DIR  <- file.path(OUT_DIR, "predicted_rasters_bloom")
dir.create(RAS_DIR, showWarnings = FALSE, recursive = TRUE)

BLOOM_WIN <- 32:100      # 만개 전 가온창: DOY 32(2/1)~100(4/10), 고정
GDD_BASE  <- 5           # 봄 GDD 기준온도(℃)
scenarios <- c("SSP126","SSP245","SSP370","SSP585")
ssp_dirs  <- c("SSP1-26","SSP2-45","SSP3-70","SSP5-85")
years     <- 2021:2100

## ---- 1. 보정 데이터 -------------------------------------------------
apple <- read.csv(file.path(DATA_DIR, "apple_fruit_quality.csv"), check.names = FALSE)
colnames(apple) <- make.names(colnames(apple))
apple <- apple %>%
  mutate(Full.bloom = as.Date(Full.bloom),
         Year = year(Full.bloom),
         Bloom_DOY = yday(Full.bloom)) %>%
  filter(!is.na(Bloom_DOY))

weather <- read.csv(file.path(DATA_DIR, "weather_data_all_v4.csv")) %>%
  mutate(date = as.Date(date), Year = year(date), DOY = yday(date))

regions <- data.frame(
  Region = c("Gunwi","Cheongsong","Yeongju","Jangsu","Geochang","Chungju","Pocheon","Hwaseong"),
  lon = c(128.57,129.16,128.62,127.52,127.91,127.99,127.20,126.82),
  lat = c(36.24,36.43,36.81,35.65,35.67,36.97,38.11,37.20))
dem <- rast(file.path(DATA_DIR, "Korea90m_GRS80.img"))
pts <- st_as_sf(regions, coords = c("lon","lat"), crs = 4326)
regions$elevation <- tryCatch(
  terra::extract(dem, vect(st_transform(pts, crs(dem))))[,2],
  error = function(e) c(90,635,135,419,220,148,217,46))

# 만개 전 창(BLOOM_WIN)의 가온 지표 — Region×Year
pre <- weather %>%
  filter(DOY %in% BLOOM_WIN) %>%
  group_by(Region, Year) %>%
  summarise(pre_avg_temp = mean(avg_temp, na.rm = TRUE),
            pre_max_temp = mean(max_temp, na.rm = TRUE),
            pre_min_temp = mean(min_temp, na.rm = TRUE),
            pre_gdd      = sum(pmax((max_temp + min_temp)/2 - GDD_BASE, 0), na.rm = TRUE),
            pre_solar    = mean(solar_radiation, na.rm = TRUE), .groups = "drop")

model_data <- apple %>%
  select(Region, Year, Bloom_DOY) %>%
  inner_join(pre, by = c("Region","Year")) %>%
  left_join(regions, by = "Region")

indep_vars <- c("pre_avg_temp","pre_max_temp","pre_min_temp","pre_gdd","pre_solar","elevation")
model_data <- drop_na(model_data, Bloom_DOY, all_of(indep_vars), lon, lat)
model_data$Region <- factor(model_data$Region)

# 표준화
scale_params <- list(); md_s <- model_data
for (v in indep_vars) {
  m <- mean(model_data[[v]]); s <- sd(model_data[[v]])
  scale_params[[v]] <- c(mean = m, sd = s)
  md_s[[v]] <- (model_data[[v]] - m) / s
}

## ---- 2. GAMM 적합 ---------------------------------------------------
form <- as.formula(paste0(
  "Bloom_DOY ~ ", paste0("s(", indep_vars, ", k = 4)", collapse = " + "),
  " + s(lon, lat, k = 8) + s(Region, bs = 're')"))
bloom_model <- gam(form, data = md_s, method = "REML", select = TRUE)
cat("\n--- Full bloom GAMM ---\n"); print(summary(bloom_model))

y <- md_s$Bloom_DOY; sst <- sum((y - mean(y))^2)
p_marg <- predict(bloom_model, exclude = "s(Region)")
p_full <- predict(bloom_model)
R2m <- 1 - sum((y - p_marg)^2)/sst
R2c <- 1 - sum((y - p_full)^2)/sst
model_data$pred <- as.numeric(p_full)
r2  <- cor(model_data$Bloom_DOY, model_data$pred)^2
rmse<- sqrt(mean((model_data$Bloom_DOY - model_data$pred)^2))
cat(sprintf("R2m=%.3f R2c=%.3f R2=%.3f RMSE=%.3f\n", R2m, R2c, r2, rmse))

p_fit <- ggplot(model_data, aes(Bloom_DOY, pred, fill = Region)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(shape = 21, size = 2.5, alpha = 0.85) +
  annotate("text", x = min(model_data$Bloom_DOY), y = max(model_data$pred),
           hjust = 0, vjust = 1,
           label = sprintf("R²m = %.3f\nR²c = %.3f\nR² = %.3f\nRMSE = %.2f",
                           R2m, R2c, r2, rmse)) +
  labs(x = "Observed full bloom (DOY)", y = "Predicted full bloom (DOY)") +
  theme_bw() + theme(legend.position = "right")
ggsave(file.path(OUT_DIR, "bloom_obs_vs_pred.png"), p_fit, width = 6, height = 5, dpi = 300)

## ---- 3. 미래 투영 ---------------------------------------------------
ref_region <- levels(md_s$Region)[1]; all_regions <- levels(md_s$Region)
pts_df <- regions[, c("Region","lon","lat")]
pts_nc <- vect(st_as_sf(pts_df, coords = c("lon","lat"), crs = 4326))
apply_scaling <- function(df) {
  for (v in indep_vars) { p <- scale_params[[v]]; df[[v]] <- (df[[v]] - p["mean"]) / p["sd"] }
  df
}
future_predictions <- data.frame(); national_predictions <- data.frame()
dem_res <- NULL; n_ok <- 0

# 한 해의 만개일 래스터를 계산(실패 시 NULL 반환) — 격자 불일치는 ta 기준 정렬
compute_year <- function(f) {
  ta <- rast(f$TA); tamax <- rast(f$TAMAX); tamin <- rast(f$TAMIN); si <- rast(f$SI)
  if (is.null(dem_res)) dem_res <<- resample(project(dem, ta[[1]]), ta[[1]], method = "bilinear")
  widx <- BLOOM_WIN[BLOOM_WIN <= nlyr(ta)]; if (!length(widx)) stop("시간 인덱스 없음")
  ta_w <- subset(ta, widx); tamax_w <- subset(tamax, widx)
  tamin_w <- subset(tamin, widx); si_w <- subset(si, widx)
  # 격자(extent/해상도) 불일치 시 ta_w 기준으로 정렬 → '+ extents do not match' 방지
  if (!compareGeom(ta_w, tamax_w, stopOnError = FALSE)) tamax_w <- resample(tamax_w, ta_w)
  if (!compareGeom(ta_w, tamin_w, stopOnError = FALSE)) tamin_w <- resample(tamin_w, ta_w)
  if (!compareGeom(ta_w, si_w,    stopOnError = FALSE)) si_w    <- resample(si_w,    ta_w)
  daily_gdd <- app((tamax_w + tamin_w)/2 - GDD_BASE, function(x) pmax(x, 0))
  sv <- rast(list(
    pre_avg_temp = mean(ta_w, na.rm = TRUE),  pre_max_temp = mean(tamax_w, na.rm = TRUE),
    pre_min_temp = mean(tamin_w, na.rm = TRUE), pre_gdd = sum(daily_gdd, na.rm = TRUE),
    pre_solar = mean(si_w, na.rm = TRUE),     elevation = dem_res))
  v_df <- as.data.frame(values(sv, dataframe = TRUE))
  xy <- terra::xyFromCell(sv, 1:ncell(sv))
  if (!terra::is.lonlat(sv))
    xy <- terra::crds(terra::project(terra::vect(xy, type="points", crs=terra::crs(sv)), "EPSG:4326"))
  v_df$lon <- xy[,1]; v_df$lat <- xy[,2]
  vi <- complete.cases(v_df); vals <- rep(NA, nrow(v_df))
  if (any(vi)) {
    vs <- apply_scaling(v_df[vi, , drop = FALSE]); vs$Region <- factor(ref_region, levels = all_regions)
    vals[vi] <- as.numeric(predict(bloom_model, newdata = vs, exclude = "s(Region)", newdata.guaranteed = TRUE))
  }
  pr <- sv[[1]]; values(pr) <- vals; names(pr) <- "Predicted_Bloom_DOY"; pr
}

for (s in seq_along(scenarios)) {
  scn <- scenarios[s]; sdir <- file.path(NC_BASE, ssp_dirs[s]); code <- scn
  if (!dir.exists(sdir)) { cat("skip(폴더없음):", scn, "(", sdir, ")\n"); next }
  cat("\nProcessing:", scn, " dir:", sdir, "\n")
  prev_pred <- NULL                                   # 시나리오마다 초기화
  for (yr in years) {
    cat(sprintf("  [%d]\r", yr))
    f <- list(); ok <- TRUE
    for (v in c("TA","TAMAX","TAMIN","SI")) {
      pat <- paste0("AR6_", code, "_.*_skorea_", v, "_.*_", yr, "\\.nc$")
      fs <- list.files(sdir, pattern = pat, recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
      if (!length(fs)) { ok <- FALSE; break }
      f[[v]] <- fs[1]
    }
    res <- if (!ok) NULL else
      tryCatch(compute_year(f), error = function(e) {
        cat("\n  [", scn, yr, "대체] ", conditionMessage(e), "\n"); NULL })
    if (is.null(res)) {                               # 실패/결측 → 이전 연도 데이터로 대체
      if (is.null(prev_pred)) next                    # 첫 해부터 실패면 건너뜀
      pr <- prev_pred
    } else { pr <- res; prev_pred <- res }

    writeRaster(pr, file.path(RAS_DIR, sprintf("BloomDOY_%s_%d.tif", scn, yr)), overwrite = TRUE)
    ev <- terra::extract(pr, pts_nc)
    future_predictions <- bind_rows(future_predictions,
      data.frame(Region = pts_df$Region, Year = yr, Scenario = scn, Predicted_Bloom_DOY = ev[,2]))
    national_predictions <- bind_rows(national_predictions,
      data.frame(Year = yr, Scenario = scn,
                 mean_Bloom_DOY = as.numeric(global(pr,"mean",na.rm=TRUE)[1,1]),
                 sd_Bloom_DOY   = as.numeric(global(pr,"sd",na.rm=TRUE)[1,1])))
    n_ok <- n_ok + 1
  }
}
cat("\n생성된 연도-격자 수:", n_ok, "\n")
if (nrow(future_predictions) == 0)
  stop("투영 결과 0행 — 위 [진단]/[오류] 메시지를 확인하세요(netCDF 경로/패턴 또는 예측 오류).")
write.csv(future_predictions,  file.path(OUT_DIR, "future_predictions_bloom.csv"), row.names = FALSE)
write.csv(national_predictions, file.path(OUT_DIR, "national_predictions_bloom.csv"), row.names = FALSE)
cat("\n07_full_bloom.R done →", OUT_DIR, " (", n_ok, "연도-격자)\n")
