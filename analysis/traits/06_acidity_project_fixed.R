# =====================================================================
# 05_acidity_project_only_fixed.R — 산도 재투영 (gdd 버그 수정판, 모형 재적합 없음)
# ---------------------------------------------------------------------
# 배경: 발표된 산도 투영(main_analysis_basic.R 6절)은
#         gdd = sum(max(ta_g - 10, 0))
#       로 계산했는데, terra 의 max(스택, 0)은 층을 하나로 접으므로 투영 gdd 가
#       계절 적산(보정 범위 1728-2708 °C·d)이 아니라 '일 최대 초과값'(약 15-25)
#       이 되었다 (04_check_acidity_gdd.R 로 확정: SSP585 2095 에서 23.9 대
#       3035.7; 이 값으로 예측하면 발표 CSV 0.247 이 정확히 재현됨).
# 이 스크립트: 저장된 모형(best_acidity_model_gamm.rds)을 그대로 쓰고,
#       gdd 만 올바른 적산(ifel)으로 바꿔 2021-2100 x 4 시나리오를 재투영한다.
#       그 외 모든 규칙(창 앵커, 월강수 매핑, RE 제외, 이월 로직)은 원본과 동일.
# 출력(원본은 건드리지 않음):
#       predicted_rasters_fixed/Acidity_<SSP>_<year>.tif  (320장)
#       national_predictions_acidity_fixed.csv
#       future_predictions_acidity_fixed.csv
#       acidity_fix_comparison.csv  (구 CSV 와 기간평균 대조)
# 소요: 연도당 약 30-60초, 총 3-6시간 (야간 실행 권장)
# 이후: 대조표 확인 -> 파일 교체(안내에 따름) -> Fig 1c/2c/3c/6b 재생성
# =====================================================================
suppressMessages({
  library(dplyr); library(lubridate); library(terra); library(sf); library(mgcv)
})

WORK    <- "D:/Climate_change_20260824/06_Acidity"
COMMON  <- "D:/Climate_change_20260824/00_Common"
NC_BASE <- "D:"
setwd(WORK)

scenarios      <- c("SSP126", "SSP245", "SSP370", "SSP585")
ssp_dirs       <- c("SSP1-26", "SSP2-45", "SSP3-70", "SSP5-85")
scenario_codes <- c("SSP126", "SSP245", "SSP370", "SSP585")
years          <- 2021:2100
OUT_DIR        <- "predicted_rasters_fixed"
dir.create(OUT_DIR, showWarnings = FALSE)

## ---- 1. 모형·지점·물후 앵커 (원본 6절과 동일하게 재구성) --------------
best_model <- readRDS("best_acidity_model_gamm.rds")
if (is.list(best_model) && !is.null(best_model$gam)) best_model <- best_model$gam
ref_region_level  <- levels(best_model$model$Region)[1]
all_region_levels <- levels(best_model$model$Region)

# 모형이 실제 사용하는 1차원 평활 공변량 (재적합 없이 RDS 에서 추출)
selected_vars <- setdiff(
  unlist(lapply(best_model$smooth, function(s) if (length(s$term) == 1) s$term else NULL)),
  c("Region", "Year"))
cat("모형 공변량:", paste(selected_vars, collapse = ", "), "\n")

ap <- read.csv(file.path(COMMON, "apple_fruit_quality.csv"), check.names = FALSE)
names(ap) <- make.names(names(ap))
nat_fb <- round(mean(yday(as.Date(ap$Full.bloom)),    na.rm = TRUE))
nat_rp <- round(mean(yday(as.Date(ap$Ripening.date)), na.rm = TRUE))
nat_col_st    <- max(1, nat_rp - 40)
nat_late_start<- max(nat_fb, nat_rp - 60)
cat(sprintf("물후 앵커: bloom DOY %d, ripening DOY %d (기대값 113, 302)\n", nat_fb, nat_rp))

regions <- data.frame(
  Region = c("Gunwi","Cheongsong","Yeongju","Jangsu","Geochang","Chungju","Pocheon","Hwaseong"),
  lon = c(128.57,129.16,128.62,127.52,127.91,127.99,127.20,126.82),
  lat = c(36.24,36.43,36.81,35.65,35.67,36.97,38.11,37.20))
pts_df <- regions %>% dplyr::select(Region, lon, lat)
pts_nc <- vect(st_as_sf(pts_df, coords = c("lon", "lat"), crs = 4326))

dem <- rast(file.path(COMMON, "Korea90m_GRS80.img"))
dem_res <- NULL

future_predictions   <- data.frame()
national_predictions <- data.frame()

## ---- 2. 투영 루프 ----------------------------------------------------
for (s in seq_along(scenarios)) {
  scenario_name <- scenarios[s]
  ssp_dir <- file.path(NC_BASE, ssp_dirs[s])
  s_code  <- scenario_codes[s]
  cat("\nProcessing:", scenario_name, "...\n")
  if (!dir.exists(ssp_dir)) { cat("  - 폴더 없음, 건너뜀\n"); next }

  rn_file <- list.files(ssp_dir, pattern = paste0("AR6_", s_code, ".*_RN_.*\\.nc$"),
                        recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  rn_raster <- if (length(rn_file)) tryCatch(rast(rn_file[1]), error = function(e) NULL) else NULL
  prev_pred_raster <- NULL

  for (yr in years) {
    t0 <- Sys.time()
    nc <- list(); is_error <- FALSE
    for (v in c("TA", "TAMAX", "TAMIN", "SI")) {
      f <- list.files(ssp_dir, pattern = paste0("AR6_", s_code, "_.*_skorea_", v, "_.*_", yr, "\\.nc$"),
                      recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
      if (!length(f)) { is_error <- TRUE; break }
      nc[[v]] <- f[1]
    }

    fallback <- function(msg = "") {
      if (msg != "") cat(sprintf("\n  [%d] %s -> 전년도 재활용\n", yr, msg))
      if (!is.null(prev_pred_raster)) {
        writeRaster(prev_pred_raster,
                    file.path(OUT_DIR, sprintf("Acidity_%s_%d.tif", scenario_name, yr)),
                    overwrite = TRUE)
        ev <- terra::extract(prev_pred_raster, pts_nc)
        future_predictions <<- bind_rows(future_predictions,
          data.frame(Region = pts_df$Region, Year = yr, Scenario = scenario_name,
                     Predicted_Acidity = ev[, 2]))
        national_predictions <<- bind_rows(national_predictions,
          data.frame(Year = yr, Scenario = scenario_name,
                     mean_Acidity = as.numeric(global(prev_pred_raster, "mean", na.rm = TRUE)[1, 1]),
                     sd_Acidity   = as.numeric(global(prev_pred_raster, "sd",   na.rm = TRUE)[1, 1])))
      }
    }
    if (is_error || is.null(rn_raster)) { fallback("입력 NC 부족"); next }

    ta    <- tryCatch(rast(nc$TA),    error = function(e) NULL)
    tamin <- tryCatch(rast(nc$TAMIN), error = function(e) NULL)
    si    <- tryCatch(rast(nc$SI),    error = function(e) NULL)
    if (is.null(ta) || is.null(tamin) || is.null(si)) { fallback("NC 로드 실패"); next }
    if (is.null(dem_res)) dem_res <- resample(project(dem, ta[[1]]), ta[[1]], method = "bilinear")

    v_g <- (nat_fb:nat_rp)[(nat_fb:nat_rp) <= nlyr(ta)]
    v_c <- (nat_col_st:nat_rp)[(nat_col_st:nat_rp) <= nlyr(ta)]
    v_l <- (nat_late_start:nat_rp)[(nat_late_start:nat_rp) <= nlyr(ta)]
    if (!length(v_g) || !length(v_c)) { fallback("시간 인덱스 오류"); next }

    ok <- tryCatch({
      rn_yr <- subset(rn_raster, ((yr - 2021) * 12 + 1):((yr - 2021 + 1) * 12))
      rn_g  <- subset(rn_yr, max(1, floor(nat_fb / 30.5) + 1):min(12, floor(nat_rp / 30.5) + 1))
      ta_g  <- subset(ta, v_g); si_g <- subset(si, v_g)

      layers <- list(
        solar_radiation = mean(si_g, na.rm = TRUE),
        precipitation   = sum(rn_g, na.rm = TRUE),
        col_solar       = mean(subset(si, v_c), na.rm = TRUE),
        # ---- 수정된 유일한 줄: 층을 유지하는 ifel 로 계절 적산 복원 ----
        gdd             = sum(ifel(ta_g > 10, ta_g - 10, 0)),
        late_min_temp   = mean(subset(tamin, v_l), na.rm = TRUE),
        elevation       = dem_res
      )
      sel <- layers[names(layers) %in% selected_vars]
      miss <- setdiff(selected_vars, names(sel))
      if (length(miss)) stop("정의되지 않은 공변량: ", paste(miss, collapse = ", "))
      stack_vars <- rast(sel)

      v_df <- as.data.frame(values(stack_vars, dataframe = TRUE))
      valid <- complete.cases(v_df)
      p_vals <- rep(NA_real_, nrow(v_df))
      nd <- v_df[valid, , drop = FALSE]
      nd$Region <- factor(ref_region_level, levels = all_region_levels)
      p_vals[valid] <- as.numeric(predict(best_model, newdata = nd,
                                          exclude = "s(Region)", newdata.guaranteed = TRUE))
      pred <- stack_vars[[1]]; values(pred) <- p_vals; names(pred) <- "Predicted_Acidity"

      writeRaster(pred, file.path(OUT_DIR, sprintf("Acidity_%s_%d.tif", scenario_name, yr)),
                  overwrite = TRUE)
      prev_pred_raster <- pred

      ev <- terra::extract(pred, pts_nc)
      future_predictions <- bind_rows(future_predictions,
        data.frame(Region = pts_df$Region, Year = yr, Scenario = scenario_name,
                   Predicted_Acidity = ev[, 2]))
      national_predictions <- bind_rows(national_predictions,
        data.frame(Year = yr, Scenario = scenario_name,
                   mean_Acidity = as.numeric(global(pred, "mean", na.rm = TRUE)[1, 1]),
                   sd_Acidity   = as.numeric(global(pred, "sd",   na.rm = TRUE)[1, 1])))
      TRUE
    }, error = function(e) { fallback(conditionMessage(e)); FALSE })

    if (yr %% 10 == 0) cat(sprintf("  [%d] 완료 (%.1f초/년)\n", yr,
                                   as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    gc(verbose = FALSE)
  }
}

write.csv(future_predictions,   "future_predictions_acidity_fixed.csv",   row.names = FALSE)
write.csv(national_predictions, "national_predictions_acidity_fixed.csv", row.names = FALSE)

## ---- 3. 구 CSV 와 기간평균 대조 --------------------------------------
old <- read.csv("national_predictions_acidity.csv")
pm <- function(d, scn, y0, y1) mean(d$mean_Acidity[d$Scenario == scn & d$Year >= y0 & d$Year <= y1])
cmp <- do.call(rbind, lapply(scenarios, function(scn) {
  ob <- pm(old, scn, 2021, 2040); oe <- pm(old, scn, 2081, 2100)
  nb <- pm(national_predictions, scn, 2021, 2040); ne <- pm(national_predictions, scn, 2081, 2100)
  data.frame(Scenario = scn,
             old_base = ob, old_end = oe, old_pct = 100 * (oe / ob - 1),
             fix_base = nb, fix_end = ne, fix_pct = 100 * (ne / nb - 1))
}))
write.csv(cmp, "acidity_fix_comparison.csv", row.names = FALSE)
cat("\n=== 기간평균(2081-2100 대 2021-2040) 변화율: 구(버그) 대 수정 ===\n")
print(cmp, digits = 3)
cat("\n완료. acidity_fix_comparison.csv 를 공유해 주십시오.\n")
