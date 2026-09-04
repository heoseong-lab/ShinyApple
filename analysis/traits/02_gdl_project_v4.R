## [2026-08-24 폴더 재구성] 작업 폴더
setwd("D:/Climate_change_20260824/02_GDL")

# =====================================================================
# 06_gdl_v4_project_only.R  —  GDL v4 래스터 재투영 (모델 재적합 없음, D 드라이브)
# ---------------------------------------------------------------------
# 목적: E:\6-1\predicted_rasters_v4 가 사라졌으므로, 저장된 v4 모델
#       (D:\6-1\best_log_gdl_model_gamm_v4.rds)로 2021-2100 래스터를 다시 만든다.
#       D:\6-1\main_analysis_spatiotemporal.R 의 6절(투영)을 그대로 옮기되
#       (1) 경로를 D:/ 로, (2) 모델은 RDS에서 읽고, (3) 출력은 predicted_rasters_v4 로,
#       (4) 끝에 기존 national_predictions_GDL_v4.csv 와 국가 평균을 대조한다.
# 소요: 연도당 약 80초, 320개 연도-시나리오 → 약 7시간 (야간 실행 권장)
# 이후: 08_harvest_bloomGDL_v4.R 실행 → fig1 / fig2 / Fig5 재실행
# =====================================================================
suppressMessages({
  library(dplyr); library(lubridate); library(terra); library(sf); library(mgcv)
})

WORK     <- "D:/Climate_change_20260824/02_GDL"
NC_BASE  <- "D:"                      # NetCDF 상위 폴더 (끝 슬래시 없이): D:/SSP1-26, D:/SSP2-45, ... (없으면 수정)
setwd(WORK)

T_BASE            <- 10
FIXED_WINDOW_DAYS <- 60
CHILL_BASE        <- 7.2
HEAT_THRESHOLD    <- 30

scenarios      <- c("SSP126", "SSP245", "SSP370", "SSP585")
ssp_dirs       <- c("SSP1-26", "SSP2-45", "SSP3-70", "SSP5-85")
years          <- 2021:2100
OUT_RASTER_DIR <- "predicted_rasters_v4"
dir.create(OUT_RASTER_DIR, showWarnings = FALSE)

# ---------------------------------------------------------------------
# 1. 모델, 지점, 기후학적 물후 (원 스크립트와 동일하게 재구성)
# ---------------------------------------------------------------------
best_model <- readRDS("best_log_gdl_model_gamm_v4.rds")
if (is.list(best_model) && !is.null(best_model$gam)) best_model <- best_model$gam
smooth_labels <- vapply(best_model$smooth, function(s) s$label, character(1))
selected_vars <- setdiff(unique(unlist(lapply(best_model$smooth, function(s) s$term))),
                         c("Region", "Year", "lon", "lat"))
cat("모델 항:", paste(smooth_labels, collapse = ", "), "\n")
cat("투영에 필요한 공변량:", paste(selected_vars, collapse = ", "), "\n")
if ("s(Year)" %in% smooth_labels) stop("이 RDS에는 s(Year)가 있습니다. v4 모델이 아닙니다.")

all_region_levels <- levels(best_model$model$Region)
ref_region_level  <- all_region_levels[1]

regions <- data.frame(
  Region = c("Gunwi", "Cheongsong", "Yeongju", "Jangsu", "Geochang", "Chungju", "Pocheon", "Hwaseong"),
  lon = c(128.57, 129.16, 128.62, 127.52, 127.91, 127.99, 127.20, 126.82),
  lat = c(36.24, 36.43, 36.81, 35.65, 35.67, 36.97, 38.11, 37.20))
pts_df <- regions[, c("Region", "lon", "lat")]
pts_nc <- vect(st_as_sf(pts_df, coords = c("lon", "lat"), crs = 4326))

apple_data <- read.csv("apple_fruit_quality.csv", check.names = FALSE)
colnames(apple_data) <- make.names(colnames(apple_data))
apple_data <- apple_data %>%
  mutate(Full.bloom = as.Date(Full.bloom), Ripening.date = as.Date(Ripening.date),
         DOY = yday(Ripening.date), GDL = as.numeric(Ripening.date - Full.bloom)) %>%
  filter(is.na(GDL) | GDL > 0)
nat_fb <- round(mean(apple_data$DOY - apple_data$GDL, na.rm = TRUE))
nat_rp <- round(mean(apple_data$DOY, na.rm = TRUE))
if (is.na(nat_fb)) nat_fb <- 110
if (is.na(nat_rp)) nat_rp <- 300
cat(sprintf("기후학적 만개 DOY %d, 성숙 DOY %d\n", nat_fb, nat_rp))

dem <- rast("D:/Climate_change_20260824/00_Common/Korea90m_GRS80.img")
dem_res <- NULL

# ---------------------------------------------------------------------
# 2. 투영 루프 (원 스크립트 6절과 동일한 공변량 정의)
# ---------------------------------------------------------------------
future_predictions   <- data.frame()
national_predictions <- data.frame()
t_start <- Sys.time()

for (s in seq_along(scenarios)) {
  scenario_name <- scenarios[s]
  ssp_dir <- file.path(NC_BASE, ssp_dirs[s])
  cat("\nProcessing:", scenario_name, " (", ssp_dir, ")\n")
  if (!dir.exists(ssp_dir)) { cat("  - 폴더 없음, 건너뜀. NC_BASE 를 확인하십시오.\n"); next }

  rn_file <- list.files(ssp_dir, pattern = paste0("AR6_", scenario_name, ".*_RN_.*\\.nc$"),
                        recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  rn_raster <- if (length(rn_file)) tryCatch(rast(rn_file[1]), error = function(e) NULL) else NULL
  if (is.null(rn_raster)) cat("  - (안내) RN 파일 없음. GDL v4 모델은 강수를 쓰지 않으므로 계속 진행합니다.\n")

  prev_pred_raster <- NULL

  for (yr in years) {
    cat(sprintf("  [%d] %s  경과 %.1f 분\r", yr, scenario_name,
                as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
    out_file <- file.path(OUT_RASTER_DIR, sprintf("GDL_%s_%d.tif", scenario_name, yr))

    record <- function(pr) {
      ext_val <- terra::extract(pr, pts_nc)
      future_predictions <<- bind_rows(future_predictions,
        data.frame(Region = pts_df$Region, Year = yr, Scenario = scenario_name, Predicted_GDL = ext_val[, 2]))
      national_predictions <<- bind_rows(national_predictions,
        data.frame(Year = yr, Scenario = scenario_name,
                   mean_GDL = as.numeric(global(pr, "mean", na.rm = TRUE)[1, 1]),
                   sd_GDL   = as.numeric(global(pr, "sd",   na.rm = TRUE)[1, 1])))
    }
    fallback_logic <- function(err_msg = "") {
      if (err_msg != "") cat(sprintf("\n  [%d] %s -> 전년도 래스터 재활용\n", yr, err_msg))
      if (!is.null(prev_pred_raster)) {
        writeRaster(prev_pred_raster, out_file, overwrite = TRUE)
        record(prev_pred_raster)
      }
    }

    nc_files_list <- list(); is_error <- FALSE
    for (v in c("TA", "TAMAX", "TAMIN", "SI")) {
      pattern <- paste0("AR6_", scenario_name, "_.*_skorea_", v, "_.*_", yr, "\\.nc$")
      files <- list.files(ssp_dir, pattern = pattern, recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
      if (length(files) == 0) { is_error <- TRUE; break }
      nc_files_list[[v]] <- files[1]
    }
    if (is_error) { fallback_logic("일별 NC 파일 부족"); next }

    ta    <- tryCatch(rast(nc_files_list[["TA"]]),    error = function(e) NULL)
    tamax <- tryCatch(rast(nc_files_list[["TAMAX"]]), error = function(e) NULL)
    tamin <- tryCatch(rast(nc_files_list[["TAMIN"]]), error = function(e) NULL)
    if (is.null(ta) || is.null(tamax) || is.null(tamin)) { fallback_logic("NC 메모리 로드 불가"); next }

    if (is.null(dem_res)) dem_res <- resample(project(dem, ta[[1]]), ta[[1]], method = "bilinear")

    v_g <- (nat_fb:nat_rp)[(nat_fb:nat_rp) <= nlyr(ta)]
    if (length(v_g) == 0) { fallback_logic("시간 인덱스 오류"); next }
    v_fixed <- (nat_fb:(nat_fb + FIXED_WINDOW_DAYS)); v_fixed <- v_fixed[v_fixed <= nlyr(ta)]

    pred_raster <- tryCatch({
      ta_g    <- subset(ta, v_g)
      tamax_g <- subset(tamax, v_g)
      tamin_g <- subset(tamin, v_g)

      ta_fixed     <- subset(ta, v_fixed)
      ta_fixed_pos <- terra::ifel(ta_fixed > T_BASE, ta_fixed - T_BASE, 0)
      gdd_60_layer <- sum(ta_fixed_pos, na.rm = TRUE)
      heat_days_layer <- sum(terra::ifel(tamax_g > HEAT_THRESHOLD, 1, 0), na.rm = TRUE)

      layers <- list(
        avg_temp           = mean(ta_g, na.rm = TRUE),
        max_temp           = mean(tamax_g, na.rm = TRUE),
        min_temp           = mean(tamin_g, na.rm = TRUE),
        elevation          = dem_res,
        gdd_post_bloom_60d = gdd_60_layer,
        dtr_growth         = mean(tamax_g - tamin_g, na.rm = TRUE),
        heat_days_30       = heat_days_layer
      )
      missing_vars <- setdiff(selected_vars, names(layers))
      if (length(missing_vars)) stop("정의되지 않은 공변량: ", paste(missing_vars, collapse = ", "))
      stack_vars <- rast(layers[names(layers) %in% selected_vars])

      v_df <- as.data.frame(values(stack_vars, dataframe = TRUE))
      cell_xy <- terra::xyFromCell(stack_vars, 1:ncell(stack_vars))
      if (!terra::is.lonlat(stack_vars)) {
        cell_xy <- terra::crds(terra::project(
          terra::vect(cell_xy, type = "points", crs = terra::crs(stack_vars)), "EPSG:4326"))
      }
      v_df$lon <- cell_xy[, 1]; v_df$lat <- cell_xy[, 2]

      valid_idx <- complete.cases(v_df)
      p_vals <- rep(NA_real_, nrow(v_df))
      if (any(valid_idx)) {
        v_df_pred <- v_df[valid_idx, , drop = FALSE]
        v_df_pred$Region <- factor(ref_region_level, levels = all_region_levels)
        log_pred <- as.numeric(predict(best_model, newdata = v_df_pred,
                                       exclude = "s(Region)", newdata.guaranteed = TRUE))
        p_vals[valid_idx] <- exp(log_pred)
      }
      pr <- stack_vars[[1]]; values(pr) <- p_vals; names(pr) <- "Predicted_GDL"
      pr
    }, error = function(e) { fallback_logic(conditionMessage(e)); NULL })

    if (is.null(pred_raster)) next
    writeRaster(pred_raster, out_file, overwrite = TRUE)
    prev_pred_raster <- pred_raster
    record(pred_raster)
    gc()
  }
}

write.csv(future_predictions,   "future_predictions_GDL_v4_rerun.csv",   row.names = FALSE)
write.csv(national_predictions, "national_predictions_GDL_v4_rerun.csv", row.names = FALSE)

# ---------------------------------------------------------------------
# 3. 검증: 기존 national_predictions_GDL_v4.csv (Fig. 2g) 와 대조
# ---------------------------------------------------------------------
if (file.exists("national_predictions_GDL_v4.csv") && nrow(national_predictions) > 0) {
  old <- read.csv("national_predictions_GDL_v4.csv")
  cmp <- inner_join(old %>% select(Year, Scenario, old = mean_GDL),
                    national_predictions %>% select(Year, Scenario, new = mean_GDL),
                    by = c("Year", "Scenario")) %>% mutate(diff = new - old)
  cat("\n[검증] 재투영 vs 기존 v4 CSV: 국가 평균 차이 (일)\n")
  print(cmp %>% group_by(Scenario) %>%
          summarise(n = n(), max_abs_diff = max(abs(diff)), mean_diff = mean(diff), .groups = "drop"))
  big <- cmp %>% filter(abs(diff) > 0.05)
  if (nrow(big)) { cat("차이가 0.05일을 넘는 연도:\n"); print(big) } else
    cat("모든 연도에서 0.05일 이내로 일치합니다. 기존 v4 CSV와 같은 투영입니다.\n")
  write.csv(cmp, "gdl_v4_rerun_vs_original.csv", row.names = FALSE)
}
cat(sprintf("\n완료: %s (총 %.1f 시간)\n", OUT_RASTER_DIR,
            as.numeric(difftime(Sys.time(), t_start, units = "hours"))))
cat("다음 단계: 08_harvest_bloomGDL_v4.R 실행\n")
