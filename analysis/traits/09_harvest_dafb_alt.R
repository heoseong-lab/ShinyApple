## [2026-08-24 폴더 재구성] 작업 폴더
setwd("D:/Climate_change_20260824/09_Harvest_DAFB_planA")

# ========================================================================================
# Path: e:/7_Harvest_date/main_analysis.R
# Description: 직접 LME(방안 A) + GDD(방안 E) 적용 — DAFB 단일단계 예측
#   - 기존 main_analysis3.R의 LME(Sugar/CIRG) -> RSM(DAFB) 2단계 구조 제거
#   - DAFB ~ 기상변수 + GDD + (1|Region) + (1|Year) 직접 학습으로 분산압축/정보손실 해결
# ========================================================================================

library(dplyr)
library(lubridate)
library(tidyr)
library(rsm)
library(terra)
library(sf)
library(lme4)
library(mgcv)
library(ggplot2)
library(colorspace)

#setwd("D:/Climate_change_20260824/09_Harvest_DAFB_planA")

# GDD 기준온도 (사과: 보편적으로 10℃ 사용)
GDD_BASE <- 10

# ----------------------------------------------------------------------------------------
# 1. 데이터 로드 및 초기 전처리
# ----------------------------------------------------------------------------------------
cat("=== 1. 데이터 로드 및 초기 전처리 ===\n")
apple_data <- read.csv("apple_fruit_quality.csv", check.names = FALSE)
colnames(apple_data) <- make.names(colnames(apple_data))

weather_data <- read.csv("weather_data_all_v4.csv") %>%
  mutate(date = as.Date(date), Year = year(date))

dem <- rast("D:/Climate_change_20260824/00_Common/Korea90m_GRS80.img")

calculate_CIRG <- function(L_star, a_star, b_star) {
  h_rad <- atan2(b_star, a_star)
  h_deg <- h_rad * 180 / pi
  h_deg <- ifelse(h_deg < 0, h_deg + 360, h_deg)
  C_star <- sqrt(a_star^2 + b_star^2)
  CIRG <- (180 - h_deg) / (L_star + C_star)
  return(CIRG)
}

apple_data <- apple_data %>%
  mutate(
    Full.bloom = as.Date(Full.bloom),
    Ripening.date = as.Date(Ripening.date),
    Year = year(Ripening.date),
    CIRG = calculate_CIRG(L., a., b.),
    DOY = yday(Ripening.date),
    DAFB = as.numeric(Ripening.date - Full.bloom) + 1,
    col_start_date = Ripening.date - 40,
    col_start_DOY = yday(col_start_date)
  )

regions <- data.frame(
  Region = c("Gunwi", "Cheongsong", "Yeongju", "Jangsu", "Geochang", "Chungju", "Pocheon", "Hwaseong"),
  lon = c(128.57, 129.16, 128.62, 127.52, 127.91, 127.99, 127.20, 126.82),
  lat = c(36.24, 36.43, 36.81, 35.65, 35.67, 36.97, 38.11, 37.20)
)

pts <- st_as_sf(regions, coords = c("lon", "lat"), crs = 4326)
tryCatch({
  pts_proj <- st_transform(pts, crs = crs(dem))
  extracted_elev <- terra::extract(dem, vect(pts_proj))
  regions$elevation <- extracted_elev[, 2]
}, error = function(e){
  regions$elevation <<- c(150, 250, 200, 400, 200, 100, 100, 50)
})

# ----------------------------------------------------------------------------------------
# 2. 기상 데이터 추출 (생육기 및 착색기) + GDD (방안 E)
# ----------------------------------------------------------------------------------------
cat("=== 2. 기상 변수 매핑 (GDD 포함) ===\n")
model_data_list <- list()

for (i in seq_len(nrow(apple_data))) {
  rec <- apple_data[i,]
  r <- rec$Region; y <- rec$Year; fb <- rec$Full.bloom; rd <- rec$Ripening.date; col_st <- rec$col_start_date

  if (is.na(fb) | is.na(rd)) next

  w_growth <- weather_data %>% filter(Region == r, date >= fb, date <= rd)
  w_color <- weather_data %>% filter(Region == r, date >= col_st, date <= rd)

  if(nrow(w_growth) > 0 && nrow(w_color) > 0) {
    w_growth <- w_growth %>% mutate(
      temp_range = max_temp - min_temp,
      daily_GDD  = pmax((max_temp + min_temp) / 2 - GDD_BASE, 0)
    )
    w_color <- w_color %>% mutate(temp_range = max_temp - min_temp)

    tmp_df <- data.frame(
      Region = r, Year = y,
      avg_temp = mean(w_growth$avg_temp, na.rm = TRUE),
      max_temp = mean(w_growth$max_temp, na.rm = TRUE),
      min_temp = mean(w_growth$min_temp, na.rm = TRUE),
      solar_radiation = mean(w_growth$solar_radiation, na.rm = TRUE),
      temp_range = mean(w_growth$temp_range, na.rm = TRUE),
      # 누설 방지: 생육기 길이(=DAFB)에 비례하지 않도록 일 평균으로 변환
      precipitation = mean(w_growth$precipitation, na.rm = TRUE),

      # 방안 E: 일 평균 GDD (DAFB 누설 제거)
      GDD = mean(w_growth$daily_GDD, na.rm = TRUE),

      col_avg_temp = mean(w_color$avg_temp, na.rm = TRUE),
      col_min_temp = mean(w_color$min_temp, na.rm = TRUE),
      col_temp_range = mean(w_color$temp_range, na.rm = TRUE),
      col_solar = mean(w_color$solar_radiation, na.rm = TRUE),
      cool_night_days = sum(w_color$min_temp < 15, na.rm = TRUE),
      col_range_x_solar = mean(w_color$temp_range * w_color$solar_radiation, na.rm = TRUE)
    )
    model_data_list[[i]] <- tmp_df
  }
}

weather_stats_df <- bind_rows(model_data_list)
model_data <- apple_data %>%
  inner_join(weather_stats_df, by = c("Region", "Year")) %>%
  left_join(regions %>% select(Region, lon, lat, elevation), by = "Region")

indep_vars <- c("avg_temp", "max_temp", "min_temp", "solar_radiation", "temp_range", "precipitation",
                "GDD",
                "col_avg_temp", "col_min_temp", "col_temp_range", "col_solar", "cool_night_days",
                "col_range_x_solar", "elevation")

model_data <- drop_na(model_data, Sugar.content, CIRG, DAFB, all_of(indep_vars))
model_data$Region <- factor(model_data$Region)
model_data$Year   <- factor(model_data$Year)

# ----------------------------------------------------------------------------------------
# 3. 계층적 시공간 GAMM 학습:
#    DAFB ~ s(기상변수) + s(lon, lat) + s(Region, bs="re") + s(Year, bs="re")
# ----------------------------------------------------------------------------------------
cat("=== 3. DAFB 시공간 GAMM 학습 ===\n")

# 수치 안정성을 위해 표준화 (예측 단계에서도 동일 평균/표준편차 사용)
# 주의: lon/lat는 위경도 원본 그대로 사용 (공간 평활 해석성 유지)
scale_params <- list()
model_data_scaled <- model_data
for (v in indep_vars) {
  m <- mean(model_data[[v]], na.rm = TRUE)
  s <- sd(model_data[[v]], na.rm = TRUE)
  if(is.na(s) || s == 0) s <- 1
  scale_params[[v]] <- c(mean = m, sd = s)
  model_data_scaled[[v]] <- (model_data[[v]] - m) / s
}

# GAMM Formula: 기상 변수 smooth + 2D 공간평활 + Region/Year 랜덤효과
#   - s(lon, lat, k = 8): 8개 지점 위경도 기반 공간 자기상관 통제
#   - s(Year, bs = 're'): 8년 연도별 랜덤편차 (시간 트렌드 + LOYO-CV 호환)
#   - s(Region, bs = 're'): 지역 랜덤 절편
smooth_terms <- paste0("s(", indep_vars, ", k = 4)", collapse = " + ")
dafb_formula <- as.formula(
  paste("DAFB ~", smooth_terms,
        "+ s(lon, lat, k = 8)",
        "+ s(Region, bs = 're') + s(Year, bs = 're')")
)

dafb_model <- gam(dafb_formula,
                  data = model_data_scaled,
                  method = "REML",
                  select = TRUE)

cat("\n--- DAFB GAMM 모델 요약 ---\n")
print(summary(dafb_model))

# 분산 분해 (marginal/conditional R²) — 동일 척도(1 - SSE/SST)로 계산하여 직접 비교 가능
#   - 동일 척도이므로 R2c >= R2m이 항상 보장됨 / 차이 = Region·Year 랜덤효과 기여도
dafb_summary <- summary(dafb_model)

.y_obs <- model_data_scaled$DAFB
.sst   <- sum((.y_obs - mean(.y_obs))^2)

# Marginal: 고정효과만 (Region/Year 랜덤효과 제외)
pred_fixed_only <- predict(dafb_model,
                            exclude = c("s(Region)", "s(Year)"))
# Conditional: 랜덤효과 포함 전체 모델
pred_full <- predict(dafb_model)

R2_marginal    <- 1 - sum((.y_obs - pred_fixed_only)^2) / .sst
R2_conditional <- 1 - sum((.y_obs - pred_full)^2)       / .sst
cat(sprintf("Marginal R² (fixed only)   = %.3f\n", R2_marginal))
cat(sprintf("Conditional R² (full GAMM) = %.3f\n", R2_conditional))
cat(sprintf("Deviance Explained         = %.3f\n", dafb_summary$dev.expl))

# p5(등고선)을 위한 보조 RSM (Sugar/CIRG → DAFB) — 시각화 전용, 주 파이프라인과 무관
rsm_model_p5 <- rsm(
  DAFB ~ FO(Sugar.content, CIRG) + TWI(Sugar.content, CIRG) + PQ(Sugar.content, CIRG),
  data = model_data
)

# ----------------------------------------------------------------------------------------
# 4. 회귀그래프 (실제 DOY vs 예측 DOY) — 직접 GAMM 예측
# ----------------------------------------------------------------------------------------
cat("=== 4. 회귀그래프 (실제 DOY vs 예측 DOY) ===\n")
# Random effect 포함 예측 (실측 fit 평가용)
model_data$DAFB_pred <- as.numeric(predict(dafb_model, newdata = model_data_scaled))
model_data$DOY_pred <- yday(model_data$Full.bloom) + model_data$DAFB_pred - 1

rmse_val <- sqrt(mean((model_data$DOY - model_data$DOY_pred)^2))
r2_val   <- cor(model_data$DOY, model_data$DOY_pred)^2
cat(sprintf("Fit R² (DOY) = %.3f / RMSE = %.3f\n", r2_val, rmse_val))

# ----------------------------------------------------------------------------------------
# 4-1. 진단: DAFB 직접 R², Region-Year 집계 R², Leave-One-Year-Out CV
# ----------------------------------------------------------------------------------------
cat("\n=== 4-1. 추가 진단 ===\n")
# (a) DAFB 자체에 대한 R² (Full.bloom 오프셋 영향 제거)
r2_dafb_cond <- cor(model_data$DAFB, model_data$DAFB_pred)^2
dafb_pred_fix <- as.numeric(predict(dafb_model, newdata = model_data_scaled,
                                     exclude = c("s(Region)", "s(Year)")))
r2_dafb_marg <- cor(model_data$DAFB, dafb_pred_fix)^2
cat(sprintf("R²(DAFB) conditional = %.3f | marginal = %.3f\n", r2_dafb_cond, r2_dafb_marg))

# (b) Region-Year 평균에 대한 R² (의사반복 제거)
agg <- model_data %>%
  group_by(Region, Year) %>%
  summarize(DAFB_obs = mean(DAFB), DAFB_pred = mean(DAFB_pred), .groups = "drop")
r2_agg <- cor(agg$DAFB_obs, agg$DAFB_pred)^2
cat(sprintf("R²(DAFB, Region-Year 집계, n=%d) = %.3f\n", nrow(agg), r2_agg))

# (c) Leave-One-Year-Out CV: 진짜 일반화 성능
yrs <- sort(unique(as.character(model_data_scaled$Year)))
cv_obs <- c(); cv_pred <- c()
cv_obs_doy <- c(); cv_pred_doy <- c()
r2_cv <- NA_real_; rmse_cv <- NA_real_
for (yo in yrs) {
  tr <- model_data_scaled[as.character(model_data_scaled$Year) != yo, ]
  te <- model_data_scaled[as.character(model_data_scaled$Year) == yo, ]
  # 훈련 폴드의 factor level만 유지하기 위해 droplevels
  tr$Region <- droplevels(factor(tr$Region))
  tr$Year   <- droplevels(factor(tr$Year))
  m_cv <- tryCatch(
    gam(dafb_formula, data = tr, method = "REML", select = TRUE),
    error = function(e) NULL)
  if (is.null(m_cv)) next
  # 미지 Year에 대해 random effect 미지 → 고정효과만으로 예측
  # dummy factor level 추가 (newdata.guaranteed = TRUE)
  te_pred <- te
  te_pred$Region <- factor(levels(tr$Region)[1], levels = levels(tr$Region))
  te_pred$Year   <- factor(levels(tr$Year)[1],   levels = levels(tr$Year))
  p_cv <- tryCatch(
    as.numeric(predict(m_cv, newdata = te_pred,
                       exclude = c("s(Region)", "s(Year)"),
                       newdata.guaranteed = TRUE)),
    error = function(e) rep(NA, nrow(te)))
  cv_obs  <- c(cv_obs,  te$DAFB)
  cv_pred <- c(cv_pred, p_cv)
  # DOY 척도 동시 수집 (관측 Full.bloom 오프셋 적용)
  cv_obs_doy  <- c(cv_obs_doy,  te$DOY)
  cv_pred_doy <- c(cv_pred_doy, yday(te$Full.bloom) + p_cv - 1)
}
if (length(cv_obs_doy) > 0) {
  r2_cv   <- cor(cv_obs_doy, cv_pred_doy)^2
  rmse_cv <- sqrt(mean((cv_obs_doy - cv_pred_doy)^2))
  cat(sprintf("LOYO-CV R²(DOY) = %.3f / RMSE = %.3f (n=%d)\n",
              r2_cv, rmse_cv, length(cv_obs_doy)))
}

# 플롯 표기용 적합도 지표 — 모두 DOY 척도로 통일
DOY_pred_marg      <- yday(model_data$Full.bloom) + dafb_pred_fix - 1   # marginal(고정효과만)
.sst_doy           <- sum((model_data$DOY - mean(model_data$DOY))^2)
R2_marginal_DOY    <- 1 - sum((model_data$DOY - DOY_pred_marg)^2)        / .sst_doy
R2_conditional_DOY <- 1 - sum((model_data$DOY - model_data$DOY_pred)^2)  / .sst_doy

# 비-CV(전체 적합) 지표 — DOY 척도
r2_fit   <- cor(model_data$DOY, model_data$DOY_pred)^2
rmse_fit <- sqrt(mean((model_data$DOY - model_data$DOY_pred)^2))

annot_pos <- c(0.60, 0.25)
.ax <- range(model_data$DOY);  annot_x <- .ax[1] + annot_pos[1] * diff(.ax)
.ay <- range(model_data$DOY_pred); annot_y <- .ay[1] + annot_pos[2] * diff(.ay)

regions_lvl <- sort(unique(as.character(model_data$Region)))
fill_cols   <- scales::hue_pal()(length(regions_lvl))

# GAMM 예측 시 Region/Year 랜덤효과를 제외하기 위한 dummy factor level (래스터 예측용)
ref_region_level <- levels(model_data_scaled$Region)[1]
all_region_levels <- levels(model_data_scaled$Region)
ref_year_level   <- levels(model_data_scaled$Year)[1]
all_year_levels  <- levels(model_data_scaled$Year)
border_cols <- colorspace::darken(fill_cols, amount = 0.35)
names(fill_cols)   <- regions_lvl
names(border_cols) <- regions_lvl

p_fit <- ggplot(model_data, aes(x = DOY, y = DOY_pred, fill = Region, color = Region)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray40") +
  geom_point(shape = 21, size = 2.5, alpha = 0.8, stroke = 1) +
  annotate("text", x = annot_x, y = annot_y, hjust = 0, vjust = 0.5,
           label = sprintf("R²m = %.3f\nR²c = %.3f\nR² = %.3f\nRMSE = %.3f",
                           R2_marginal_DOY, R2_conditional_DOY, r2_fit, rmse_fit), size = 4) +
  scale_fill_manual(values = fill_cols,    name = "Region") +
  scale_color_manual(values = border_cols, name = "Region") +
  theme_bw() +
  theme(
    legend.position   = "none",
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.key.size   = unit(0.4, "cm"),
    legend.title      = element_text(size = 9),
    legend.text       = element_text(size = 8)
  ) +
  labs(title = NULL,
       x = "Observed harvest date (DOY)",
       y = "Predicted harvest date (DOY)")
ggsave("plot_0_Obs_vs_Pred_Harvest_planA.png", plot = p_fit, width = 5, height = 5, dpi = 300)

# ----------------------------------------------------------------------------------------
# 5. 미래 시나리오 기반 수확시기 예측 (직접 LME 사용)
# ----------------------------------------------------------------------------------------
cat("=== 5. 미래 투영 시나리오 모의 (공간 해상도) ===\n")

nat_fb <- round(mean(apple_data$DOY - apple_data$DAFB, na.rm=TRUE))
nat_rp <- round(mean(apple_data$DOY, na.rm=TRUE))
if(is.na(nat_fb)) nat_fb <- 110
if(is.na(nat_rp)) nat_rp <- 300
nat_col_st <- max(1, nat_rp - 40)

scenarios <- c("SSP126", "SSP245", "SSP370", "SSP585")
ssp_dirs <- c("SSP1-26", "SSP2-45", "SSP3-70", "SSP5-85")
scenario_codes <- c("SSP126", "SSP245", "SSP370", "SSP585")
years <- 2021:2100

pts_df <- regions %>% dplyr::select(Region, lon, lat)
pts_nc <- vect(st_as_sf(pts_df, coords = c("lon", "lat"), crs = 4326))

dir.create("predicted_rasters_harvest_planA", showWarnings=FALSE)
dem_res <- NULL
future_predictions <- data.frame()
national_predictions <- data.frame()

# 미래 래스터 데이터프레임에 표준화 적용
apply_scaling <- function(df) {
  for (v in indep_vars) {
    p <- scale_params[[v]]
    df[[v]] <- (df[[v]] - p["mean"]) / p["sd"]
  }
  df
}

for (s in seq_along(scenarios)) {
  scenario_name <- scenarios[s]
  ssp_dir <- paste0("D:/", ssp_dirs[s])
  s_code <- scenario_codes[s]
  cat("\nProcessing:", scenario_name, "...\n")

  if(!dir.exists(ssp_dir)) next

  rn_file <- list.files(ssp_dir, pattern = paste0("AR6_", s_code, ".*_RN_.*\\.nc$"), recursive = TRUE, full.names = TRUE, ignore.case=TRUE)
  if(length(rn_file) == 0) {
    cat("  - RN 파일 누락. 이 시나리오를 건너뜁니다.\n")
    next
  }
  rn_raster <- tryCatch(rast(rn_file[1]), error=function(e) NULL)

  prev_pred_raster <- NULL

  for (yr in years) {
    cat(sprintf("  [%d년] 래스터 예측 연산 중...\r", yr))
    is_error <- FALSE
    nc_files_list <- list()
    for(v in c("TA", "TAMAX", "TAMIN", "SI")) {
      pattern <- paste0("AR6_", s_code, "_.*_skorea_", v, "_.*_", yr, "\\.nc$")
      files <- list.files(ssp_dir, pattern = pattern, recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
      if(length(files) == 0) { is_error <- TRUE; break }
      nc_files_list[[v]] <- files[1]
    }

    fallback_logic <- function(err_msg="") {
      if(err_msg != "") cat(sprintf("\n  [%d년] %s -> 전년도 데이터 재활용\n", yr, err_msg))
      if(!is.null(prev_pred_raster)) {
        out_file <- file.path("predicted_rasters_harvest_planA", sprintf("HarvestDOY_%s_%d.tif", scenario_name, yr))
        gc()
        tryCatch({ writeRaster(prev_pred_raster, out_file, overwrite=TRUE) },
                 error = function(e) {
                   alt_file <- sub("\\.tif$", paste0("_alt_", sample(1000:9999, 1), ".tif"), out_file)
                   writeRaster(prev_pred_raster, alt_file, overwrite=TRUE)
                 })

        ext_val <- terra::extract(prev_pred_raster, pts_nc)
        df_yr <- data.frame(Region = pts_df$Region, Year = yr, Scenario = scenario_name, Predicted_Harvest_DOY = ext_val[,2])
        future_predictions <<- bind_rows(future_predictions, df_yr)

        kr_mean <- as.numeric(global(prev_pred_raster, "mean", na.rm=TRUE)[1,1])
        kr_sd <- as.numeric(global(prev_pred_raster, "sd", na.rm=TRUE)[1,1])
        national_predictions <<- bind_rows(national_predictions,
           data.frame(Year=yr, Scenario=scenario_name, mean_Harvest_DOY=kr_mean, sd_Harvest_DOY=kr_sd))
      }
    }

    if(is_error) { fallback_logic("NC 파일 부족"); next }

    ta <- tryCatch(rast(nc_files_list[["TA"]]), error=function(e) NULL)
    tamax <- tryCatch(rast(nc_files_list[["TAMAX"]]), error=function(e) NULL)
    tamin <- tryCatch(rast(nc_files_list[["TAMIN"]]), error=function(e) NULL)
    si <- tryCatch(rast(nc_files_list[["SI"]]), error=function(e) NULL)

    if(is.null(ta) || is.null(rn_raster)) { fallback_logic("NC 메모리 로드 불가"); next }

    if(is.null(dem_res)) dem_res <- resample(project(dem, ta[[1]]), ta[[1]], method="bilinear")

    v_g <- (nat_fb:nat_rp)[(nat_fb:nat_rp) <= nlyr(ta)]
    v_c <- (nat_col_st:nat_rp)[(nat_col_st:nat_rp) <= nlyr(ta)]
    if(length(v_g)==0 || length(v_c)==0) { fallback_logic("시간 인덱스 오류"); next }

    tryCatch({
      rn_yr_idx <- ((yr - 2021) * 12 + 1):((yr - 2021 + 1) * 12)
      rn_yr <- subset(rn_raster, rn_yr_idx)

      ta_g <- subset(ta, v_g); tamax_g <- subset(tamax, v_g); tamin_g <- subset(tamin, v_g); si_g <- subset(si, v_g)

      rn_m_st <- max(1, floor(nat_fb/30.5)+1)
      rn_m_ed <- min(12, floor(nat_rp/30.5)+1)
      rn_g <- subset(rn_yr, rn_m_st:rn_m_ed)

      ta_c <- subset(ta, v_c); tamax_c <- subset(tamax, v_c); tamin_c <- subset(tamin, v_c); si_c <- subset(si, v_c)

      # 방안 E: 일 평균 GDD 래스터 (학습 데이터와 동일 단위)
      daily_gdd_g <- (tamax_g + tamin_g) / 2 - GDD_BASE
      daily_gdd_g <- app(daily_gdd_g, function(x) pmax(x, 0))
      GDD_raster  <- mean(daily_gdd_g, na.rm = TRUE)

      # 월합산 강수를 일 평균 강수(mm/day)로 변환 — 학습 데이터(일 평균)와 단위 일치
      precip_daily <- mean(rn_g, na.rm = TRUE) / 30.5

      layers <- list(
        avg_temp        = mean(ta_g, na.rm=TRUE),
        max_temp        = mean(tamax_g, na.rm=TRUE),
        min_temp        = mean(tamin_g, na.rm=TRUE),
        solar_radiation = mean(si_g, na.rm=TRUE),
        temp_range      = mean(tamax_g - tamin_g, na.rm=TRUE),
        precipitation   = precip_daily,
        GDD             = GDD_raster,
        col_avg_temp    = mean(ta_c, na.rm=TRUE),
        col_min_temp    = mean(tamin_c, na.rm=TRUE),
        col_temp_range  = mean(tamax_c - tamin_c, na.rm=TRUE),
        col_solar       = mean(si_c, na.rm=TRUE),
        cool_night_days = sum(tamin_c < 15, na.rm=TRUE),
        col_range_x_solar = mean((tamax_c - tamin_c) * si_c, na.rm=TRUE),
        elevation       = dem_res
      )

      stack_vars <- rast(layers)
      v_df <- as.data.frame(values(stack_vars, dataframe=TRUE))

      # 픽셀 중심 좌표 추출 후 WGS84(lon/lat)로 변환 → s(lon, lat) 입력값
      cell_xy <- terra::xyFromCell(stack_vars, 1:ncell(stack_vars))
      if (!terra::is.lonlat(stack_vars)) {
        pts_ll <- terra::project(
          terra::vect(cell_xy, type = "points", crs = terra::crs(stack_vars)),
          "EPSG:4326")
        cell_xy <- terra::crds(pts_ll)
      }
      v_df$lon <- cell_xy[, 1]
      v_df$lat <- cell_xy[, 2]

      valid_idx <- complete.cases(v_df)

      p_dafb_vals <- rep(NA, nrow(v_df))

      if(any(valid_idx)) {
        # 시공간 GAMM으로 DAFB 예측 (공간격자: 랜덤효과 제외, 고정 smooth + 공간평활)
        v_sub <- apply_scaling(v_df[valid_idx, , drop=FALSE])
        v_sub$Region <- factor(ref_region_level, levels = all_region_levels)
        v_sub$Year   <- factor(ref_year_level,   levels = all_year_levels)
        p_dafb_vals[valid_idx] <- as.numeric(predict(dafb_model,
                                                     newdata = v_sub,
                                                     exclude = c("s(Region)", "s(Year)"),
                                                     newdata.guaranteed = TRUE))
      }

      # DAFB → DOY 변환
      p_doy_vals <- nat_fb + pmax(p_dafb_vals, 0)

      pred_raster <- stack_vars[[1]]
      values(pred_raster) <- p_doy_vals
      names(pred_raster) <- "Predicted_Harvest_DOY"

      out_file <- file.path("predicted_rasters_harvest_planA", sprintf("HarvestDOY_%s_%d.tif", scenario_name, yr))
      gc()
      tryCatch({ writeRaster(pred_raster, out_file, overwrite=TRUE) },
               error = function(e) {
                 alt_file <- sub("\\.tif$", paste0("_alt_", sample(1000:9999, 1), ".tif"), out_file)
                 writeRaster(pred_raster, alt_file, overwrite=TRUE)
               })
      prev_pred_raster <- pred_raster

      ext_val <- terra::extract(pred_raster, pts_nc)
      df_yr <- data.frame(Region = pts_df$Region, Year = yr, Scenario = scenario_name, Predicted_Harvest_DOY = ext_val[,2])
      future_predictions <- bind_rows(future_predictions, df_yr)

      kr_mean <- as.numeric(global(pred_raster, "mean", na.rm=TRUE)[1,1])
      kr_sd <- as.numeric(global(pred_raster, "sd", na.rm=TRUE)[1,1])
      national_predictions <- bind_rows(national_predictions,
         data.frame(Year=yr, Scenario=scenario_name, mean_Harvest_DOY=kr_mean, sd_Harvest_DOY=kr_sd))

    }, error = function(e) { fallback_logic(e$message) })
  }
}

write.csv(future_predictions, "future_predictions_harvest_planA.csv", row.names = FALSE)
write.csv(national_predictions, "national_predictions_harvest_planA.csv", row.names = FALSE)

# ----------------------------------------------------------------------------------------
# 6. 시각화 (4종)
# ----------------------------------------------------------------------------------------
cat("\n=== 6. 결과 시각화 ===\n")

if(nrow(national_predictions) > 0) {
  p1 <- ggplot(national_predictions, aes(x = Year, y = mean_Harvest_DOY, color = Scenario, fill = Scenario)) +
    geom_line(linewidth = 1) +
    geom_ribbon(aes(ymin = mean_Harvest_DOY - sd_Harvest_DOY, ymax = mean_Harvest_DOY + sd_Harvest_DOY), alpha = 0.2, color = NA) +
    theme_bw() +
    theme(legend.position = "none",
          legend.title = element_text(size = 9),
          legend.text = element_text(size = 8)) +
    labs(title = NULL, x = "Year", y = "Estimated national average harvest date (DOY)")
  ggsave("plot_1_Scenario_Comparison_planA.png", plot = p1, width = 5, height = 5, dpi = 300)

  p2 <- ggplot(future_predictions, aes(x = Year, y = Predicted_Harvest_DOY, color = Scenario, fill = Scenario)) +
    geom_smooth(method = "loess", alpha = 0.2) + facet_wrap(~ Region) + theme_bw() +
    theme(legend.position = c(0.82, 0.15),
          legend.title = element_text(size = 9),
          legend.text = element_text(size = 8),
          panel.spacing.x = unit(0.3, "cm"),
          axis.text.x = element_text(size = 7)) +
    scale_x_continuous(breaks = seq(2020, 2100, by = 20)) +
    labs(title = NULL, x = "Year", y = "Estimated average Harvest date (DOY)")
  ggsave("plot_2_Region_Specific_planA.png", plot = p2, width = 5, height = 5, dpi = 300)

  future_predictions <- future_predictions %>%
    mutate(Period = case_when(Year <= 2040 ~ "2021-2040", Year <= 2060 ~ "2041-2060", Year <= 2080 ~ "2061-2080", TRUE ~ "2081-2100"))
  period_summary <- future_predictions %>% group_by(Region, Period, Scenario) %>%
    summarize(mean_Harvest_DOY = mean(Predicted_Harvest_DOY, na.rm=TRUE), sd_Harvest_DOY = sd(Predicted_Harvest_DOY, na.rm=TRUE), .groups="drop")

  p3 <- ggplot(period_summary, aes(x = Period, y = mean_Harvest_DOY, fill = Scenario)) +
    geom_bar(stat = "identity", position = "dodge") +
    geom_errorbar(aes(ymin = mean_Harvest_DOY - sd_Harvest_DOY, ymax = mean_Harvest_DOY + sd_Harvest_DOY), position = position_dodge(0.9), width = 0.25) +
    facet_wrap(~ Region) + theme_bw() +
    theme(axis.text.x = element_text(size=6, angle = 0, hjust = 0.5),
          legend.position = "none",
          legend.title = element_text(size = 9),
          legend.text = element_text(size = 8)) +
    labs(title = NULL, x = "Period", y = "Estimated average harvest date (DOY)")
  ggsave("plot_3_Period_Barplot_planA.png", plot = p3, width = 6, height = 5, dpi = 300)
}

cat("🗺️ 지도(Shapefile) 기반 공간 분석 렌더링 중...\n")
korea_map <- NULL
tryCatch({
  dir_files <- list.files("D:/map/", pattern = "\\.shp$", full.names = TRUE)
  if(length(dir_files) > 0) {
    tmp_map <- st_read(dir_files[1], quiet = TRUE)
    if(is.na(st_crs(tmp_map))) {
      if(st_bbox(tmp_map)["xmax"] < 200) {
        st_crs(tmp_map) <- 4326
      } else {
        st_crs(tmp_map) <- 5179
      }
    }
    korea_map <- tmp_map
  }
}, error=function(e){})

map_theme <- theme_minimal() +
  theme(
    plot.title = element_text(size=18, face="bold", hjust=0.5, margin=ggplot2::margin(t=15,b=5)),
    plot.subtitle = element_text(size=13, color="#555555", hjust=0.5, margin=ggplot2::margin(b=20)),
    legend.position="right", legend.background=element_rect(fill="#FFFFFF", color="#DDDDDD", linewidth=0.3),
    axis.text=element_blank(), axis.title=element_blank(), panel.grid=element_blank(),
    plot.background=element_rect(fill="#F9F9FB", color=NA), panel.background=element_rect(fill="#F9F9FB", color=NA)
  )

period_df <- data.frame(
  PName = c("2021-2040", "2041-2060", "2061-2080", "2081-2100"),
  Start = c(2021, 2041, 2061, 2081), End = c(2040, 2060, 2080, 2100), stringsAsFactors = FALSE
)

r_df_all <- data.frame()
sample_file <- list.files("predicted_rasters_harvest_planA", pattern="\\.tif$", full.names=TRUE)[1]
k_map_proj <- NULL

if(!is.na(sample_file) && !is.null(korea_map)) {
  tryCatch({
    k_map_proj <- st_transform(korea_map, crs(rast(sample_file)))
  }, error=function(e) { korea_map <<- NULL })
}

for (i in seq_len(nrow(period_df))) {
  p_name <- period_df$PName[i]
  y_seq <- period_df$Start[i]:period_df$End[i]

  all_tifs <- list.files("predicted_rasters_harvest_planA", pattern="\\.tif$", full.names=TRUE)
  target_files <- c()
  for (y in y_seq) {
    pat <- sprintf("_%d(_alt.*)?\\.tif$", y)
    ssp585_files <- all_tifs[grepl(paste0("SSP585", pat), all_tifs)]
    if(length(ssp585_files) > 0) {
      target_files <- c(target_files, ssp585_files[1])
    } else {
      any_files <- all_tifs[grepl(pat, all_tifs)]
      if(length(any_files) > 0) target_files <- c(target_files, any_files[1])
    }
  }

  if(length(target_files) > 0) {
    r_mean <- terra::mean(rast(target_files), na.rm=TRUE)
    if(!is.null(k_map_proj)) {
      tryCatch({ r_mean <- mask(r_mean, vect(k_map_proj)) }, error=function(e){})
    }
    r_df <- as.data.frame(r_mean, xy=TRUE, na.rm=TRUE)
    colnames(r_df)[3] <- "mean_Harvest_DOY"
    r_df$Period <- p_name
    r_df_all <- rbind(r_df_all, r_df)
  }
}

if(nrow(r_df_all) > 0) {
  r_df_all$Period <- factor(r_df_all$Period, levels=period_df$PName)

  p4 <- ggplot() + geom_raster(data=r_df_all, aes(x=x, y=y, fill=mean_Harvest_DOY))

  if(!is.null(korea_map)) {
    p4 <- p4 + geom_sf(data=korea_map, fill=NA, color="#555555", linewidth=0.3) +
      coord_sf(xlim=c(126, 130), ylim=c(34.5, 38.5), crs=4326)
  } else {
    p4 <- p4 + coord_fixed(xlim=c(126, 130), ylim=c(34.5, 38.5))
  }

  p4 <- p4 +
    geom_point(data=regions, aes(x=lon, y=lat), color="white", size=1.5) +
    geom_text(data=regions, aes(x=lon, y=lat, label=Region), vjust=-1.2, color="white", fontface="bold", size=2.5) +
    facet_wrap(~ Period, ncol=2) +
    scale_fill_viridis_c(option="magma", 
                         direction = -1, 
                         limits = c(250, 320),   # 원하는 CIRG 범위로 변경
                         oob = scales::squish,   # 범위 밖 값은 경계값으로 처리
                         name="Estimated\nharvest date\n(DOY)") + map_theme +
    theme(
      strip.text = element_text(size=14, face="bold", color="#333333"),
      panel.border = element_rect(color="#DDDDDD", fill=NA, linewidth=0.5),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      strip.background = element_rect(fill = "white", color = NA),
      legend.position = c(0.45, 0.92),
      legend.background = element_rect(fill = "transparent", color = NA),
      legend.key.size = unit(0.5, "cm"),
      legend.title = element_text(size =8),
      legend.text = element_text(size = 8)
    ) +
    labs(title=NULL, subtitle=NULL)

  ggsave("plot_4_Map_Visualization_planA.png", plot = p4, width = 11, height = 11, dpi = 300)
}

cat("\n=== 7. RSM 등고선 시각화 (p5, 시각화 전용) ===\n")
# p5 는 보조 RSM(Sugar/CIRG → DAFB)으로 등고선만 그림. 주 예측 파이프라인과 별개.
sugar_seq <- seq(min(model_data$Sugar.content, na.rm=TRUE), max(model_data$Sugar.content, na.rm=TRUE), length.out = 100)
cirg_seq <- seq(min(model_data$CIRG, na.rm=TRUE), max(model_data$CIRG, na.rm=TRUE), length.out = 100)
grid_data <- expand.grid(Sugar.content = sugar_seq, CIRG = cirg_seq)
# DAFB 예측을 DOY로 변환 (전국 평균 개화 오프셋 nat_fb 적용 — 섹션 5 래스터와 동일 기준)
grid_data$DOY_pred <- nat_fb + predict(rsm_model_p5, newdata = grid_data)

p5 <- ggplot(grid_data, aes(x = Sugar.content, y = CIRG, z = DOY_pred)) +
  geom_raster(aes(fill = DOY_pred), interpolate = TRUE) +
  geom_contour(color = "black", linewidth = 0.5, bins = 15) +
  scale_fill_gradientn(
    colors = c("#FDEAB6", "#E1EDD9", "#A6CBE4", "#488DCD", "#1D5F9F"),
    name = "Estimated\nharvest DOY"
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    legend.position = c(0.84, 0.78),
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.key.size = unit(0.4, "cm"),
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 8),
    panel.grid = element_blank()
  ) +
  labs(
    title = NULL,
    x = "Sugar content (°Brix)",
    y = "Fruit color index (CIRG)"
  )

ggsave("plot_5_RSM_Contour_planA.png", plot = p5, width = 5, height = 5, dpi = 300)

cat("=== 모든 분석 및 시각화 프로세스가 완료되었습니다. (plan A + E) ===\n")
