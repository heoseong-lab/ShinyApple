# ========================================================================================
# Path: e:/1_Fruit_color/main_analysis.R
# Description: 사과 과피색(CIRG) 분석 및 기후변화 시나리오 기반 예측 R Script (Complete Rewrite)
# ========================================================================================

# 필요한 패키지 로드
library(dplyr)
library(lubridate)
library(tidyr)
library(terra)
library(sf)
library(lme4)
library(mgcv)
library(MuMIn)
library(caret)
library(randomForest)
library(glmnet)
library(ggplot2)

# 작업 경로 설정
setwd("D:/Climate_change_20260824/04_CIRG")

# ----------------------------------------------------------------------------------------
# 1. 데이터 로드 및 초기 전처리
# ----------------------------------------------------------------------------------------
cat("=== 1. 데이터 로드 및 초기 전처리 ===\n")
apple_data <- read.csv("apple_fruit_quality.csv", check.names = FALSE)
colnames(apple_data) <- make.names(colnames(apple_data))

weather_data <- read.csv("weather_data_all_v4.csv") %>%
  mutate(date = as.Date(date), Year = year(date))

dem <- rast("D:/Climate_change_20260824/00_Common/Korea90m_GRS80.img")

# ----- Hunter Lab → CIELAB (L*, a*, b*) 변환 -----
# 측정값(L., a., b.)은 Hunter Lab 스케일이므로 표준 변환식(Hunter Lab → XYZ → CIELAB)을 적용한다.
# 기준 백색점/광원: D65, 2° 관측자 (Xn=95.047, Yn=100, Zn=108.883)
# Hunter 계수: Ka=172.30, Kb=67.20  (Hunter Associates Lab 표준)
hunter_to_cielab <- function(L_h, a_h, b_h,
                             Xn = 95.047, Yn = 100, Zn = 108.883,
                             Ka = 172.30, Kb = 67.20) {
  # Hunter Lab → XYZ
  Yr  <- (L_h / 100)^2
  sYr <- sqrt(Yr)
  Xr  <- a_h * sYr / Ka + Yr
  Zr  <- Yr - b_h * sYr / Kb
  X <- Xr * Xn; Y <- Yr * Yn; Z <- Zr * Zn

  # XYZ → CIELAB (CIE 1976)
  f <- function(t) ifelse(t > (6/29)^3, t^(1/3), t * (29/6)^2 / 3 + 4/29)
  fx <- f(X / Xn); fy <- f(Y / Yn); fz <- f(Z / Zn)

  data.frame(L = 116 * fy - 16,
             a = 500 * (fx - fy),
             b = 200 * (fy - fz))
}

cielab_vals <- hunter_to_cielab(apple_data$L., apple_data$a., apple_data$b.)
apple_data$L.Hunter <- apple_data$L.
apple_data$a.Hunter <- apple_data$a.
apple_data$b.Hunter <- apple_data$b.
apple_data$L. <- cielab_vals$L
apple_data$a. <- cielab_vals$a
apple_data$b. <- cielab_vals$b
cat(sprintf("Hunter Lab → CIELAB 변환 완료 (n=%d). 원본은 *.Hunter 컬럼에 보존됨.\n", nrow(apple_data)))

# 사과 파생 변수 계산: CIRG (변환된 CIELAB L*, a*, b* 기준)
apple_data <- apple_data %>%
  mutate(
    Full.bloom = as.Date(Full.bloom),
    Ripening.date = as.Date(Ripening.date),
    Year = year(Ripening.date),
    C = sqrt(`a.`^2 + `b.`^2),
    h_rad = atan2(`b.`, `a.`),
    h = h_rad * 180 / pi,
    h = ifelse(h < 0, h + 360, h),
    CIRG = (180 - h) / (`L.` + C),
    # 파생 변수 생성
    DOY = yday(Ripening.date),
    DAFB = as.numeric(Ripening.date - Full.bloom) + 1,
    col_start_date = Ripening.date - 40,
    col_start_DOY = yday(col_start_date)
  )

# 주의사항 2: 2018년 영주 누락은 원본에서 없으므로 병합 과정에서 자연스레 배제됨

regions <- data.frame(
  Region = c("Gunwi", "Cheongsong", "Yeongju", "Jangsu", "Geochang", "Chungju", "Pocheon", "Hwaseong"),
  lon = c(128.57, 129.16, 128.62, 127.52, 127.91, 127.99, 127.20, 126.82),
  lat = c(36.24, 36.43, 36.81, 35.65, 35.67, 36.97, 38.11, 37.20)
)

# DEM 추출
pts <- st_as_sf(regions, coords = c("lon", "lat"), crs = 4326)
tryCatch({
  pts_proj <- st_transform(pts, crs = crs(dem))
  extracted_elev <- terra::extract(dem, vect(pts_proj))
  regions$elevation <- extracted_elev[, 2]
}, error = function(e){
  cat("DEM 변환/추출 실패. 근사값을 사용합니다.\n")
  regions$elevation <<- c(150, 250, 200, 400, 200, 100, 100, 50)
})

# ----------------------------------------------------------------------------------------
# 2. 파생 독립변수 산출 (생육기 및 착색기 기상 요인)
# ----------------------------------------------------------------------------------------
cat("=== 2. 생육기 매핑 ===\n")
model_data_list <- list()

for (i in seq_len(nrow(apple_data))) {
  rec <- apple_data[i,]
  r <- rec$Region; y <- rec$Year; fb <- rec$Full.bloom; rd <- rec$Ripening.date; col_st <- rec$col_start_date

  if (is.na(fb) | is.na(rd)) next

  w_growth <- weather_data %>% filter(Region == r, date >= fb, date <= rd)
  w_color <- weather_data %>% filter(Region == r, date >= col_st, date <= rd)

  if(nrow(w_growth) > 0 && nrow(w_color) > 0) {
    w_growth <- w_growth %>% mutate(temp_range = max_temp - min_temp)
    w_color <- w_color %>% mutate(temp_range = max_temp - min_temp)

    tmp_df <- data.frame(
      Region = r, Year = y,
      avg_temp = mean(w_growth$avg_temp, na.rm = TRUE),
      max_temp = mean(w_growth$max_temp, na.rm = TRUE),
      min_temp = mean(w_growth$min_temp, na.rm = TRUE),
      solar_radiation = mean(w_growth$solar_radiation, na.rm = TRUE),
      temp_range = mean(w_growth$temp_range, na.rm = TRUE),
      precipitation = sum(w_growth$precipitation, na.rm = TRUE),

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
                "col_avg_temp", "col_min_temp", "col_temp_range", "col_solar", "cool_night_days",
                "col_range_x_solar", "elevation")

model_data <- drop_na(model_data, CIRG, all_of(indep_vars))
write.csv(model_data, "apple_quality_with_weather_available.csv", row.names = FALSE)

# ----------------------------------------------------------------------------------------
# 3. 이상치 제거 (단순회귀 분석 기준 Cook's Distance)
# ----------------------------------------------------------------------------------------
cat("=== 3. 이상치 판단 및 제거 ===\n")
# MD 주의사항 3. 단순회귀 기준(CIRG ~ avg_temp 등 주요 변수 1개)으로 수행.
fit_simple <- lm(CIRG ~ avg_temp, data = model_data)
cooksd <- cooks.distance(fit_simple)
n <- nrow(model_data)
outliers <- which(cooksd > 4/n)

if (length(outliers) > 0) {
  model_data_clean <- model_data[-outliers, ]
} else {
  model_data_clean <- model_data
}

# GAMM의 s(Region, bs="re") 사용을 위해 Region을 factor로 변환
model_data_clean$Region <- factor(model_data_clean$Region)

# ----------------------------------------------------------------------------------------
# 4. 상관관계 분석
# ----------------------------------------------------------------------------------------
cat("=== 4. 상관관계 분석 ===\n")
cor_matrix <- cor(model_data_clean %>% select(CIRG, all_of(indep_vars)), use="complete.obs")
cirg_cor <- cor_matrix["CIRG", -1]

# 상관관계가 없는 변수는 사용 안함. (0.1 수준)
selected_vars <- names(cirg_cor[abs(cirg_cor) > 0.1])
if(length(selected_vars) == 0) selected_vars <- c("avg_temp", "elevation")

# ----------------------------------------------------------------------------------------
# 4-1. 상관계수 시각화 (cirg_cor)
# ----------------------------------------------------------------------------------------
cor_df <- data.frame(
  Variable    = names(cirg_cor),
  Correlation = as.numeric(cirg_cor)
) |>
  mutate(
    Direction  = ifelse(Correlation >= 0, "양(+)", "음(-)"),
    Selected   = Variable %in% selected_vars,
    VarOrdered = reorder(Variable, Correlation)
  )

p_cor <- ggplot(cor_df, aes(x = Correlation, y = VarOrdered, fill = Direction)) +
  geom_col(width = 0.6) +
  geom_vline(xintercept =  0.1, linetype = "dashed", color = "gray40", linewidth = 0.5) +
  geom_vline(xintercept = -0.1, linetype = "dashed", color = "gray40", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.3f", Correlation),
                hjust = ifelse(Correlation >= 0, -0.15, 1.15)),
            size = 3.5) +
  geom_point(data = dplyr::filter(cor_df, Selected),
             aes(x = -0.57, y = VarOrdered),
             shape = 8, size = 3, color = "black", inherit.aes = FALSE) +
  scale_fill_manual(values = c("양(+)" = "steelblue", "음(-)" = "tomato")) +
  scale_x_continuous(limits = c(-0.6, 0.65)) +
  theme_bw() +
  labs(
    title    = "독립변수와 사과 착색도(CIRG)의 상관계수",
    subtitle = "점선: |r| = 0.1 기준선 (모델 변수 선택 임계값) / ★: 모델 채택 변수",
    x        = "피어슨 상관계수 (r)",
    y        = NULL,
    fill     = "방향"
  )
ggsave("model_plot_cor_cirg.png", plot = p_cor, width = 8, height = 6, dpi = 200)

# ----------------------------------------------------------------------------------------
# 5. 사과 과피색 추정 모델 개발 (GAMM)
# ----------------------------------------------------------------------------------------
cat("=== 5. 모델 학습 (GAMM) ===\n")

# 1) 계층적 시공간 GAMM: mgcv::gam
#    - 기상 변수: 비선형 smooth (k=4)
#    - s(lon, lat, k = 8): 2D 공간 평활함수 (8개 지점 위경도 기반 공간 자기상관)
#    - s(Region, bs = 're'): 지역별 랜덤 절편 (관측지점 효과)
#    - select = TRUE: 불필요한 smooth term 자동 수축 (변수 선택)
#    - method = "REML": 분산 성분 추정 권장
#    [주의] s(Year)는 제거함. 학습 구간(2018~2025) 밖으로 외삽 시
#           달력 연도 추세가 폭주하여 NC 기후변수 효과를 압도하므로,
#           미래 변화는 전적으로 NC 기후 시나리오가 설명하도록 함.
smooth_terms <- paste0("s(", selected_vars, ", k = 4)", collapse = " + ")
formula_gamm <- as.formula(paste(
  "CIRG ~", smooth_terms,
  "+ s(lon, lat, k = 8)",
  "+ s(Region, bs = 're')"
))

cat("GAMM Formula:\n"); print(formula_gamm)

fit_gamm <- gam(formula_gamm,
                data = model_data_clean,
                method = "REML",
                select = TRUE)

# R² 산출 — R2m / R2c를 동일 척도(1 - SSE/SST)로 계산하여 직접 비교 가능
#   - 동일 척도이므로 R2c >= R2m이 항상 보장됨
#   - 두 값의 차이 = Region 랜덤효과의 순수 기여도
gamm_summary <- summary(fit_gamm)
gamm_dev_expl <- gamm_summary$dev.expl

.y_obs <- model_data_clean$CIRG
.sst   <- sum((.y_obs - mean(.y_obs))^2)

# R2m (Marginal): 고정효과만 (Region 랜덤효과 제외)
pred_marginal    <- predict(fit_gamm, exclude = "s(Region)")
# R2c (Conditional): 랜덤효과 포함 전체 모델
pred_conditional <- predict(fit_gamm)

gamm_r2m <- 1 - sum((.y_obs - pred_marginal)^2)    / .sst
gamm_r2c <- 1 - sum((.y_obs - pred_conditional)^2) / .sst

cat("GAMM R2m (Marginal, 고정효과만):", round(gamm_r2m, 4), "\n")
cat("GAMM R2c (Conditional, 랜덤효과 포함):", round(gamm_r2c, 4), "\n")
cat("GAMM Deviance Explained:", round(gamm_dev_expl, 4), "\n")

# Smooth term별 edf 진단 (1에 가까우면 선형, 클수록 강한 비선형)
cat("\n--- Smooth term 유의성 진단 ---\n")
print(gamm_summary$s.table)

# 본 GAMM 모델을 기후변화 예측 모델로 확정
best_clm_model <- fit_gamm
cat("\n사용 모델 확정: 일반화 가법 혼합 모델(GAMM) - R2c:", round(gamm_r2c, 4),
    " / Dev.Expl:", round(gamm_dev_expl, 4), "\n")

saveRDS(best_clm_model, "best_cirg_model_gamm.rds")

# ----------------------------------------------------------------------------------------
# 5-1. 사과 과피색 추정 모델 시각화
# ----------------------------------------------------------------------------------------
cat("=== 5-1. 모델 시각화 ===\n")

library(tidyr)

# (A) 관측값 vs 예측값 산점도 (랜덤효과 포함 - in-sample fit)
pred_train <- predict(best_clm_model, newdata = model_data_clean)
obs_pred_df <- data.frame(
  Observed  = model_data_clean$CIRG,
  Predicted = as.numeric(pred_train),
  Region    = model_data_clean$Region
)

rmse_val <- sqrt(mean((obs_pred_df$Observed - obs_pred_df$Predicted)^2))
r2_val   <- cor(obs_pred_df$Observed, obs_pred_df$Predicted)^2

# ── R²·RMSE 텍스트 위치 설정 ──────────────────────────────────────────────────
# c(x, y): 0~1 사이 비율 (legend.position 방식과 동일)
# 예) c(0.85, 0.05) = 우하단 / c(0.15, 0.05) = 좌하단 / c(0.85, 0.95) = 우상단
annot_pos <- c(0.65, 0.25)
# ──────────────────────────────────────────────────────────────────────────────

# 비율 → 데이터 좌표 변환
.ax <- range(obs_pred_df$Observed);  annot_x <- .ax[1] + annot_pos[1] * diff(.ax)
.ay <- range(obs_pred_df$Predicted); annot_y <- .ay[1] + annot_pos[2] * diff(.ay)

# fill(기본색) 및 border(darken 계열색) 팔레트 생성
regions_lvl <- sort(unique(as.character(obs_pred_df$Region)))
fill_cols   <- scales::hue_pal()(length(regions_lvl))
border_cols <- colorspace::darken(fill_cols, amount = 0.35)
names(fill_cols)   <- regions_lvl
names(border_cols) <- regions_lvl

p_fit <- ggplot(obs_pred_df, aes(x = Observed, y = Predicted,
                                 fill = Region, color = Region)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray40") +
  geom_point(shape = 21, size = 2.5, alpha = 0.8, stroke = 1) +
  annotate("text", x = annot_x, y = annot_y, hjust = 0, vjust = 0.5,
           label = sprintf("R²m = %.3f\nR²c = %.3f\nR² = %.3f\nRMSE = %.3f", gamm_r2m, gamm_r2c, r2_val, rmse_val), size = 4) +
  scale_fill_manual(values = fill_cols,    name = "Region") +
  scale_color_manual(values = border_cols, name = "Region") +
  theme_bw() +
  theme(
    legend.position   = c(0.13, 0.8),
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.key.size   = unit(0.4, "cm"),
    legend.title      = element_text(size = 9),
    legend.text       = element_text(size = 8)
  ) +
  labs(title = NULL,
       x = "Observed fruit color index (CIRG)",
       y = "Predicted fruit color index (CIRG)")
ggsave("model_plot_A_obs_vs_pred_cirg.png", plot = p_fit, width = 5, height = 5, dpi = 300)

# (B) 잔차 진단 플롯 (잔차 vs 예측값)
obs_pred_df$Residual <- obs_pred_df$Observed - obs_pred_df$Predicted

p_resid <- ggplot(obs_pred_df, aes(x = Predicted, y = Residual, color = Region)) +
  geom_point(size = 2.5, alpha = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  theme_bw() +
  labs(title = "잔차 진단: 예측값 vs 잔차",
       x = "예측 CIRG", y = "잔차 (관측 − 예측)", color = "지역")
ggsave("model_plot_B_residuals_cirg.png", plot = p_resid, width = 7, height = 5, dpi = 200)

# (C) Smooth term 효과 곡선 플롯 (GAMM 모델)
#     LME의 "계수 플롯"을 GAMM에서는 각 변수의 비선형 반응 곡선으로 대체
n_smooth <- length(selected_vars)  # Region 랜덤효과 제외한 기상 smooth 개수
n_col_plot <- min(3, n_smooth)
n_row_plot <- ceiling(n_smooth / n_col_plot)

png("model_plot_C_smooth_terms_cirg.png",
    width = 4 * n_col_plot, height = 3 * n_row_plot,
    units = "in", res = 200)
par(mfrow = c(n_row_plot, n_col_plot), mar = c(4, 4, 2, 1))
plot(fit_gamm,
     select = NULL,           # NULL = 전체 plot, 단 Region(re)은 제외
     shade = TRUE,
     shade.col = "lightblue",
     seWithMean = TRUE,
     rug = TRUE,
     scale = 0,
     main = "")
dev.off()

# 보조: Smooth term 유의성 요약 (텍스트 형태로도 저장)
s_table <- as.data.frame(gamm_summary$s.table)
s_table$Term <- rownames(s_table)
write.csv(s_table, "model_smooth_term_significance_cirg.csv", row.names = FALSE)

# (D) 주요 변수 vs 과피색(CIRG) 산점도 (상관 상위 3개)
top_vars <- names(sort(abs(cirg_cor[selected_vars]), decreasing = TRUE))[1:min(3, length(selected_vars))]

long_df <- model_data_clean |>
  dplyr::select(CIRG, Region, all_of(top_vars)) |>
  pivot_longer(cols = all_of(top_vars), names_to = "Variable", values_to = "Value")

p_scatter <- ggplot(long_df, aes(x = Value, y = CIRG, color = Region)) +
  geom_point(alpha = 0.7, size = 2) +
  geom_smooth(method = "loess", se = TRUE, color = "black", linewidth = 0.7, alpha = 0.15) +
  facet_wrap(~ Variable, scales = "free_x") +
  theme_bw() +
  labs(title = "착색도(CIRG)와 주요 기상 변수 관계 (상위 3개)",
       x = NULL, y = "CIRG", color = "지역")
ggsave("model_plot_D_scatter_top_vars_cirg.png", plot = p_scatter, width = 10, height = 4.5, dpi = 200)

print(p_fit)
print(p_resid)
print(p_scatter)

# ----------------------------------------------------------------------------------------
# 6. 기후변화 시나리오 (NC 파일) 적용 (한반도 전체 연도별 분석)
# ----------------------------------------------------------------------------------------
cat("=== 6. 미래 투영 시나리오 모의 (공간 해상도) ===\n")

scenarios <- c("SSP126", "SSP245", "SSP370", "SSP585")
ssp_dirs <- c("SSP1-26", "SSP2-45", "SSP3-70", "SSP5-85")
scenario_codes <- c("SSP126", "SSP245", "SSP370", "SSP585") # 대소문자 패턴 매칭 오류 방지
years <- 2021:2100

vars <- c("TA", "TAMAX", "TAMIN", "SI", "RN")

pts_df <- regions %>% select(Region, lon, lat)
pts_nc <- vect(st_as_sf(pts_df, coords = c("lon", "lat"), crs = 4326))

# 평균 Phenology DOY
nat_fb <- round(mean(apple_data$DOY - apple_data$DAFB, na.rm=TRUE))
nat_rp <- round(mean(apple_data$DOY, na.rm=TRUE))
if(is.na(nat_fb)) nat_fb <- 110
if(is.na(nat_rp)) nat_rp <- 300
nat_col_st <- max(1, nat_rp - 40)

future_predictions <- data.frame()
national_predictions <- data.frame()
dir.create("predicted_rasters", showWarnings=FALSE)

dem_res <- NULL

# GAMM 예측 시 Region 랜덤효과를 제외하기 위한 dummy factor level
ref_region_level <- levels(model_data_clean$Region)[1]
all_region_levels <- levels(model_data_clean$Region)

for (s in seq_along(scenarios)) {
  scenario_name <- scenarios[s]
  ssp_dir <- file.path("D:", ssp_dirs[s])
  s_code <- scenario_codes[s]
  cat("\nProcessing:", scenario_name, "...\n")

  if(!dir.exists(ssp_dir)) next

  # RN(강수량)은 80년(960개월) 전체가 하나의 NC 파일임 (월별 시계열). 외부에서 단 1회 로드
  rn_file <- list.files(ssp_dir, pattern = paste0("AR6_", s_code, ".*_RN_.*\\.nc$"), recursive = TRUE, full.names = TRUE, ignore.case=TRUE)
  if(length(rn_file) == 0) {
    cat("  - RN 파일 누락. 이 시나리오를 건너뜁니다.\n")
    next
  }
  rn_raster <- tryCatch(rast(rn_file[1]), error=function(e) NULL)

  prev_pred_raster <- NULL

  for (yr in years) {
    cat(sprintf("  [%d년] 래스터(Raster) 예측 연산 로드 중...\r", yr))
    is_error <- FALSE
    nc_files_list <- list()
    for(v in c("TA", "TAMAX", "TAMIN", "SI")) {
      pattern <- paste0("AR6_", s_code, "_.*_skorea_", v, "_.*_", yr, "\\.nc$")
      files <- list.files(ssp_dir, pattern = pattern, recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
      if(length(files) == 0) { is_error <- TRUE; break }
      nc_files_list[[v]] <- files[1]
    }

    # MD 조항: nc파일에 에러가 있을 경우, 전년도 데이터를 이용
    fallback_logic <- function(err_msg="") {
      if(err_msg != "") cat(sprintf("\n  [%d년] %s -> 전년도 데이터 재활용\n", yr, err_msg))
      if(!is.null(prev_pred_raster)) {
        out_file <- file.path("predicted_rasters", sprintf("CIRG_%s_%d.tif", scenario_name, yr))
        gc() # 메모리 수거를 통해 이전 파일 연결 강제 해제
        tryCatch({
          writeRaster(prev_pred_raster, out_file, overwrite=TRUE)
        }, error = function(e) {
          alt_file <- sub("\\.tif$", paste0("_alt_", sample(1000:9999, 1), ".tif"), out_file)
          writeRaster(prev_pred_raster, alt_file, overwrite=TRUE)
        })

        ext_val <- terra::extract(prev_pred_raster, pts_nc)
        df_yr <- data.frame(Region = pts_df$Region, Year = yr, Scenario = scenario_name, Predicted_CIRG = ext_val[,2])
        future_predictions <<- bind_rows(future_predictions, df_yr)

        kr_mean <- as.numeric(global(prev_pred_raster, "mean", na.rm=TRUE)[1,1])
        kr_sd <- as.numeric(global(prev_pred_raster, "sd", na.rm=TRUE)[1,1])
        national_predictions <<- bind_rows(national_predictions,
           data.frame(Year=yr, Scenario=scenario_name, mean_CIRG=kr_mean, sd_CIRG=kr_sd))
      }
    }

    if(is_error) { fallback_logic("일별 NC 파일 부족"); next }

    ta <- tryCatch(rast(nc_files_list[["TA"]]), error=function(e) NULL)
    tamax <- tryCatch(rast(nc_files_list[["TAMAX"]]), error=function(e) NULL)
    tamin <- tryCatch(rast(nc_files_list[["TAMIN"]]), error=function(e) NULL)
    si <- tryCatch(rast(nc_files_list[["SI"]]), error=function(e) NULL)

    if(is.null(ta) || is.null(rn_raster)) { fallback_logic("NC 메모리 로드 불가"); next }

    if(is.null(dem_res)) dem_res <- resample(project(dem, ta[[1]]), ta[[1]], method="bilinear")

    # 시간 인덱스 파싱
    v_g <- (nat_fb:nat_rp)[(nat_fb:nat_rp) <= nlyr(ta)]
    v_c <- (nat_col_st:nat_rp)[(nat_col_st:nat_rp) <= nlyr(ta)]
    if(length(v_g)==0 || length(v_c)==0) { fallback_logic("시간 인덱스 오류"); next }

    # 공간 변수 합치기 (최적화)
    tryCatch({
      rn_yr_idx <- ((yr - 2021) * 12 + 1):((yr - 2021 + 1) * 12)
      rn_yr <- subset(rn_raster, rn_yr_idx)

      ta_g <- subset(ta, v_g); tamax_g <- subset(tamax, v_g); tamin_g <- subset(tamin, v_g); si_g <- subset(si, v_g)

      rn_m_st <- max(1, floor(nat_fb/30.5)+1)
      rn_m_ed <- min(12, floor(nat_rp/30.5)+1)
      rn_g <- subset(rn_yr, rn_m_st:rn_m_ed)

      ta_c <- subset(ta, v_c); tamax_c <- subset(tamax, v_c); tamin_c <- subset(tamin, v_c); si_c <- subset(si, v_c)

      layers <- list(
        avg_temp=mean(ta_g, na.rm=TRUE), max_temp=mean(tamax_g, na.rm=TRUE), min_temp=mean(tamin_g, na.rm=TRUE),
        solar_radiation=mean(si_g, na.rm=TRUE), temp_range=mean(tamax_g - tamin_g, na.rm=TRUE), precipitation=sum(rn_g, na.rm=TRUE),
        col_avg_temp=mean(ta_c, na.rm=TRUE), col_min_temp=mean(tamin_c, na.rm=TRUE), col_temp_range=mean(tamax_c - tamin_c, na.rm=TRUE),
        col_solar=mean(si_c, na.rm=TRUE), cool_night_days=sum(tamin_c < 15, na.rm=TRUE), col_range_x_solar=mean((tamax_c - tamin_c) * si_c, na.rm=TRUE),
        elevation=dem_res
      )

      # 모델에 쓰이는 Feature만 필터링
      sel_layers <- layers[names(layers) %in% selected_vars]
      stack_vars <- rast(sel_layers)

      # 시공간 GAMM 예측 수행 (픽셀별 lon/lat 주입; Year 항은 제거됨)
      v_df <- as.data.frame(values(stack_vars, dataframe=TRUE))

      # 픽셀 중심 좌표 추출 후 WGS84(lon/lat)로 변환 → s(lon, lat) 입력값
      cell_xy <- terra::xyFromCell(stack_vars, 1:ncell(stack_vars))
      if (!terra::is.lonlat(stack_vars)) {
        pts_ll <- terra::project(
          terra::vect(cell_xy, type = "points", crs = terra::crs(stack_vars)),
          "EPSG:4326")
        cell_xy <- terra::crds(pts_ll)
      }
      v_df$lon  <- cell_xy[, 1]
      v_df$lat  <- cell_xy[, 2]
      # 참고: s(Year)를 모델에서 제거했으므로 Year는 예측에 사용되지 않음
      #       (미래 변화는 NC 기후변수 + s(lon,lat)가 설명)

      valid_idx <- complete.cases(v_df)
      p_vals <- rep(NA, nrow(v_df))

      if(any(valid_idx)) {
        if(inherits(best_clm_model, "gam")) {
          # GAMM 모델: Region 랜덤효과만 제외 (lon/lat smooth은 유지)
          v_df_pred <- v_df[valid_idx, , drop=FALSE]
          v_df_pred$Region <- factor(ref_region_level, levels = all_region_levels)
          p_vals[valid_idx] <- as.numeric(predict(best_clm_model,
                                                  newdata = v_df_pred,
                                                  exclude = "s(Region)",
                                                  newdata.guaranteed = TRUE))
        } else if(inherits(best_clm_model, "lmerMod")) {
          p_vals[valid_idx] <- predict(best_clm_model, newdata = v_df[valid_idx, , drop=FALSE], re.form=NA)
        } else {
          p_vals[valid_idx] <- predict(best_clm_model, newdata = v_df[valid_idx, , drop=FALSE])
        }
      }

      pred_raster <- stack_vars[[1]]
      values(pred_raster) <- p_vals
      names(pred_raster) <- "Predicted_CIRG"

      # Tif 물리 파일 저장
      out_file <- file.path("predicted_rasters", sprintf("CIRG_%s_%d.tif", scenario_name, yr))
      gc() # 메모리 수거를 통해 이전 파일 연결 강제 해제
      tryCatch({
        writeRaster(pred_raster, out_file, overwrite=TRUE)
      }, error=function(e) {
        cat(sprintf("\n[권한 경고] 기존 파일 덮어쓰기 실패, 이름 변경 저장됨: %s\n", e$message))
        alt_file <- sub("\\.tif$", paste0("_alt_", sample(1000:9999, 1), ".tif"), out_file)
        writeRaster(pred_raster, alt_file, overwrite=TRUE)
      })
      prev_pred_raster <- pred_raster

      # 후속 차트들을 위한 데이터 축적
      ext_val <- terra::extract(pred_raster, pts_nc)
      df_yr <- data.frame(Region = pts_df$Region, Year = yr, Scenario = scenario_name, Predicted_CIRG = ext_val[,2])
      future_predictions <- bind_rows(future_predictions, df_yr)

      kr_mean <- as.numeric(global(pred_raster, "mean", na.rm=TRUE)[1,1])
      kr_sd <- as.numeric(global(pred_raster, "sd", na.rm=TRUE)[1,1])
      national_predictions <- bind_rows(national_predictions,
         data.frame(Year=yr, Scenario=scenario_name, mean_CIRG=kr_mean, sd_CIRG=kr_sd))

    }, error=function(e) { fallback_logic() })
  }
}

if(nrow(future_predictions) > 0) {
  write.csv(future_predictions, "future_predictions_available.csv", row.names = FALSE)
  write.csv(national_predictions, "national_predictions_summary.csv", row.names = FALSE)
}

# ----------------------------------------------------------------------------------------
# 7. 시각화 (4종)
# ----------------------------------------------------------------------------------------
cat("\n=== 7. 결과 시각화 ===\n")

if(nrow(national_predictions) > 0) {
  # (1) 시나리오 비교 막대: 전체 평균 추이 및 신뢰구간
  p1 <- ggplot(national_predictions, aes(x = Year, y = mean_CIRG, color = Scenario, fill = Scenario)) +
    geom_line(linewidth = 1) +
    geom_ribbon(aes(ymin = mean_CIRG - sd_CIRG, ymax = mean_CIRG + sd_CIRG), alpha = 0.2, color = NA) +
    scale_color_discrete(labels = c("SSP126" = "SSP1-26", "SSP245" = "SSP2-45", "SSP370" = "SSP3-70", "SSP585" = "SSP5-85")) +
    scale_fill_discrete(labels = c("SSP126" = "SSP1-26", "SSP245" = "SSP2-45", "SSP370" = "SSP3-70", "SSP585" = "SSP5-85")) +
    theme_bw() +
    theme(legend.position = c(0.13, 0.15),
          legend.background = element_rect(fill = "transparent", color = NA),
          legend.title = element_text(size = 9),
          legend.text = element_text(size = 8)) +
    labs(title = NULL, x = "Year", y = "Estimated national average fruit color index (CIRG)")
  ggsave("plot_1_Scenario_Comparison.png", plot = p1, width = 5, height = 5, dpi=300)

  # (2) 지역별 그래프
  p2 <- ggplot(future_predictions, aes(x = Year, y = Predicted_CIRG, color = Scenario, fill = Scenario)) +
    geom_smooth(method = "loess", alpha = 0.2) + facet_wrap(~ Region) + theme_bw() +
    theme(legend.position = c(0.82, 0.15),
          legend.title = element_text(size = 9),
          legend.text = element_text(size = 8),
          panel.spacing.x = unit(0.3, "cm"),
          axis.text.x = element_text(size = 7)) +
    scale_x_continuous(breaks = seq(2020, 2100, by = 20)) +
    labs(title = NULL, x = "Year", y = "Estimated average CIRG")
  ggsave("plot_2_Region_Specific.png", plot = p2, width = 5, height = 5, dpi = 300)

  # (3) 구간별 막대그래프
  future_predictions <- future_predictions %>%
    mutate(Period = case_when(Year <= 2040 ~ "2021-2040", Year <= 2060 ~ "2041-2060", Year <= 2080 ~ "2061-2080", TRUE ~ "2081-2100"))
  period_summary <- future_predictions %>% group_by(Region, Period, Scenario) %>% summarize(mean_CIRG = mean(Predicted_CIRG, na.rm=TRUE), sd_CIRG = sd(Predicted_CIRG, na.rm=TRUE), .groups="drop")

  p3 <- ggplot(period_summary, aes(x = Period, y = mean_CIRG, fill = Scenario)) +
    geom_bar(stat = "identity", position = "dodge") +
    geom_errorbar(aes(ymin = mean_CIRG - sd_CIRG, ymax = mean_CIRG + sd_CIRG), position = position_dodge(0.9), width = 0.25) +
    scale_color_discrete(labels = c("SSP126" = "SSP1-26", "SSP245" = "SSP2-45", "SSP370" = "SSP3-70", "SSP585" = "SSP5-85")) +
    scale_fill_discrete(labels = c("SSP126" = "SSP1-26", "SSP245" = "SSP2-45", "SSP370" = "SSP3-70", "SSP585" = "SSP5-85")) +
    facet_wrap(~ Region) + theme_bw() +
    theme(axis.text.x = element_text(size=6, angle = 0, hjust = 0.5),
          legend.position = c(0.82, 0.15),
          legend.title = element_text(size = 9),
          legend.text = element_text(size = 8)) +
    labs(title = NULL, x = "Period", y = "Estimated average fruit color index (CIRG)")
  ggsave("plot_3_Period_Barplot.png", plot = p3, width = 6, height = 5, dpi=300)
}

# (4) 프리미엄 한반도(남한) 지도 시각화
cat("🗺️ 지도(Shapefile) 기반 공간 분석 렌더링 중...\n")
korea_map <- NULL
tryCatch({
  dir_files <- list.files("D:/map/", pattern = "\\.shp$", full.names = TRUE)
  if(length(dir_files) > 0) {
    tmp_map <- st_read(dir_files[1], quiet = TRUE)
    if(is.na(st_crs(tmp_map))) {
      cat("  [안내] Shapefile에 CRS정보(.prj)가 누락되어 임시 할당을 시도합니다.\n")
      if(st_bbox(tmp_map)["xmax"] < 200) {
        st_crs(tmp_map) <- 4326 # 위경도인 경우 WGS84
      } else {
        st_crs(tmp_map) <- 5179 # 평면투영인 경우 UTM-K 임의 지정
      }
    }
    korea_map <- tmp_map
  }
}, error=function(e){
  cat("  [에러] Shapefile 로드 또는 CRS 설정 실패:", e$message, "\n")
})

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
sample_file <- list.files("predicted_rasters", pattern="\\.tif$", full.names=TRUE)[1]
k_map_proj <- NULL

if(!is.na(sample_file) && !is.null(korea_map)) {
  tryCatch({
    k_map_proj <- st_transform(korea_map, crs(rast(sample_file)))
  }, error=function(e) {
    cat("\n  [경고] 지도(.shp) 변환 실패. 지형 마스크 없이 진행합니다: ", e$message, "\n")
    korea_map <<- NULL
  })
}

for (i in seq_len(nrow(period_df))) {
  p_name <- period_df$PName[i]
  y_seq <- period_df$Start[i]:period_df$End[i]

  all_tifs <- list.files("predicted_rasters", pattern="\\.tif$", full.names=TRUE)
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
    colnames(r_df)[3] <- "mean_CIRG"
    r_df$Period <- p_name
    r_df_all <- rbind(r_df_all, r_df)
  }
}

if(nrow(r_df_all) > 0) {
  r_df_all$Period <- factor(r_df_all$Period, levels=period_df$PName)

  p4 <- ggplot() + geom_raster(data=r_df_all, aes(x=x, y=y, fill=mean_CIRG))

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
                         limits = c(0.8, 2.0),   # 원하는 CIRG 범위로 변경
                         oob = scales::squish,   # 범위 밖 값은 경계값으로 처리
                         name="Estimated\nfruit color\nindex (CIRG)") + map_theme +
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

  ggsave("plot_4_Map_Visualization.png", plot = p4, width = 11, height = 11, dpi = 300)
} else {
  cat("Raster 결과 파일이 없어 Plot 4(기간별 시각화)를 그릴 수 없습니다.\n")
}

cat("=== 모든 분석 및 시각화 프로세스가 완료되었습니다. ===\n")
