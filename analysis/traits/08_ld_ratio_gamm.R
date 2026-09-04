# ========================================================================================
# Path: D:/Climate_change_20260824/08_LD_ratio/main_analysis_spatiotemporal.R
# Description: 사과 과형(L/D ratio) 분석 및 기후변화 시나리오 기반 예측 R Script
#   - L/D ratio = Longitudinal diameter / Transverse diameter (종경 / 횡경)
#   - L/D ratio 가 1에 가까울수록 과형이 원(구형)에 가까움
#     (>1: 세로로 긴 장원형, <1: 가로로 납작한 편원형)
#   - 기상 변수와의 시공간 GAMM 적합 후 SSP 시나리오별 미래 변화 투영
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
setwd("D:/Climate_change_20260824/08_LD_ratio")

# ----------------------------------------------------------------------------------------
# 1. 데이터 로드 및 초기 전처리
# ----------------------------------------------------------------------------------------
cat("=== 1. 데이터 로드 및 초기 전처리 ===\n")
apple_data <- read.csv("apple_fruit_quality.csv", check.names = FALSE)
colnames(apple_data) <- make.names(colnames(apple_data))

weather_data <- read.csv("weather_data_all_v4.csv") %>%
  mutate(date = as.Date(date), Year = year(date))

dem <- rast("D:/Climate_change_20260824/00_Common/Korea90m_GRS80.img")

# 사과 파생 변수 계산
apple_data <- apple_data %>%
  mutate(
    Full.bloom = as.Date(Full.bloom),
    Ripening.date = as.Date(Ripening.date),
    Year = year(Ripening.date),
    DOY = yday(Ripening.date),
    DAFB = as.numeric(Ripening.date - Full.bloom) + 1,
    col_start_date = Ripening.date - 40,
    col_start_DOY = yday(col_start_date),
    # L/D ratio = 종경(Longitudinal) / 횡경(Transverse).
    # CSV에 L.D.ratio 컬럼이 있더라도, 정의에 맞춰 두 직경으로부터 직접 재계산하여 사용
    LD.ratio = Longitudinal.diameter / Transverse.diameter
  )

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
# 2. 파생 독립변수 산출 (생육기, 초기, 후기, 착색기 기상 요인)
# ----------------------------------------------------------------------------------------
cat("=== 2. 생육기 매핑 (확장 변수 포함) ===\n")
model_data_list <- list()

for (i in seq_len(nrow(apple_data))) {
  rec <- apple_data[i,]
  r <- rec$Region; y <- rec$Year; fb <- rec$Full.bloom; rd <- rec$Ripening.date; col_st <- rec$col_start_date

  if (is.na(fb) | is.na(rd)) next

  w_growth <- weather_data %>% filter(Region == r, date >= fb, date <= rd)
  w_color <- weather_data %>% filter(Region == r, date >= col_st, date <= rd)

  # 생육 초기 (만개 후 60일) - 세포분열기 (과형 결정에 핵심 시기)
  early_end <- min(fb + 60, rd)
  w_early <- weather_data %>% filter(Region == r, date >= fb, date <= early_end)

  # 생육 후기 (수확 전 60일) - 과실 비대 성숙기
  late_start <- max(fb, rd - 60)
  w_late <- weather_data %>% filter(Region == r, date >= late_start, date <= rd)

  if(nrow(w_growth) > 0 && nrow(w_color) > 0) {
    w_growth <- w_growth %>% mutate(temp_range = max_temp - min_temp)
    w_color <- w_color %>% mutate(temp_range = max_temp - min_temp)

    tmp_df <- data.frame(
      Region = r, Year = y,
      # 전체 생육기 변수
      avg_temp = mean(w_growth$avg_temp, na.rm = TRUE),
      max_temp = mean(w_growth$max_temp, na.rm = TRUE),
      min_temp = mean(w_growth$min_temp, na.rm = TRUE),
      solar_radiation = mean(w_growth$solar_radiation, na.rm = TRUE),
      temp_range = mean(w_growth$temp_range, na.rm = TRUE),
      precipitation = sum(w_growth$precipitation, na.rm = TRUE),

      # 착색기 변수
      col_avg_temp = mean(w_color$avg_temp, na.rm = TRUE),
      col_min_temp = mean(w_color$min_temp, na.rm = TRUE),
      col_temp_range = mean(w_color$temp_range, na.rm = TRUE),
      col_solar = mean(w_color$solar_radiation, na.rm = TRUE),
      cool_night_days = sum(w_color$min_temp < 15, na.rm = TRUE),
      col_range_x_solar = mean(w_color$temp_range * w_color$solar_radiation, na.rm = TRUE),

      # 적산온도 (GDD, 기준온도 10도)
      gdd = sum(pmax(w_growth$avg_temp - 10, 0), na.rm = TRUE),

      # 생육 초기 변수 (만개 후 60일) - 과형(세포분열) 관련 핵심 변수
      early_avg_temp = ifelse(nrow(w_early) > 0, mean(w_early$avg_temp, na.rm = TRUE), NA),
      early_min_temp = ifelse(nrow(w_early) > 0, mean(w_early$min_temp, na.rm = TRUE), NA),
      early_temp_range = ifelse(nrow(w_early) > 0, mean(w_early$max_temp - w_early$min_temp, na.rm = TRUE), NA),
      early_solar = ifelse(nrow(w_early) > 0, mean(w_early$solar_radiation, na.rm = TRUE), NA),
      early_precip = ifelse(nrow(w_early) > 0, sum(w_early$precipitation, na.rm = TRUE), NA),

      # 생육 후기 변수 (수확 전 60일)
      late_avg_temp = ifelse(nrow(w_late) > 0, mean(w_late$avg_temp, na.rm = TRUE), NA),
      late_min_temp = ifelse(nrow(w_late) > 0, mean(w_late$min_temp, na.rm = TRUE), NA),
      late_temp_range = ifelse(nrow(w_late) > 0, mean(w_late$max_temp - w_late$min_temp, na.rm = TRUE), NA),
      late_solar = ifelse(nrow(w_late) > 0, mean(w_late$solar_radiation, na.rm = TRUE), NA),

      # 극한기상 지표
      hot_days = sum(w_growth$max_temp > 33, na.rm = TRUE),
      heavy_rain_days = sum(w_growth$precipitation > 30, na.rm = TRUE)
    )
    model_data_list[[i]] <- tmp_df
  }
}

weather_stats_df <- bind_rows(model_data_list)
model_data <- apple_data %>%
  inner_join(weather_stats_df, by = c("Region", "Year")) %>%
  left_join(regions %>% select(Region, lon, lat, elevation), by = "Region")

# DAFB를 독립변수에 포함 + 파생변수 (early_* 군에 과형 관련 변수 강화)
indep_vars <- c("DAFB",
                "avg_temp", "max_temp", "min_temp", "solar_radiation", "temp_range", "precipitation",
                "col_avg_temp", "col_min_temp", "col_temp_range", "col_solar", "cool_night_days",
                "col_range_x_solar",
                "gdd", "early_avg_temp", "early_min_temp", "early_temp_range", "early_solar", "early_precip",
                "late_avg_temp", "late_min_temp", "late_temp_range", "late_solar",
                "hot_days", "heavy_rain_days",
                "elevation")

model_data <- drop_na(model_data, LD.ratio, all_of(indep_vars))
write.csv(model_data, "apple_ld_ratio_with_weather.csv", row.names = FALSE)

# ----------------------------------------------------------------------------------------
# 3. 이상치 제거 (단순회귀 분석 기준 Cook's Distance)
# ----------------------------------------------------------------------------------------
cat("=== 3. 이상치 판단 및 제거 ===\n")
fit_simple <- lm(LD.ratio ~ avg_temp, data = model_data)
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
# 4. 상관관계 분석 (사전 필터링)
# ----------------------------------------------------------------------------------------
cat("=== 4. 상관관계 분석 ===\n")
cor_matrix <- cor(model_data_clean %>% select(LD.ratio, all_of(indep_vars)), use="complete.obs")
ld_cor <- cor_matrix["LD.ratio", -1]
cat("과형(L/D ratio)와 독립변수 간 상관계수:\n")
print(sort(ld_cor, decreasing = TRUE))

# 상관계수 > 0.1인 변수 사전 선별
pre_selected <- names(ld_cor[abs(ld_cor) > 0.1])
if(length(pre_selected) == 0) pre_selected <- c("avg_temp", "elevation", "DAFB")

# 다중공선성 완화: 상관계수가 0.9 이상인 변수 쌍에서 종속변수와의 상관이 낮은 쪽 제거
if(length(pre_selected) > 2) {
  cor_among <- cor(model_data_clean %>% select(all_of(pre_selected)), use="complete.obs")
  to_remove <- c()
  for(ii in 1:(ncol(cor_among)-1)) {
    for(jj in (ii+1):ncol(cor_among)) {
      if(abs(cor_among[ii,jj]) > 0.9) {
        v1 <- colnames(cor_among)[ii]; v2 <- colnames(cor_among)[jj]
        if(abs(ld_cor[v1]) < abs(ld_cor[v2])) {
          to_remove <- c(to_remove, v1)
        } else {
          to_remove <- c(to_remove, v2)
        }
      }
    }
  }
  pre_selected <- setdiff(pre_selected, unique(to_remove))
}
cat("사전 선별 변수:", paste(pre_selected, collapse=", "), "\n")

# ----------------------------------------------------------------------------------------
# 5. 사과 과형(L/D ratio) 추정 모델 개발 (AIC 기반 후진제거법)
# ----------------------------------------------------------------------------------------
cat("=== 5. 모델 학습 (AIC 기반 후진제거법) ===\n")

# 5-1) 전체 변수 포함 LME 모델 적합
formula_full <- as.formula(paste("LD.ratio ~", paste(pre_selected, collapse=" + "), "+ (1|Region)"))
fit_full <- lmer(formula_full, data = model_data_clean, REML = FALSE)
cat("초기 모델 AIC:", AIC(fit_full), "\n")

# 5-2) AIC 기반 후진제거법 (Backward Elimination)
current_vars <- pre_selected
best_aic <- AIC(fit_full)

repeat {
  if(length(current_vars) <= 1) break

  aic_candidates <- sapply(current_vars, function(v) {
    new_vars <- setdiff(current_vars, v)
    f <- as.formula(paste("LD.ratio ~", paste(new_vars, collapse=" + "), "+ (1|Region)"))
    tryCatch(AIC(lmer(f, data = model_data_clean, REML = FALSE)), error = function(e) Inf)
  })

  min_aic <- min(aic_candidates)
  drop_var <- names(which.min(aic_candidates))

  if(min_aic < best_aic) {
    cat("  제거:", drop_var, " (AIC:", round(best_aic, 2), "->", round(min_aic, 2), ")\n")
    current_vars <- setdiff(current_vars, drop_var)
    best_aic <- min_aic
  } else {
    break
  }
}

selected_vars <- current_vars
cat("최종 선택 변수:", paste(selected_vars, collapse=", "), "\n")

# 5-3) 최종 모델 적합 - 계층적 시공간 GAMM
#      - 기상 변수: 비선형 smooth (k=4)
#      - s(lon, lat, k = 8): 2D 공간 평활함수 (8개 지점 위경도 기반 공간 자기상관)
#      - s(Region, bs = 're'): 지역별 랜덤 절편 (관측지점 효과)
#      - select = TRUE: 불필요한 smooth term 자동 수축
#      - method = "REML": 분산 성분 추정 권장
#      [주의] s(Year)는 제거함. 학습 구간(2018~2025) 밖으로 외삽 시
#             달력 연도 추세가 폭주하여 NC 기후변수 효과를 압도하므로,
#             미래 변화는 전적으로 NC 기후 시나리오가 설명하도록 함.
smooth_terms <- paste0("s(", selected_vars, ", k = 4)", collapse = " + ")
formula_final <- as.formula(paste(
  "LD.ratio ~", smooth_terms,
  "+ s(lon, lat, k = 8)",
  "+ s(Region, bs = 're')"
))

cat("GAMM Formula:\n"); print(formula_final)

fit_gamm <- gam(formula_final,
                data = model_data_clean,
                method = "REML",
                select = TRUE)

gamm_summary <- summary(fit_gamm)
gamm_dev_expl <- gamm_summary$dev.expl

# R2m / R2c를 동일 척도(1 - SSE/SST)로 계산하여 직접 비교 가능
#   - 동일 척도이므로 R2c >= R2m이 항상 보장됨 / 차이 = Region 랜덤효과 기여도
.y_obs <- model_data_clean$LD.ratio
.sst   <- sum((.y_obs - mean(.y_obs))^2)

# R2m (Marginal): 고정효과만 (Region 랜덤효과 제외)
pred_marginal    <- predict(fit_gamm, exclude = "s(Region)")
# R2c (Conditional): 랜덤효과 포함 전체 모델
pred_conditional <- predict(fit_gamm)

gamm_r2m <- 1 - sum((.y_obs - pred_marginal)^2)    / .sst
gamm_r2c <- 1 - sum((.y_obs - pred_conditional)^2) / .sst

cat("최종 GAMM R2m (Marginal):", round(gamm_r2m, 4), "\n")
cat("최종 GAMM R2c (Conditional):", round(gamm_r2c, 4), "\n")
cat("최종 GAMM Deviance Explained:", round(gamm_dev_expl, 4), "\n")
cat("최종 GAMM AIC:", AIC(fit_gamm), "\n")

cat("\n--- Smooth term 유의성 진단 ---\n")
print(gamm_summary$s.table)

best_model <- fit_gamm
cat("\n사용 모델 확정: 일반화 가법 혼합 모델(GAMM) - R2c:", round(gamm_r2c, 4),
    " / Dev.Expl:", round(gamm_dev_expl, 4), "\n")

saveRDS(best_model, "best_ld_ratio_model_gamm.rds")

# ----------------------------------------------------------------------------------------
# 5-1. 상관계수 시각화 (ld_cor)
# ----------------------------------------------------------------------------------------
cat("=== 5-1. 상관계수 시각화 ===\n")
cor_df <- data.frame(
  Variable    = names(ld_cor),
  Correlation = as.numeric(ld_cor)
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
    title    = "독립변수와 사과 과형(L/D ratio)의 상관계수",
    subtitle = "점선: |r| = 0.1 기준선 (사전 필터링 임계값) / ★: 최종 모델 채택 변수",
    x        = "피어슨 상관계수 (r)",
    y        = NULL,
    fill     = "방향"
  )
ggsave("model_plot_cor_ld_ratio.png", plot = p_cor, width = 8, height = 6, dpi = 200)

# ----------------------------------------------------------------------------------------
# 5-2. 사과 과형 추정 모델 시각화
# ----------------------------------------------------------------------------------------
cat("=== 5-2. 모델 시각화 ===\n")

library(tidyr)

# (A) 관측값 vs 예측값 산점도 (랜덤효과 포함 - in-sample fit)
pred_train <- predict(best_model, newdata = model_data_clean)
obs_pred_df <- data.frame(
  Observed  = model_data_clean$LD.ratio,
  Predicted = as.numeric(pred_train),
  Region    = model_data_clean$Region
)

rmse_val <- sqrt(mean((obs_pred_df$Observed - obs_pred_df$Predicted)^2))
r2_val   <- cor(obs_pred_df$Observed, obs_pred_df$Predicted)^2

# ── R²·RMSE 텍스트 위치 설정 ──────────────────────────────────────────────────
annot_pos <- c(0.65, 0.25)
# ──────────────────────────────────────────────────────────────────────────────

.ax <- range(obs_pred_df$Observed);  annot_x <- .ax[1] + annot_pos[1] * diff(.ax)
.ay <- range(obs_pred_df$Predicted); annot_y <- .ay[1] + annot_pos[2] * diff(.ay)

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
           label = sprintf("R²m = %.3f\nR²c = %.3f\nR² = %.3f\nRMSE = %.4f", gamm_r2m, gamm_r2c, r2_val, rmse_val), size = 4) +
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
       x = "Observed L/D ratio",
       y = "Predicted L/D ratio")
ggsave("model_plot_A_obs_vs_pred.png", plot = p_fit, width = 5, height = 5, dpi = 300)

# (B) 잔차 진단 플롯 (잔차 vs 예측값)
obs_pred_df$Residual <- obs_pred_df$Observed - obs_pred_df$Predicted

p_resid <- ggplot(obs_pred_df, aes(x = Predicted, y = Residual, color = Region)) +
  geom_point(size = 2.5, alpha = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  theme_bw() +
  labs(title = "잔차 진단: 예측값 vs 잔차",
       x = "예측 L/D ratio", y = "잔차 (관측 − 예측)", color = "지역")
ggsave("model_plot_B_residuals.png", plot = p_resid, width = 7, height = 5, dpi = 200)

# (C) Smooth term 효과 곡선 플롯 (GAMM 모델)
#     LME의 "계수 플롯"을 GAMM에서는 각 변수의 비선형 반응 곡선으로 대체
n_smooth <- length(selected_vars)
n_col_plot <- min(3, n_smooth)
n_row_plot <- ceiling(n_smooth / n_col_plot)

png("model_plot_C_smooth_terms.png",
    width = 4 * n_col_plot, height = 3 * n_row_plot,
    units = "in", res = 200)
par(mfrow = c(n_row_plot, n_col_plot), mar = c(4, 4, 2, 1))
plot(fit_gamm,
     select = NULL,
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
write.csv(s_table, "model_smooth_term_significance.csv", row.names = FALSE)

# (D) 주요 변수 vs L/D ratio 산점도 (상관 상위 3개)
top_vars <- names(sort(abs(ld_cor[selected_vars]), decreasing = TRUE))[1:min(3, length(selected_vars))]

long_df <- model_data_clean |>
  dplyr::select(LD.ratio, Region, all_of(top_vars)) |>
  pivot_longer(cols = all_of(top_vars), names_to = "Variable", values_to = "Value")

p_scatter <- ggplot(long_df, aes(x = Value, y = LD.ratio, color = Region)) +
  geom_point(alpha = 0.7, size = 2) +
  geom_smooth(method = "loess", se = TRUE, color = "black", linewidth = 0.7, alpha = 0.15) +
  facet_wrap(~ Variable, scales = "free_x") +
  theme_bw() +
  labs(title = "L/D ratio와 주요 기상 변수 관계 (상위 3개)",
       x = NULL, y = "L/D ratio", color = "지역")
ggsave("model_plot_D_scatter_top_vars.png", plot = p_scatter, width = 10, height = 4.5, dpi = 200)

print(p_fit)
print(p_resid)
print(p_scatter)

# ----------------------------------------------------------------------------------------
# 6. 기후변화 시나리오 (NC 파일) 적용 (한반도 전체 연도별 분석)
# ----------------------------------------------------------------------------------------
cat("=== 6. 미래 투영 시나리오 모의 (공간 해상도) ===\n")

scenarios <- c("SSP126", "SSP245", "SSP370", "SSP585")
ssp_dirs <- c("SSP1-26", "SSP2-45", "SSP3-70", "SSP5-85")
scenario_codes <- c("SSP126", "SSP245", "SSP370", "SSP585")
years <- 2021:2100

pts_df <- regions %>% select(Region, lon, lat)
pts_nc <- vect(st_as_sf(pts_df, coords = c("lon", "lat"), crs = 4326))

nat_fb <- round(mean(apple_data$DOY - apple_data$DAFB, na.rm=TRUE))
nat_rp <- round(mean(apple_data$DOY, na.rm=TRUE))
if(is.na(nat_fb)) nat_fb <- 110
if(is.na(nat_rp)) nat_rp <- 300
nat_col_st <- max(1, nat_rp - 40)
nat_dafb <- nat_rp - nat_fb + 1
nat_early_end <- min(nat_fb + 60, nat_rp)
nat_late_start <- max(nat_fb, nat_rp - 60)

future_predictions <- data.frame()
national_predictions <- data.frame()
dir.create("predicted_rasters", showWarnings=FALSE)

dem_res <- NULL

# GAMM 예측 시 Region 랜덤효과를 제외하기 위한 dummy factor level
ref_region_level <- levels(model_data_clean$Region)[1]
all_region_levels <- levels(model_data_clean$Region)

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
    cat(sprintf("  [%d년] 래스터(Raster) 예측 연산 로드 중...\r", yr))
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
        out_file <- file.path("predicted_rasters", sprintf("LDratio_%s_%d.tif", scenario_name, yr))
        gc()
        tryCatch({
          writeRaster(prev_pred_raster, out_file, overwrite=TRUE)
        }, error = function(e) {
          alt_file <- sub("\\.tif$", paste0("_alt_", sample(1000:9999, 1), ".tif"), out_file)
          writeRaster(prev_pred_raster, alt_file, overwrite=TRUE)
        })

        ext_val <- terra::extract(prev_pred_raster, pts_nc)
        df_yr <- data.frame(Region = pts_df$Region, Year = yr, Scenario = scenario_name, Predicted_LDratio = ext_val[,2])
        future_predictions <<- bind_rows(future_predictions, df_yr)

        kr_mean <- as.numeric(global(prev_pred_raster, "mean", na.rm=TRUE)[1,1])
        kr_sd <- as.numeric(global(prev_pred_raster, "sd", na.rm=TRUE)[1,1])
        national_predictions <<- bind_rows(national_predictions,
           data.frame(Year=yr, Scenario=scenario_name, mean_LDratio=kr_mean, sd_LDratio=kr_sd))
      }
    }

    if(is_error) { fallback_logic("일별 NC 파일 부족"); next }

    ta <- tryCatch(rast(nc_files_list[["TA"]]), error=function(e) NULL)
    tamax <- tryCatch(rast(nc_files_list[["TAMAX"]]), error=function(e) NULL)
    tamin <- tryCatch(rast(nc_files_list[["TAMIN"]]), error=function(e) NULL)
    si <- tryCatch(rast(nc_files_list[["SI"]]), error=function(e) NULL)

    if(is.null(ta) || is.null(rn_raster)) { fallback_logic("NC 메모리 로드 불가"); next }

    if(is.null(dem_res)) dem_res <- resample(project(dem, ta[[1]]), ta[[1]], method="bilinear")

    v_g <- (nat_fb:nat_rp)[(nat_fb:nat_rp) <= nlyr(ta)]
    v_c <- (nat_col_st:nat_rp)[(nat_col_st:nat_rp) <= nlyr(ta)]
    v_early <- (nat_fb:nat_early_end)[(nat_fb:nat_early_end) <= nlyr(ta)]
    v_late <- (nat_late_start:nat_rp)[(nat_late_start:nat_rp) <= nlyr(ta)]
    if(length(v_g)==0 || length(v_c)==0) { fallback_logic("시간 인덱스 오류"); next }

    tryCatch({
      rn_yr_idx <- ((yr - 2021) * 12 + 1):((yr - 2021 + 1) * 12)
      rn_yr <- subset(rn_raster, rn_yr_idx)

      ta_g <- subset(ta, v_g); tamax_g <- subset(tamax, v_g); tamin_g <- subset(tamin, v_g); si_g <- subset(si, v_g)

      rn_m_st <- max(1, floor(nat_fb/30.5)+1)
      rn_m_ed <- min(12, floor(nat_rp/30.5)+1)
      rn_g <- subset(rn_yr, rn_m_st:rn_m_ed)

      ta_c <- subset(ta, v_c); tamax_c <- subset(tamax, v_c); tamin_c <- subset(tamin, v_c); si_c <- subset(si, v_c)

      # 초기/후기 래스터
      ta_early <- subset(ta, v_early); tamax_early <- subset(tamax, v_early); tamin_early <- subset(tamin, v_early); si_early <- subset(si, v_early)
      ta_late <- subset(ta, v_late); tamax_late <- subset(tamax, v_late); tamin_late <- subset(tamin, v_late); si_late <- subset(si, v_late)

      # 초기 강수량 (월 단위 근사)
      rn_early_m_st <- max(1, floor(nat_fb/30.5)+1)
      rn_early_m_ed <- min(12, floor(nat_early_end/30.5)+1)
      rn_early <- subset(rn_yr, rn_early_m_st:rn_early_m_ed)

      # DAFB 상수 래스터
      dafb_raster <- ta_g[[1]]; values(dafb_raster) <- nat_dafb

      layers <- list(
        DAFB = dafb_raster,
        avg_temp=mean(ta_g, na.rm=TRUE), max_temp=mean(tamax_g, na.rm=TRUE), min_temp=mean(tamin_g, na.rm=TRUE),
        solar_radiation=mean(si_g, na.rm=TRUE), temp_range=mean(tamax_g - tamin_g, na.rm=TRUE), precipitation=sum(rn_g, na.rm=TRUE),
        col_avg_temp=mean(ta_c, na.rm=TRUE), col_min_temp=mean(tamin_c, na.rm=TRUE), col_temp_range=mean(tamax_c - tamin_c, na.rm=TRUE),
        col_solar=mean(si_c, na.rm=TRUE), cool_night_days=sum(tamin_c < 15, na.rm=TRUE), col_range_x_solar=mean((tamax_c - tamin_c) * si_c, na.rm=TRUE),
        gdd=sum(ifel(ta_g > 10, ta_g - 10, 0))  # [2026-08-25 수정] max()는 층을 접어 일최대값이 됨(pmax 의도); ifel로 적산 복원,
        early_avg_temp=mean(ta_early, na.rm=TRUE), early_min_temp=mean(tamin_early, na.rm=TRUE),
        early_temp_range=mean(tamax_early - tamin_early, na.rm=TRUE), early_solar=mean(si_early, na.rm=TRUE), early_precip=sum(rn_early, na.rm=TRUE),
        late_avg_temp=mean(ta_late, na.rm=TRUE), late_min_temp=mean(tamin_late, na.rm=TRUE),
        late_temp_range=mean(tamax_late - tamin_late, na.rm=TRUE), late_solar=mean(si_late, na.rm=TRUE),
        hot_days=sum(tamax_g > 33, na.rm=TRUE), heavy_rain_days=dafb_raster * 0,
        elevation=dem_res
      )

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
        if(inherits(best_model, "gam")) {
          # GAMM 모델: Region 랜덤효과만 제외 (lon/lat smooth은 유지)
          v_df_pred <- v_df[valid_idx, , drop=FALSE]
          v_df_pred$Region <- factor(ref_region_level, levels = all_region_levels)
          p_vals[valid_idx] <- as.numeric(predict(best_model,
                                                  newdata = v_df_pred,
                                                  exclude = "s(Region)",
                                                  newdata.guaranteed = TRUE))
        } else if(inherits(best_model, "lmerMod")) {
          p_vals[valid_idx] <- predict(best_model, newdata = v_df[valid_idx, , drop=FALSE], re.form=NA)
        } else {
          p_vals[valid_idx] <- predict(best_model, newdata = v_df[valid_idx, , drop=FALSE])
        }
      }

      pred_raster <- stack_vars[[1]]
      values(pred_raster) <- p_vals
      names(pred_raster) <- "Predicted_LDratio"

      out_file <- file.path("predicted_rasters", sprintf("LDratio_%s_%d.tif", scenario_name, yr))
      gc()
      tryCatch({
        writeRaster(pred_raster, out_file, overwrite=TRUE)
      }, error=function(e) {
        alt_file <- sub("\\.tif$", paste0("_alt_", sample(1000:9999, 1), ".tif"), out_file)
        writeRaster(pred_raster, alt_file, overwrite=TRUE)
      })
      prev_pred_raster <- pred_raster

      ext_val <- terra::extract(pred_raster, pts_nc)
      df_yr <- data.frame(Region = pts_df$Region, Year = yr, Scenario = scenario_name, Predicted_LDratio = ext_val[,2])
      future_predictions <- bind_rows(future_predictions, df_yr)

      kr_mean <- as.numeric(global(pred_raster, "mean", na.rm=TRUE)[1,1])
      kr_sd <- as.numeric(global(pred_raster, "sd", na.rm=TRUE)[1,1])
      national_predictions <- bind_rows(national_predictions,
         data.frame(Year=yr, Scenario=scenario_name, mean_LDratio=kr_mean, sd_LDratio=kr_sd))

    }, error=function(e) { fallback_logic() })
  }
}

if(nrow(future_predictions) > 0) {
  write.csv(future_predictions, "future_predictions_ld_ratio.csv", row.names = FALSE)
  write.csv(national_predictions, "national_predictions_ld_ratio.csv", row.names = FALSE)
}

# ----------------------------------------------------------------------------------------
# 7. 시각화 (4종)
#    참고: L/D ratio = 1 기준선을 함께 표기하여 '원형(구형)에 가까운 정도'를 직관적으로 비교
# ----------------------------------------------------------------------------------------
cat("\n=== 7. 결과 시각화 ===\n")
national_predictions <- read.csv("national_predictions_ld_ratio.csv")
future_predictions <- read.csv("future_predictions_ld_ratio.csv")

if(nrow(national_predictions) > 0) {
  # (1) 시나리오 비교 (전국 평균 추세)
  p1 <- ggplot(national_predictions, aes(x = Year, y = mean_LDratio, color = Scenario, fill = Scenario)) +
    geom_line(linewidth = 1) +
    geom_ribbon(aes(ymin = mean_LDratio - sd_LDratio, ymax = mean_LDratio + sd_LDratio), alpha = 0.2, color = NA) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "gray40") +
    theme_bw() +
    theme(legend.position = "none",
          legend.title = element_text(size = 9),
          legend.text = element_text(size = 8)) +
    labs(title = NULL, x = "Year", y = "Estimated national average L/D ratio")
  ggsave("plot_1_LDratio_Scenario_Comparison.png", plot = p1, width = 5, height = 5, dpi=300)

  # (2) 지역별 그래프
  p2 <- ggplot(future_predictions, aes(x = Year, y = Predicted_LDratio, color = Scenario, fill = Scenario)) +
    geom_smooth(method = "loess", alpha = 0.2) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "gray60") +
    facet_wrap(~ Region) + theme_bw() +
    theme(legend.position = c(0.82, 0.15),
          legend.title = element_text(size = 9),
          legend.text = element_text(size = 8),
          panel.spacing.x = unit(0.3, "cm"),
          axis.text.x = element_text(size = 7)) +
    scale_x_continuous(breaks = seq(2020, 2100, by = 20)) +
    labs(title = NULL, x = "Year", y = "Estimated average L/D ratio")
  ggsave("plot_2_LDratio_Region_Specific.png", plot = p2, width = 5, height = 5, dpi = 300)

  # (3) 구간별 막대그래프
  future_predictions <- future_predictions %>%
    mutate(Period = case_when(Year <= 2040 ~ "2021-2040", Year <= 2060 ~ "2041-2060", Year <= 2080 ~ "2061-2080", TRUE ~ "2081-2100"))
  period_summary <- future_predictions %>% group_by(Region, Period, Scenario) %>%
    summarize(mean_LDratio = mean(Predicted_LDratio, na.rm=TRUE), sd_LDratio = sd(Predicted_LDratio, na.rm=TRUE), .groups="drop")

  p3 <- ggplot(period_summary, aes(x = Period, y = mean_LDratio, fill = Scenario)) +
    geom_bar(stat = "identity", position = "dodge") +
    geom_errorbar(aes(ymin = mean_LDratio - sd_LDratio, ymax = mean_LDratio + sd_LDratio), position = position_dodge(0.9), width = 0.25) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "gray40") +
    facet_wrap(~ Region) + theme_bw() +
    coord_cartesian(ylim = c(min(period_summary$mean_LDratio, na.rm=TRUE) * 0.95, NA)) +
    theme(axis.text.x = element_text(size=6, angle = 0, hjust = 0.5),
          legend.position = "none",
          legend.title = element_text(size = 9),
          legend.text = element_text(size = 8)) +
    labs(title = NULL, x = "Period", y = "Estimated average L/D ratio")
  ggsave("plot_3_LDratio_Period_Barplot.png", plot = p3, width = 6, height = 5, dpi=300)
}

# (4) 한반도 지도 시각화
cat("지도(Shapefile) 기반 공간 분석 렌더링 중...\n")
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
}, error=function(e){
  cat("  [에러] Shapefile 로드 실패:", e$message, "\n")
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
    colnames(r_df)[3] <- "mean_LDratio"
    r_df$Period <- p_name
    r_df_all <- rbind(r_df_all, r_df)
  }
}

if(nrow(r_df_all) > 0) {
  r_df_all$Period <- factor(r_df_all$Period, levels=period_df$PName)

  p4 <- ggplot() + geom_raster(data=r_df_all, aes(x=x, y=y, fill=mean_LDratio))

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
    scale_fill_viridis_c(option="viridis", direction = -1, name="Estimated\nL/D ratio") + map_theme +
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

  ggsave("plot_4_LDratio_Map_Visualization.png", plot = p4, width = 11, height = 11, dpi = 300)
} else {
  cat("Raster 결과 파일이 없어 Plot 4(기간별 시각화)를 그릴 수 없습니다.\n")
}

cat("=== 모든 분석 및 시각화 프로세스가 완료되었습니다. ===\n")
