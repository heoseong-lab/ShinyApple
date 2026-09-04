# ========================================================================================
# Path: D:/Climate_change_20260824/06_Acidity/acidity_reanalysis_noyear.R
# Description: 사과 산도(titratable acidity) 모델 감사(audit), 연도 항 처리, 산도 그래프 재작성
#
#   Part 1. 보정 자료 재구성 + 저장된 모델(best_acidity_model_gamm.rds)의 항 구성 확인
#   Part 2. 모델 변형 비교
#             basic     : Acidity ~ s(기후변수, k=4) + s(Region, bs='re')
#             st_year   : basic + s(lon, lat, k=8) + s(Year, k=6)   (원고 Methods의 서술)
#             st_noyear : basic + s(lon, lat, k=8)
#           + s(Year)를 2100년까지 평가했을 때의 외삽 크기 진단
#   Part 3. 투영 래스터 준비
#             RUN_MODE = "audit"   : 기존 predicted_rasters/ 사용
#                                    (저장 모델에 s(Year)가 있으면 그 기여분을 정확히 빼서 저장)
#             RUN_MODE = "project" : PROJECT_MODEL로 NetCDF 재투영 (연도 항은 투영에서 제외)
#                                    * d:/SSP1-26 등 NetCDF 폴더 필요, 수 시간 소요
#   Part 4. 산도 그래프 재작성
#             fig2c_acidity_national         : 국가 평균 궤적 (Fig. 2c)
#             fig3c_input_site_acidity.csv   : Fig. 3c용 지점별 2081-2100 평균과 관측 기준선
#             fig6b_acidity_change_SSP585    : 2081-2100 - 2021-2040 변화 지도 (Fig. 6b)
#             plot_1 ~ plot_4                : 원 스크립트의 4종 그래프 (접미사 OUT_TAG)
#   Part 5. 원고용 요약 수치 (기간 평균, % 변화, 최소값 연도, 변화 지도 분위수)
#
# 실행: RStudio에서 setwd 후 source(). 모든 출력은 figures/<OUT_TAG>/ 및
#       predicted_rasters_<OUT_TAG>/ 에 저장되며 기존 파일은 덮어쓰지 않는다.
# ========================================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(lubridate)
  library(ggplot2)
  library(mgcv)
  library(lme4)
  library(terra)
  library(sf)
})

setwd("D:/Climate_change_20260824/06_Acidity")

# ----------------------------------------------------------------------------------------
# 0. 설정
# ----------------------------------------------------------------------------------------
RUN_MODE       <- "audit"       # "audit" 또는 "project"
PROJECT_MODEL  <- "st_noyear"   # RUN_MODE == "project"일 때 사용할 모델: "basic" | "st_year" | "st_noyear"
OUT_TAG        <- "v2"          # 출력 접미사
FIG_DIR        <- file.path("figures", OUT_TAG)
RASTER_DIR_IN  <- "predicted_rasters"
RASTER_DIR_OUT <- paste0("predicted_rasters_", OUT_TAG)
MAP_DIR        <- "d:/map/"     # 남한 행정경계 shapefile 폴더 (원 스크립트와 동일, 없어도 진행)

SCENARIOS   <- c("SSP126", "SSP245", "SSP370", "SSP585")
SCEN_LABELS <- c(SSP126 = "SSP1-2.6", SSP245 = "SSP2-4.5", SSP370 = "SSP3-7.0", SSP585 = "SSP5-8.5")
YEARS       <- 2021:2100
PERIODS     <- data.frame(PName = c("2021-2040", "2041-2060", "2061-2080", "2081-2100"),
                          Start = c(2021, 2041, 2061, 2081),
                          End   = c(2040, 2060, 2080, 2100),
                          stringsAsFactors = FALSE)

dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

regions <- data.frame(
  Region = c("Gunwi", "Cheongsong", "Yeongju", "Jangsu", "Geochang", "Chungju", "Pocheon", "Hwaseong"),
  lon    = c(128.57, 129.16, 128.62, 127.52, 127.91, 127.99, 127.20, 126.82),
  lat    = c(36.24, 36.43, 36.81, 35.65, 35.67, 36.97, 38.11, 37.20),
  stringsAsFactors = FALSE
)

log_lines <- character(0)
logmsg <- function(...) {
  msg <- sprintf(...)
  cat(msg, "\n")
  log_lines <<- c(log_lines, msg)
}

# ----------------------------------------------------------------------------------------
# 1. 보정 자료 재구성 (원 스크립트와 동일한 이상치 제거) + 저장 모델 확인
# ----------------------------------------------------------------------------------------
logmsg("=== 1. 보정 자료 및 저장 모델 확인 ===")

model_data <- read.csv("apple_acidity_with_weather.csv")
if (!all(c("lon", "lat") %in% names(model_data))) {
  model_data <- left_join(model_data, regions[, c("Region", "lon", "lat")], by = "Region")
}

fit_simple <- lm(Acidity ~ avg_temp, data = model_data)
cooksd     <- cooks.distance(fit_simple)
outliers   <- which(cooksd > 4 / nrow(model_data))
model_data_clean <- if (length(outliers) > 0) model_data[-outliers, ] else model_data
model_data_clean$Region <- factor(model_data_clean$Region)

logmsg("전체 site-year: %d, 이상치 제거: %d건 (%s), 보정 n = %d",
       nrow(model_data), length(outliers),
       if (length(outliers) > 0) paste(sprintf("%s %d", model_data$Region[outliers], model_data$Year[outliers]), collapse = "; ") else "없음",
       nrow(model_data_clean))

best_model    <- readRDS("best_acidity_model_gamm.rds")
smooth_labels <- vapply(best_model$smooth, function(s) s$label, character(1))
climate_vars  <- setdiff(unique(unlist(lapply(best_model$smooth, function(s) s$term))),
                         c("Region", "Year", "lon", "lat"))
has_year  <- "s(Year)"    %in% smooth_labels
has_space <- "s(lon,lat)" %in% smooth_labels

logmsg("저장 모델의 smooth 항: %s", paste(smooth_labels, collapse = ", "))
logmsg("s(Year) 포함: %s / s(lon,lat) 포함: %s", has_year, has_space)
logmsg("기후 공변량 (%d개): %s", length(climate_vars), paste(climate_vars, collapse = ", "))
logmsg("저장 모델 n = %d (보정 자료 n = %d)", nrow(best_model$model), nrow(model_data_clean))
if (nrow(best_model$model) != nrow(model_data_clean)) {
  warning("저장 모델의 표본 수가 재구성한 보정 자료와 다릅니다. 이상치 제거 규칙 또는 입력 CSV를 확인하십시오.")
}

# ----------------------------------------------------------------------------------------
# 2. 모델 변형 비교 + 연도 항 외삽 진단
# ----------------------------------------------------------------------------------------
logmsg("=== 2. 모델 변형 비교 ===")

smooth_terms <- paste0("s(", climate_vars, ", k = 4)", collapse = " + ")
formulas <- list(
  basic     = as.formula(paste("Acidity ~", smooth_terms, "+ s(Region, bs = 're')")),
  st_year   = as.formula(paste("Acidity ~", smooth_terms, "+ s(lon, lat, k = 8) + s(Year, k = 6) + s(Region, bs = 're')")),
  st_noyear = as.formula(paste("Acidity ~", smooth_terms, "+ s(lon, lat, k = 8) + s(Region, bs = 're')"))
)
fit_variant <- function(f) gam(f, data = model_data_clean, method = "REML", select = TRUE)
models <- lapply(formulas, fit_variant)

# 저장 모델이 어느 변형인지 판정하고 계수 재현 여부 검증
saved_variant <- if (has_year && has_space) "st_year" else if (has_space) "st_noyear" else "basic"
if (identical(names(coef(models[[saved_variant]])), names(coef(best_model)))) {
  logmsg("저장 모델 = '%s' 변형. 재적합 계수와의 최대 절대차 = %.2e",
         saved_variant, max(abs(coef(models[[saved_variant]]) - coef(best_model))))
} else {
  logmsg("저장 모델('%s')의 계수 이름이 재적합 모델과 달라 재현 검증을 생략합니다.", saved_variant)
}

y_obs <- model_data_clean$Acidity
sst   <- sum((y_obs - mean(y_obs))^2)

variant_metrics <- function(m, name) {
  pm <- predict(m, exclude = "s(Region)")   # marginal: Region 랜덤효과 제외
  pc <- predict(m)                          # conditional: 전체
  st <- summary(m)$s.table
  get_edf <- function(lbl) if (lbl %in% rownames(st)) st[lbl, "edf"] else NA_real_
  data.frame(variant    = name,
             n          = nrow(m$model),
             R2m        = 1 - sum((y_obs - pm)^2) / sst,
             R2c        = 1 - sum((y_obs - pc)^2) / sst,
             RMSE       = sqrt(mean((y_obs - pc)^2)),
             AIC        = AIC(m),
             dev_expl   = summary(m)$dev.expl,
             edf_year   = get_edf("s(Year)"),
             edf_space  = get_edf("s(lon,lat)"),
             edf_region = get_edf("s(Region)"),
             stringsAsFactors = FALSE)
}
cmp <- bind_rows(mapply(variant_metrics, models, names(models), SIMPLIFY = FALSE))
print(cmp, digits = 4)
write.csv(cmp, file.path(FIG_DIR, "acidity_model_variants_comparison.csv"), row.names = FALSE)

edf_tables <- bind_rows(lapply(names(models), function(nm) {
  st <- as.data.frame(summary(models[[nm]])$s.table)
  st$Term <- rownames(st); st$variant <- nm
  rownames(st) <- NULL
  st
}))
write.csv(edf_tables, file.path(FIG_DIR, "acidity_model_variants_smooth_terms.csv"), row.names = FALSE)

# 연도 항 진단: st_year 변형의 s(Year)를 보정 기간 안팎에서 평가
yrs_curve <- 2018:2100
nd_year   <- model_data_clean[rep(1, length(yrs_curve)), ]
nd_year$Year <- yrs_curve
pt <- predict(models$st_year, newdata = nd_year, type = "terms", se.fit = TRUE)
year_term <- data.frame(Year = yrs_curve,
                        s_Year = as.numeric(pt$fit[, "s(Year)"]),
                        se     = as.numeric(pt$se.fit[, "s(Year)"]),
                        in_calibration = yrs_curve <= 2025)
write.csv(year_term, file.path(FIG_DIR, "diag_year_term_values.csv"), row.names = FALSE)

yt_show <- year_term[year_term$Year %in% c(2018:2025, 2040, 2060, 2080, 2100), c("Year", "s_Year", "se")]
cat("\n[st_year 변형] s(Year) 부분효과 (단위: % malic acid)\n")
print(yt_show, digits = 4, row.names = FALSE)
logmsg("st_year 변형에서 s(Year)를 2100년에 평가했을 때의 기여: %.4f (%% malic acid), edf = %.3f",
       year_term$s_Year[year_term$Year == 2100], cmp$edf_year[cmp$variant == "st_year"])

p_year <- ggplot(year_term, aes(Year, s_Year)) +
  annotate("rect", xmin = 2018, xmax = 2025, ymin = -Inf, ymax = Inf, alpha = 0.15, fill = "steelblue") +
  geom_ribbon(aes(ymin = s_Year - 2 * se, ymax = s_Year + 2 * se), alpha = 0.2) +
  geom_line(linewidth = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  theme_bw() +
  labs(x = "Year", y = "Partial effect of the calendar-year smooth (% malic acid)",
       subtitle = "Shaded band: calibration years 2018-2025; beyond 2025 the smooth is extrapolated")
ggsave(file.path(FIG_DIR, "diag_year_term_extrapolation.png"), p_year, width = 6, height = 4, dpi = 300)

# ----------------------------------------------------------------------------------------
# 3. 투영 래스터 준비
# ----------------------------------------------------------------------------------------
logmsg("=== 3. 투영 래스터 준비 (RUN_MODE = %s) ===", RUN_MODE)

find_tif <- function(dir, scen, yr) {
  f <- list.files(dir, pattern = sprintf("^Acidity_%s_%d(_alt.*)?\\.tif$", scen, yr), full.names = TRUE)
  if (length(f) == 0) NA_character_ else f[1]
}

# 3-A. 저장 모델에 s(Year)가 있는 경우: 기존 래스터에서 연도 항 기여분을 정확히 제거
#      (가우시안 가법모델이므로 pred_noyear = pred - f_year(연도), 모든 격자에 동일 상수)
#      원 스크립트의 fallback(전년도 래스터 재활용)으로 복제된 연도는 실제 예측 연도의 f_year를 뺀다.
strip_year_term <- function(model, dir_in, dir_out) {
  dir.create(dir_out, showWarnings = FALSE)
  nd <- model_data_clean[rep(1, length(YEARS)), ]
  nd$Year <- YEARS
  f_year <- as.numeric(predict(model, newdata = nd, type = "terms")[, "s(Year)"])
  names(f_year) <- YEARS
  n_written <- 0; n_carried <- 0
  for (scen in SCENARIOS) {
    prev_vals <- NULL; eff_year <- NA
    for (yr in YEARS) {
      f_in <- find_tif(dir_in, scen, yr)
      if (is.na(f_in)) next
      r <- rast(f_in)
      v <- values(r)[, 1]
      carried <- !is.null(prev_vals) &&
        identical(is.na(v), is.na(prev_vals)) &&
        isTRUE(max(abs(v - prev_vals), na.rm = TRUE) < 1e-7)
      if (!carried) eff_year <- yr else n_carried <- n_carried + 1
      r_out <- r - f_year[[as.character(eff_year)]]
      names(r_out) <- "Predicted_Acidity"
      writeRaster(r_out, file.path(dir_out, sprintf("Acidity_%s_%d.tif", scen, yr)), overwrite = TRUE)
      prev_vals <- v
      n_written <- n_written + 1
    }
  }
  logmsg("연도 항 제거 래스터 %d개 저장 (%s), 전년도 복제 연도 %d개 감지", n_written, dir_out, n_carried)
  invisible(f_year)
}

# 3-B. NetCDF 재투영 (원 스크립트 6절을 함수화, 연도 항은 exclude로 제외)
run_projection <- function(model, out_dir, exclude_terms = c("s(Region)", "s(Year)")) {
  dir.create(out_dir, showWarnings = FALSE)
  labels_model  <- vapply(model$smooth, function(s) s$label, character(1))
  exclude_terms <- intersect(exclude_terms, labels_model)
  sel_vars <- setdiff(unique(unlist(lapply(model$smooth, function(s) s$term))),
                      c("Region", "Year", "lon", "lat"))
  logmsg("재투영 모델 항: %s / 투영 제외 항: %s", paste(labels_model, collapse = ", "),
         paste(exclude_terms, collapse = ", "))

  ssp_dirs <- c(SSP126 = "d:/SSP1-26", SSP245 = "d:/SSP2-45", SSP370 = "d:/SSP3-70", SSP585 = "d:/SSP5-85")
  dem      <- if ("elevation" %in% sel_vars) rast("D:/Climate_change_20260824/00_Common/Korea90m_GRS80.img") else NULL
  dem_res  <- NULL

  apple_raw <- read.csv("apple_fruit_quality.csv", check.names = FALSE)
  colnames(apple_raw) <- make.names(colnames(apple_raw))
  apple_raw <- apple_raw %>%
    mutate(Full.bloom = as.Date(Full.bloom), Ripening.date = as.Date(Ripening.date),
           DOY = yday(Ripening.date), DAFB = as.numeric(Ripening.date - Full.bloom) + 1)
  nat_fb <- round(mean(apple_raw$DOY - apple_raw$DAFB, na.rm = TRUE))
  nat_rp <- round(mean(apple_raw$DOY, na.rm = TRUE))
  if (is.na(nat_fb)) nat_fb <- 110
  if (is.na(nat_rp)) nat_rp <- 300
  nat_col_st     <- max(1, nat_rp - 40)
  nat_dafb       <- nat_rp - nat_fb + 1
  nat_early_end  <- min(nat_fb + 60, nat_rp)
  nat_late_start <- max(nat_fb, nat_rp - 60)
  region_levels  <- levels(model_data_clean$Region)

  for (scen in SCENARIOS) {
    ssp_dir <- ssp_dirs[[scen]]
    cat("\nProcessing:", scen, "\n")
    if (!dir.exists(ssp_dir)) { cat("  - 폴더 없음, 건너뜀:", ssp_dir, "\n"); next }
    rn_file <- list.files(ssp_dir, pattern = paste0("AR6_", scen, ".*_RN_.*\\.nc$"),
                          recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
    if (length(rn_file) == 0) { cat("  - RN 파일 누락, 건너뜀\n"); next }
    rn_raster <- tryCatch(rast(rn_file[1]), error = function(e) NULL)
    prev_pred <- NULL

    for (yr in YEARS) {
      cat(sprintf("  [%d] %s\r", yr, scen))
      out_file <- file.path(out_dir, sprintf("Acidity_%s_%d.tif", scen, yr))
      nc <- list(); ok <- TRUE
      for (v in c("TA", "TAMAX", "TAMIN", "SI")) {
        f <- list.files(ssp_dir, pattern = paste0("AR6_", scen, "_.*_skorea_", v, "_.*_", yr, "\\.nc$"),
                        recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
        if (length(f) == 0) { ok <- FALSE; break }
        nc[[v]] <- f[1]
      }
      carry_forward <- function(msg) {
        cat(sprintf("\n  [%d] %s -> 전년도 예측 재활용\n", yr, msg))
        if (!is.null(prev_pred)) writeRaster(prev_pred, out_file, overwrite = TRUE)
      }
      if (!ok || is.null(rn_raster)) { carry_forward("NC 파일 누락"); next }

      pred <- tryCatch({
        ta <- rast(nc$TA); tamax <- rast(nc$TAMAX); tamin <- rast(nc$TAMIN); si <- rast(nc$SI)
        v_g     <- (nat_fb:nat_rp)[(nat_fb:nat_rp) <= nlyr(ta)]
        v_c     <- (nat_col_st:nat_rp)[(nat_col_st:nat_rp) <= nlyr(ta)]
        v_early <- (nat_fb:nat_early_end)[(nat_fb:nat_early_end) <= nlyr(ta)]
        v_late  <- (nat_late_start:nat_rp)[(nat_late_start:nat_rp) <= nlyr(ta)]
        if (length(v_g) == 0 || length(v_c) == 0) stop("시간 인덱스 오류")

        rn_yr    <- subset(rn_raster, ((yr - 2021) * 12 + 1):((yr - 2021 + 1) * 12))
        rn_g     <- subset(rn_yr, max(1, floor(nat_fb / 30.5) + 1):min(12, floor(nat_rp / 30.5) + 1))
        rn_early <- subset(rn_yr, max(1, floor(nat_fb / 30.5) + 1):min(12, floor(nat_early_end / 30.5) + 1))

        ta_g <- subset(ta, v_g); tamax_g <- subset(tamax, v_g); tamin_g <- subset(tamin, v_g); si_g <- subset(si, v_g)
        ta_c <- subset(ta, v_c); tamax_c <- subset(tamax, v_c); tamin_c <- subset(tamin, v_c); si_c <- subset(si, v_c)
        ta_early <- subset(ta, v_early); si_early <- subset(si, v_early)
        ta_late <- subset(ta, v_late); tamax_late <- subset(tamax, v_late)
        tamin_late <- subset(tamin, v_late); si_late <- subset(si, v_late)

        dafb_raster <- ta_g[[1]]; values(dafb_raster) <- nat_dafb
        if (!is.null(dem) && is.null(dem_res)) {
          dem_res <- resample(project(dem, ta[[1]]), ta[[1]], method = "bilinear")
        }

        layers <- list(
          DAFB = dafb_raster,
          avg_temp = mean(ta_g, na.rm = TRUE), max_temp = mean(tamax_g, na.rm = TRUE),
          min_temp = mean(tamin_g, na.rm = TRUE), solar_radiation = mean(si_g, na.rm = TRUE),
          temp_range = mean(tamax_g - tamin_g, na.rm = TRUE), precipitation = sum(rn_g, na.rm = TRUE),
          col_avg_temp = mean(ta_c, na.rm = TRUE), col_min_temp = mean(tamin_c, na.rm = TRUE),
          col_temp_range = mean(tamax_c - tamin_c, na.rm = TRUE), col_solar = mean(si_c, na.rm = TRUE),
          cool_night_days = sum(tamin_c < 15, na.rm = TRUE),
          col_range_x_solar = mean((tamax_c - tamin_c) * si_c, na.rm = TRUE),
          gdd = sum(ifel(ta_g > 10, ta_g - 10, 0))  # [2026-08-25 수정] max()는 층을 접어 일최대값이 됨(pmax 의도); ifel로 적산 복원,
          early_avg_temp = mean(ta_early, na.rm = TRUE), early_solar = mean(si_early, na.rm = TRUE),
          early_precip = sum(rn_early, na.rm = TRUE),
          late_avg_temp = mean(ta_late, na.rm = TRUE), late_min_temp = mean(tamin_late, na.rm = TRUE),
          late_temp_range = mean(tamax_late - tamin_late, na.rm = TRUE), late_solar = mean(si_late, na.rm = TRUE),
          hot_days = sum(tamax_g > 33, na.rm = TRUE), heavy_rain_days = dafb_raster * 0
        )
        if (!is.null(dem_res)) layers$elevation <- dem_res
        stack_vars <- rast(layers[names(layers) %in% sel_vars])

        v_df <- as.data.frame(values(stack_vars, dataframe = TRUE))
        cell_xy <- terra::xyFromCell(stack_vars, 1:ncell(stack_vars))
        if (!terra::is.lonlat(stack_vars)) {
          cell_xy <- terra::crds(terra::project(
            terra::vect(cell_xy, type = "points", crs = terra::crs(stack_vars)), "EPSG:4326"))
        }
        v_df$lon    <- cell_xy[, 1]
        v_df$lat    <- cell_xy[, 2]
        v_df$Year   <- yr
        v_df$Region <- factor(region_levels[1], levels = region_levels)

        valid  <- complete.cases(v_df[, c(sel_vars, "lon", "lat"), drop = FALSE])
        p_vals <- rep(NA_real_, nrow(v_df))
        p_vals[valid] <- as.numeric(predict(model, newdata = v_df[valid, , drop = FALSE],
                                            exclude = exclude_terms, newdata.guaranteed = TRUE))
        pr <- stack_vars[[1]]
        values(pr) <- p_vals
        names(pr) <- "Predicted_Acidity"
        pr
      }, error = function(e) { carry_forward(conditionMessage(e)); NULL })

      if (is.null(pred)) next
      writeRaster(pred, out_file, overwrite = TRUE)
      prev_pred <- pred
    }
  }
  invisible(NULL)
}

if (RUN_MODE == "audit") {
  if (!has_year) {
    raster_dir_use <- RASTER_DIR_IN
    logmsg("저장 모델에 s(Year)가 없으므로 기존 래스터(%s)를 그대로 사용합니다. 논문의 산도 투영에는 연도 항 외삽이 포함되어 있지 않습니다.", RASTER_DIR_IN)
  } else {
    strip_year_term(best_model, RASTER_DIR_IN, RASTER_DIR_OUT)
    raster_dir_use <- RASTER_DIR_OUT
  }
} else if (RUN_MODE == "project") {
  run_projection(models[[PROJECT_MODEL]], RASTER_DIR_OUT)
  raster_dir_use <- RASTER_DIR_OUT
} else {
  stop("RUN_MODE는 'audit' 또는 'project'여야 합니다.")
}

# ----------------------------------------------------------------------------------------
# 4. 산도 그래프 재작성
# ----------------------------------------------------------------------------------------
logmsg("=== 4. 그래프 재작성 (래스터: %s) ===", raster_dir_use)

pts_sites <- vect(st_as_sf(regions, coords = c("lon", "lat"), crs = 4326))

read_series <- function(dir) {
  nat <- list(); site <- list()
  for (scen in SCENARIOS) {
    for (yr in YEARS) {
      f <- find_tif(dir, scen, yr)
      if (is.na(f)) next
      r <- rast(f)
      nat[[length(nat) + 1]] <- data.frame(
        Year = yr, Scenario = scen,
        mean_Acidity = as.numeric(global(r, "mean", na.rm = TRUE)[1, 1]),
        sd_Acidity   = as.numeric(global(r, "sd",   na.rm = TRUE)[1, 1]))
      ev <- terra::extract(r, pts_sites)
      site[[length(site) + 1]] <- data.frame(
        Region = regions$Region, Year = yr, Scenario = scen, Predicted_Acidity = ev[, 2])
    }
  }
  list(national = bind_rows(nat), site = bind_rows(site))
}

ser <- read_series(raster_dir_use)
national_predictions <- ser$national
future_predictions   <- ser$site
write.csv(national_predictions, file.path(FIG_DIR, "national_predictions_acidity.csv"), row.names = FALSE)
write.csv(future_predictions,   file.path(FIG_DIR, "future_predictions_acidity.csv"),   row.names = FALSE)

add_period <- function(df) {
  df %>% mutate(Period = case_when(Year <= 2040 ~ "2021-2040", Year <= 2060 ~ "2041-2060",
                                   Year <= 2080 ~ "2061-2080", TRUE ~ "2081-2100"),
                Period = factor(Period, levels = PERIODS$PName))
}
national_predictions <- add_period(national_predictions)
future_predictions   <- add_period(future_predictions)

# (1) Fig. 2c: 국가 평균 궤적 (원 plot_1과 동일한 양식, 띠 = 격자 간 +/- 1 SD)
p1 <- ggplot(national_predictions, aes(x = Year, y = mean_Acidity, color = Scenario, fill = Scenario)) +
  geom_ribbon(aes(ymin = mean_Acidity - sd_Acidity, ymax = mean_Acidity + sd_Acidity), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1) +
  theme_bw() +
  theme(legend.position = "none") +
  labs(title = NULL, x = "Year", y = "Estimated national average titratable acidity (%)")
ggsave(file.path(FIG_DIR, "fig2c_acidity_national.png"), p1, width = 5, height = 5, dpi = 300)
ggsave(file.path(FIG_DIR, paste0("plot_1_Scenario_Comparison_", OUT_TAG, ".png")), p1, width = 5, height = 5, dpi = 300)

# (1b) 기존 투영(national_predictions_acidity.csv)과의 비교 (래스터가 바뀐 경우에만)
if (raster_dir_use != RASTER_DIR_IN && file.exists("national_predictions_acidity.csv")) {
  nat_old <- read.csv("national_predictions_acidity.csv") %>% mutate(Version = "Original projection")
  nat_new <- ser$national %>% mutate(Version = paste("Revised projection", OUT_TAG))
  cmp_df  <- bind_rows(nat_old, nat_new) %>%
    mutate(Version = factor(Version, levels = c("Original projection", paste("Revised projection", OUT_TAG))))
  p1b <- ggplot(cmp_df, aes(x = Year, y = mean_Acidity, color = Scenario, linetype = Version)) +
    geom_line(linewidth = 0.8) +
    scale_linetype_manual(values = c("dashed", "solid")) +
    theme_bw() +
    theme(legend.position = "bottom", legend.box = "vertical",
          legend.title = element_text(size = 9), legend.text = element_text(size = 8)) +
    labs(x = "Year", y = "Estimated national average titratable acidity (%)")
  ggsave(file.path(FIG_DIR, "diag_national_original_vs_revised.png"), p1b, width = 6, height = 6, dpi = 300)
  diff_tab <- inner_join(nat_old %>% select(Year, Scenario, old = mean_Acidity),
                         nat_new %>% select(Year, Scenario, new = mean_Acidity), by = c("Year", "Scenario")) %>%
    mutate(diff = new - old)
  write.csv(diff_tab, file.path(FIG_DIR, "diag_national_original_vs_revised.csv"), row.names = FALSE)
}

# (2) 지역별 궤적 (원 plot_2)
p2 <- ggplot(future_predictions, aes(x = Year, y = Predicted_Acidity, color = Scenario, fill = Scenario)) +
  geom_smooth(method = "loess", alpha = 0.2, formula = y ~ x) +
  facet_wrap(~ Region) +
  theme_bw() +
  theme(legend.position = c(0.82, 0.15),
        legend.title = element_text(size = 9), legend.text = element_text(size = 8),
        panel.spacing.x = unit(0.3, "cm"), axis.text.x = element_text(size = 7)) +
  scale_x_continuous(breaks = seq(2020, 2100, by = 20)) +
  labs(title = NULL, x = "Year", y = "Estimated average titratable acidity (%)")
ggsave(file.path(FIG_DIR, paste0("plot_2_Region_Specific_", OUT_TAG, ".png")), p2, width = 5, height = 5, dpi = 300)

# (3) 지점별 기간 막대그래프 (원 plot_3)
period_summary <- future_predictions %>%
  group_by(Region, Period, Scenario) %>%
  summarize(mean_Acidity = mean(Predicted_Acidity, na.rm = TRUE),
            sd_Acidity   = sd(Predicted_Acidity, na.rm = TRUE), .groups = "drop")
write.csv(period_summary, file.path(FIG_DIR, "site_period_summary_acidity.csv"), row.names = FALSE)

p3 <- ggplot(period_summary, aes(x = Period, y = mean_Acidity, fill = Scenario)) +
  geom_bar(stat = "identity", position = "dodge") +
  geom_errorbar(aes(ymin = mean_Acidity - sd_Acidity, ymax = mean_Acidity + sd_Acidity),
                position = position_dodge(0.9), width = 0.25) +
  facet_wrap(~ Region) +
  theme_bw() +
  theme(axis.text.x = element_text(size = 6), legend.position = "none") +
  labs(title = NULL, x = "Period", y = "Estimated average titratable acidity (%)")
ggsave(file.path(FIG_DIR, paste0("plot_3_Period_Barplot_", OUT_TAG, ".png")), p3, width = 6, height = 5, dpi = 300)

# (3b) Fig. 3c 입력: 지점별 2081-2100 (SSP585) 평균과 관측 2018-2025 기준선
obs_site <- model_data %>% group_by(Region) %>%
  summarize(obs_mean_all = mean(Acidity, na.rm = TRUE), n_obs_all = n(), .groups = "drop") %>%
  left_join(model_data_clean %>% group_by(Region = as.character(Region)) %>%
              summarize(obs_mean_clean = mean(Acidity, na.rm = TRUE), n_obs_clean = n(), .groups = "drop"),
            by = "Region")
fig3c_input <- period_summary %>%
  filter(Scenario == "SSP585", Period %in% c("2021-2040", "2081-2100")) %>%
  select(Region, Period, mean_Acidity) %>%
  pivot_wider(names_from = Period, values_from = mean_Acidity,
              names_prefix = "proj_SSP585_") %>%
  left_join(obs_site, by = "Region") %>%
  mutate(change_vs_obs_all   = `proj_SSP585_2081-2100` - obs_mean_all,
         change_vs_proj_2021 = `proj_SSP585_2081-2100` - `proj_SSP585_2021-2040`)
write.csv(fig3c_input, file.path(FIG_DIR, "fig3c_input_site_acidity.csv"), row.names = FALSE)

# (4) 지도: SSP585 기간 평균 (원 plot_4) + Fig. 6b 변화 지도
korea_map <- NULL
tryCatch({
  shp <- list.files(MAP_DIR, pattern = "\\.shp$", full.names = TRUE)
  if (length(shp) > 0) {
    tmp_map <- st_read(shp[1], quiet = TRUE)
    if (is.na(st_crs(tmp_map))) {
      st_crs(tmp_map) <- if (st_bbox(tmp_map)["xmax"] < 200) 4326 else 5179
    }
    korea_map <- tmp_map
  }
}, error = function(e) cat("  [안내] Shapefile 로드 실패, 마스크 없이 진행:", conditionMessage(e), "\n"))

period_mean_raster <- function(dir, scen, start, end) {
  files <- na.omit(vapply(start:end, function(y) find_tif(dir, scen, y), character(1)))
  if (length(files) == 0) return(NULL)
  mean(rast(as.character(files)), na.rm = TRUE)
}
to_lonlat <- function(r) if (terra::is.lonlat(r)) r else terra::project(r, "EPSG:4326")
mask_korea <- function(r) {
  if (is.null(korea_map)) return(r)
  tryCatch(mask(r, vect(st_transform(korea_map, crs(r)))), error = function(e) r)
}

r_df_all <- list()
period_rasters <- list()
for (i in seq_len(nrow(PERIODS))) {
  r_mean <- period_mean_raster(raster_dir_use, "SSP585", PERIODS$Start[i], PERIODS$End[i])
  if (is.null(r_mean)) next
  period_rasters[[PERIODS$PName[i]]] <- r_mean
  r_ll <- mask_korea(to_lonlat(r_mean))
  r_df <- as.data.frame(r_ll, xy = TRUE, na.rm = TRUE)
  colnames(r_df)[3] <- "mean_Acidity"
  r_df$Period <- PERIODS$PName[i]
  r_df_all[[i]] <- r_df
}
r_df_all <- bind_rows(r_df_all)

map_theme <- theme_minimal() +
  theme(axis.text = element_blank(), axis.title = element_blank(), panel.grid = element_blank(),
        strip.text = element_text(size = 14, face = "bold", color = "#333333"),
        panel.border = element_rect(color = "#DDDDDD", fill = NA, linewidth = 0.5),
        plot.background = element_rect(fill = "white", color = NA),
        panel.background = element_rect(fill = "white", color = NA),
        strip.background = element_rect(fill = "white", color = NA),
        legend.background = element_rect(fill = "transparent", color = NA),
        legend.key.size = unit(0.5, "cm"),
        legend.title = element_text(size = 8), legend.text = element_text(size = 8))

if (nrow(r_df_all) > 0) {
  r_df_all$Period <- factor(r_df_all$Period, levels = PERIODS$PName)
  p4 <- ggplot() +
    geom_raster(data = r_df_all, aes(x = x, y = y, fill = mean_Acidity))
  if (!is.null(korea_map)) {
    p4 <- p4 + geom_sf(data = st_transform(korea_map, 4326), fill = NA, color = "#555555", linewidth = 0.3) +
      coord_sf(xlim = c(126, 130), ylim = c(34.5, 38.5), crs = 4326)
  } else {
    p4 <- p4 + coord_fixed(xlim = c(126, 130), ylim = c(34.5, 38.5))
  }
  p4 <- p4 +
    geom_point(data = regions, aes(x = lon, y = lat), color = "white", size = 1.5) +
    geom_text(data = regions, aes(x = lon, y = lat, label = Region), vjust = -1.2,
              color = "white", fontface = "bold", size = 2.5) +
    facet_wrap(~ Period, ncol = 2) +
    scale_fill_viridis_c(option = "magma", direction = -1, name = "Estimated\ntitratable\nacidity (%)") +
    map_theme +
    theme(legend.position = c(0.45, 0.92))
  ggsave(file.path(FIG_DIR, paste0("plot_4_Map_Visualization_", OUT_TAG, ".png")), p4, width = 11, height = 11, dpi = 300)
}

# Fig. 6b: 2081-2100 - 2021-2040 변화 지도 (SSP585) + 모든 시나리오의 변화 분위수
delta_stats <- list()
for (scen in SCENARIOS) {
  r_base <- period_mean_raster(raster_dir_use, scen, 2021, 2040)
  r_end  <- period_mean_raster(raster_dir_use, scen, 2081, 2100)
  if (is.null(r_base) || is.null(r_end)) next
  r_delta <- mask_korea(to_lonlat(r_end - r_base))
  vals <- values(r_delta)[, 1]; vals <- vals[!is.na(vals)]
  q <- quantile(vals, c(0.05, 0.25, 0.5, 0.75, 0.95))
  delta_stats[[scen]] <- data.frame(Scenario = scen, n_cells = length(vals),
                                    mean = mean(vals), q05 = q[[1]], q25 = q[[2]], q50 = q[[3]],
                                    q75 = q[[4]], q95 = q[[5]], min = min(vals), max = max(vals))
  if (scen == "SSP585") {
    writeRaster(r_delta, file.path(FIG_DIR, "acidity_change_2081_2100_minus_2021_2040_SSP585.tif"), overwrite = TRUE)
    d_df <- as.data.frame(r_delta, xy = TRUE, na.rm = TRUE)
    colnames(d_df)[3] <- "delta"
    lim <- max(abs(d_df$delta))
    p6b <- ggplot() +
      geom_raster(data = d_df, aes(x = x, y = y, fill = delta))
    if (!is.null(korea_map)) {
      p6b <- p6b + geom_sf(data = st_transform(korea_map, 4326), fill = NA, color = "#555555", linewidth = 0.3) +
        coord_sf(xlim = c(126, 130), ylim = c(34.5, 38.5), crs = 4326)
    } else {
      p6b <- p6b + coord_fixed(xlim = c(126, 130), ylim = c(34.5, 38.5))
    }
    p6b <- p6b +
      geom_point(data = regions, aes(x = lon, y = lat), color = "black", size = 1.5) +
      scale_fill_distiller(palette = "RdBu", direction = 1, limits = c(-lim, lim),
                           name = "Change in\ntitratable\nacidity\n(% malic acid)") +
      map_theme +
      theme(legend.position = "right")
    ggsave(file.path(FIG_DIR, "fig6b_acidity_change_SSP585.png"), p6b, width = 6, height = 6, dpi = 300)
  }
}
delta_stats <- bind_rows(delta_stats)
write.csv(delta_stats, file.path(FIG_DIR, "acidity_change_map_quantiles.csv"), row.names = FALSE)

# ----------------------------------------------------------------------------------------
# 5. 원고용 요약 수치
# ----------------------------------------------------------------------------------------
logmsg("=== 5. 원고용 요약 수치 ===")

period_nat <- national_predictions %>%
  group_by(Scenario, Period) %>%
  summarize(mean_Acidity = mean(mean_Acidity, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = Period, values_from = mean_Acidity)

summary_tab <- national_predictions %>%
  group_by(Scenario) %>%
  summarize(mean_2021_2025 = mean(mean_Acidity[Year <= 2025]),
            mean_2096_2100 = mean(mean_Acidity[Year >= 2096]),
            min_value      = min(mean_Acidity),
            year_of_min    = Year[which.min(mean_Acidity)],
            mean_sd_across_cells = mean(sd_Acidity), .groups = "drop") %>%
  left_join(period_nat, by = "Scenario") %>%
  mutate(pct_change_2081_2100_vs_2021_2040 = 100 * (`2081-2100` / `2021-2040` - 1),
         abs_change_2081_2100_vs_2021_2040 = `2081-2100` - `2021-2040`,
         Scenario_label = SCEN_LABELS[Scenario])

cat("\n[국가 평균 요약]\n")
print(as.data.frame(summary_tab), digits = 4)
write.csv(summary_tab, file.path(FIG_DIR, "acidity_summary_for_manuscript.csv"), row.names = FALSE)

cat("\n[변화 지도 분위수: 2081-2100 - 2021-2040]\n")
print(delta_stats, digits = 4)

cat("\n[모델 변형 비교]\n")
print(cmp, digits = 4)

writeLines(c(log_lines, "", "model variants:", capture.output(print(cmp, digits = 4)),
             "", "year term (st_year):", capture.output(print(yt_show, digits = 4, row.names = FALSE)),
             "", "national summary:", capture.output(print(as.data.frame(summary_tab), digits = 4)),
             "", "change map quantiles:", capture.output(print(delta_stats, digits = 4))),
           file.path(FIG_DIR, "acidity_reanalysis_log.txt"))

logmsg("완료. 출력 폴더: %s", FIG_DIR)
