# =====================================================================
# 01_extrapolation_coverage.R — 심사 Major 1: 외삽 커버리지 정량화
# ---------------------------------------------------------------------
# 각 형질의 최종 모형이 사용하는 공변량마다, 투영 격자(표본 연도)에서
# 보정 자료(2018-2025 관측)의 [최소, 최대] 범위를 벗어나는 육지 셀의
# 비율을 계산한다. 결과는 보충 표(형질 x 공변량 x 시나리오 x 기간)와
# 형질별 요약이 된다.
# 선행: source("00_covariate_engine_review.R") 후 build_cache() 완료.
# 소요: 캐시가 있으면 수 분.
# =====================================================================
source("D:/Climate_change_20260824/Review_response_20260825/00_covariate_engine_review.R")
suppressMessages({ library(mgcv); library(readr) })

## ---- 형질 레지스트리 -------------------------------------------------
TRAITS <- list(
  CIRG     = list(folder="04_CIRG",      csv="apple_quality_with_weather_available.csv",
                  rds="best_cirg_model_gamm.rds",      resp="CIRG"),
  SSC      = list(folder="05_SSC",       csv="apple_sugar_with_weather_available.csv",
                  rds="best_sugar_model_gamm.rds",     resp="Sugar.content"),
  Acidity  = list(folder="06_Acidity",   csv="apple_acidity_with_weather.csv",
                  rds="best_acidity_model_gamm.rds",   resp="Acidity"),
  Firmness = list(folder="07_Firmness",  csv="apple_firmness_with_weather.csv",
                  rds="best_firmness_model_gamm.rds",  resp="Firmness"),
  LD       = list(folder="08_LD_ratio",  csv="apple_ld_ratio_with_weather.csv",
                  rds="best_ld_ratio_model_gamm.rds",  resp="LD.ratio"),
  GDL      = list(folder="02_GDL",       csv="apple_gdl_with_weather_v4.csv",
                  rds="best_log_gdl_model_gamm_v4.rds", resp="log_GDL")
)
# 만개 모형(RDS 없음): 강제창 공변량 목록을 직접 지정
BLOOM_TERMS <- c("pre_avg_temp","pre_max_temp","pre_min_temp","pre_gdd",
                 "pre_solar","elevation")

clean_by_cooks <- function(d, response, predictor = "avg_temp") {
  fit <- lm(as.formula(paste(response, "~", predictor)), data = d)
  out <- which(cooks.distance(fit) > 4 / nrow(d))
  if (length(out)) d <- d[-out, , drop = FALSE]
  d
}

# 모형에서 1차원 평활항 이름 추출 (s(lon,lat), s(Region), s(Year) 제외)
model_terms <- function(mod) {
  tt <- lapply(mod$smooth, function(s) s$term)
  tt <- tt[vapply(tt, length, 1L) == 1L]
  setdiff(unlist(tt), c("Region", "Year"))
}

PERIOD <- function(yr) ifelse(yr <= 2040, "2021-2040",
                       ifelse(yr <= 2060, "2041-2060",
                       ifelse(yr <= 2080, "2061-2080", "2081-2100")))

rows <- list()
for (tn in names(TRAITS)) {
  tr <- TRAITS[[tn]]
  d  <- read.csv(file.path(BASE, tr$folder, tr$csv), check.names = TRUE)
  d  <- clean_by_cooks(d, make.names(tr$resp))
  mod   <- readRDS(file.path(BASE, tr$folder, tr$rds))
  if (is.list(mod) && !is.null(mod$gam)) mod <- mod$gam
  terms <- model_terms(mod)
  cat(sprintf("%-8s 공변량 %d개: %s\n", tn, length(terms), paste(terms, collapse=", ")))

  for (tm in terms) {
    if (tm %in% c("heavy_rain_days", "DAFB")) next        # 투영에서 상수 처리
    cal_col <- if (tm %in% names(d)) tm else if (tm %in% names(ALIASES) &&
                 ALIASES[[tm]] %in% names(d)) ALIASES[[tm]] else NA
    if (is.na(cal_col)) { warning(tn, ": 보정자료에 없는 항 ", tm); next }
    lo <- min(d[[cal_col]], na.rm = TRUE); hi <- max(d[[cal_col]], na.rm = TRUE)
    q  <- quantile(d[[cal_col]], c(.01, .99), na.rm = TRUE)

    for (scn in SCENARIOS) for (yr in SAMPLE_YEARS) {
      cf <- cache_file(scn, yr); if (!file.exists(cf)) next
      cv <- readRDS(cf)
      col <- resolve_term(tm, names(cv))
      if (is.na(col)) { warning("캐시에 없는 항: ", tm); next }
      v <- cv[[col]]
      rows[[length(rows)+1]] <- data.frame(
        trait = tn, term = tm, scenario = scn, year = yr, period = PERIOD(yr),
        cal_min = lo, cal_max = hi,
        pct_below = 100 * mean(v < lo, na.rm = TRUE),
        pct_above = 100 * mean(v > hi, na.rm = TRUE),
        pct_outside = 100 * mean(v < lo | v > hi, na.rm = TRUE),
        pct_outside_p01p99 = 100 * mean(v < q[1] | v > q[2], na.rm = TRUE))
    }
  }
}

# 만개 모형 + 고도(전 모형 공통, 정적)
bl <- local({
  ap <- read.csv(file.path(BASE, "00_Common", "apple_fruit_quality.csv"), check.names = TRUE)
  # 만개 강제창 공변량의 보정 범위는 관측 기상에서 계산해야 하므로,
  # 여기서는 02 스크립트의 bloom_calibration() 결과를 재사용한다.
  NULL
})
# [패치 2026-08-25] 정적층 전체(바다 포함)가 아니라 캐시의 '육지 셀'만 사용
.cv1 <- list.files(CACHE_DIR, pattern = "^cov_.*\\.rds$", full.names = TRUE)
st <- if (length(.cv1)) readRDS(.cv1[1]) else readRDS(static_path)
site_elev <- c(80.7, 635.5, 135.5, 418.7, 220.4, 147.6, 216.8, 45.7)
rows[[length(rows)+1]] <- data.frame(
  trait = "ALL", term = "elevation", scenario = "static", year = NA,
  period = "static", cal_min = min(site_elev), cal_max = max(site_elev),
  pct_below = 100 * mean(st$elevation < min(site_elev), na.rm = TRUE),
  pct_above = 100 * mean(st$elevation > max(site_elev), na.rm = TRUE),
  pct_outside = 100 * mean(st$elevation < min(site_elev) |
                           st$elevation > max(site_elev), na.rm = TRUE),
  pct_outside_p01p99 = NA)

cov <- bind_rows(rows)
long_f <- file.path(OUTDIR, "cov_coverage_by_covariate.csv")
write_csv(cov, long_f)

summ <- cov |>
  filter(trait != "ALL") |>
  group_by(trait, term, scenario, period) |>
  summarise(pct_outside = mean(pct_outside), .groups = "drop") |>
  group_by(trait, scenario, period) |>
  summarise(worst_term = term[which.max(pct_outside)],
            worst_pct  = max(pct_outside),
            n_terms_gt50 = sum(pct_outside > 50),
            median_pct = median(pct_outside), .groups = "drop")
write_csv(summ, file.path(OUTDIR, "cov_coverage_summary.csv"))

cat("\n=== 요약 (기간별 최악 공변량) ===\n"); print(as.data.frame(summ), digits = 3)
cat("\n저장:", long_f, "\n")

