# =====================================================================
# 00_covariate_engine_review.R — 리뷰 대응 공용 엔진 (Major 1, 2)
# ---------------------------------------------------------------------
# 역할: 표본 연도(scenario x year)에 대해, 최종 모형들이 사용하는 모든
#       기후 공변량을 '투영과 동일한 고정 달력창' 규칙으로 격자 계산하여
#       cov_cache/ 에 저장한다. 01(외삽 커버리지)과 02(불확실성)가 재사용.
# 실행: source() 하면 SAMPLE_YEARS x SCENARIOS 캐시를 만든다(1회, 약 1시간).
#       이미 있는 캐시는 건너뛰므로 중단 후 재실행해도 된다.
# 주의: NetCDF 파일 탐색 규칙이 다르면 find_nc() 한 함수만 고치면 된다.
#       월강수 -> 계절합 월 매핑(GROW_MONTHS)은 main_analysis_spatiotemporal.R
#       6절과 동일한지 반드시 대조할 것.
# =====================================================================
suppressMessages({ library(terra); library(dplyr) })

## ---- 0. 설정 ---------------------------------------------------------
BASE      <- "D:/Climate_change_20260824"
NC_BASE   <- "D:"                                   # D:/SSP1-26 등
OUTDIR    <- file.path(BASE, "Review_response_20260825")
CACHE_DIR <- file.path(OUTDIR, "cov_cache")
dir.create(CACHE_DIR, showWarnings = FALSE, recursive = TRUE)

SCENARIOS <- c("SSP126", "SSP245", "SSP370", "SSP585")
SSP_DIRS  <- c(SSP126 = "SSP1-26", SSP245 = "SSP2-45",
               SSP370 = "SSP3-70", SSP585 = "SSP5-85")
SAMPLE_YEARS <- seq(2025, 2095, by = 10)   # 각 20년 기간의 중간 연도 2개씩

# [패치 2026-08-25] 창 앵커를 원 투영 파이프라인과 동일하게 '관측 물후 평균'에서 유도.
#   main_analysis_spatiotemporal.R: nat_fb = round(mean(bloom DOY)),
#   nat_rp = round(mean(ripening DOY)), 착색창 = (nat_rp-40):nat_rp,
#   월강수 = (floor(nat_fb/30.5)+1):(floor(nat_rp/30.5)+1) 월의 합.
.ap <- read.csv(file.path(BASE, "00_Common", "apple_fruit_quality.csv"), check.names = FALSE)
names(.ap) <- make.names(names(.ap))
NAT_FB <- round(mean(as.integer(format(as.Date(.ap$Full.bloom),    "%j")), na.rm = TRUE))
NAT_RP <- round(mean(as.integer(format(as.Date(.ap$Ripening.date), "%j")), na.rm = TRUE))
GROW_DOY  <- NAT_FB:NAT_RP            # 생육기
COL_DOY   <- (NAT_RP - 40):NAT_RP     # 착색기: 성숙 전 최종 40일
EARLY_DOY <- (NAT_FB + 1):(NAT_FB + 60)  # 초기 발달: 만개 후 첫 60일
LATE_DOY  <- (NAT_RP - 60):NAT_RP     # 성숙 후기: 최종 60일
GDL60_DOY <- NAT_FB:(NAT_FB + 60)     # GDL v4 만개 후 고정창 (06 스크립트와 동일)
PRE_DOY   <- 32:100                   # 만개 모형 강제창 (2/1 ~ 4/10)
CHILL_DOY <- 1:(NAT_FB - 1)           # chill units (1/1 ~ 만개 전일)
GROW_MONTHS <- (floor(NAT_FB / 30.5) + 1):(floor(NAT_RP / 30.5) + 1)  # 월강수 -> 생육기 합
message(sprintf("[엔진] 창 앵커: bloom DOY %d, ripening DOY %d, 강수 월 %d-%d",
                NAT_FB, NAT_RP, min(GROW_MONTHS), max(GROW_MONTHS)))

T_BASE_GDD   <- 10     # 생육기/만개후 GDD 기준
T_BASE_BLOOM <- 5      # 만개 강제창 GDD 기준
CHILL_BASE   <- 7.2

DEM_PATH <- file.path(BASE, "00_Common", "Korea90m_GRS80.img")

## ---- 1. NetCDF 탐색/적재 --------------------------------------------
# 기존 06_gdl_v4_project_only.R 과 동일 규칙: 시나리오 폴더 재귀 탐색,
# 연도별 파일(...._YYYY.nc)을 우선 찾고, 없으면 기간 파일(YYYY_YYYY)에서 부분 추출.
find_nc <- function(scn, var, yr) {
  ssp_dir <- file.path(NC_BASE, SSP_DIRS[[scn]])
  fs <- list.files(ssp_dir, pattern = paste0("_", var, "_gridraw_"),
                   recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  fs <- fs[grepl("\\.nc$", fs, ignore.case = TRUE)]
  if (!length(fs)) stop("NetCDF 없음: ", var, " (", ssp_dir, ")")
  y1 <- suppressWarnings(as.integer(sub(".*_(\\d{4})\\.nc$", "\\1", basename(fs))))
  hit <- which(!is.na(y1) & y1 == yr)
  if (length(hit)) return(list(file = fs[hit[1]], mode = "yearly"))
  rng <- regmatches(basename(fs), regexpr("\\d{4}_\\d{4}", basename(fs)))
  ok <- which(vapply(rng, function(r) {
    p <- as.integer(strsplit(r, "_")[[1]]); length(p) == 2 && yr >= p[1] && yr <= p[2]
  }, logical(1)))
  if (!length(ok)) stop("연도 ", yr, " 파일 없음: ", var, " (", ssp_dir, ")")
  list(file = fs[ok[1]], mode = "range")
}

# 해당 연도의 일별 스택 (365/366층). 기간 파일이면 time() 으로 부분 추출.
read_daily <- function(scn, var, yr) {
  f <- find_nc(scn, var, yr); r <- rast(f$file)
  if (f$mode == "yearly") return(r)
  tt <- terra::time(r)
  if (is.null(tt) || all(is.na(tt))) stop("time 메타데이터 없음: ", f$file,
    " — 기간 파일은 층 인덱스 규칙을 확인해 read_daily() 를 조정할 것.")
  r[[which(format(as.Date(tt), "%Y") == as.character(yr))]]
}

read_monthly_precip <- function(scn, yr, months) {
  f <- find_nc(scn, "RN", yr); r <- rast(f$file)
  tt <- terra::time(r)
  if (!is.null(tt) && !all(is.na(tt))) {
    idx <- which(format(as.Date(tt), "%Y") == as.character(yr) &
                 as.integer(format(as.Date(tt), "%m")) %in% months)
  } else {                                  # 2021년 1월부터 월 순서 가정
    idx <- (yr - 2021) * 12 + months
  }
  if (!length(idx) || max(idx) > nlyr(r)) stop("월강수 인덱스 실패: ", yr)
  sum(r[[idx]])
}

## ---- 2. 파생 헬퍼 ----------------------------------------------------
dmean <- function(x) mean(x, na.rm = TRUE)
gdd_of  <- function(ta, base) sum(ifel(ta > base, ta - base, 0))
days_gt <- function(x, thr)   sum(ifel(x > thr, 1, 0))
days_lt <- function(x, thr)   sum(ifel(x < thr, 1, 0))

## ---- 3. 정적층 (고도/경위도) — 1회 계산 후 캐시 -----------------------
static_path <- file.path(CACHE_DIR, "static_layers.rds")
build_static <- function(template) {
  dem <- rast(DEM_PATH)
  elev <- resample(project(dem, crs(template)), template, method = "bilinear")
  xy <- crds(template, df = TRUE, na.rm = FALSE)
  ll <- as.data.frame(project(as.matrix(xy), from = crs(template), to = "EPSG:4326"))
  names(ll) <- c("lon", "lat")
  cbind(ll, elevation = values(elev)[, 1])
}

## ---- 4. 시나리오-연도 공변량 계산 ------------------------------------
compute_year <- function(scn, yr) {
  ta  <- read_daily(scn, "TA",    yr)
  tx  <- read_daily(scn, "TAMAX", yr)
  tn  <- read_daily(scn, "TAMIN", yr)
  si  <- read_daily(scn, "SI",    yr)
  sub <- function(x, doy) x[[doy[doy <= nlyr(x)]]]

  g_ta <- sub(ta, GROW_DOY); g_tx <- sub(tx, GROW_DOY)
  g_tn <- sub(tn, GROW_DOY); g_si <- sub(si, GROW_DOY)
  c_tx <- sub(tx, COL_DOY);  c_tn <- sub(tn, COL_DOY)
  c_ta <- sub(ta, COL_DOY);  c_si <- sub(si, COL_DOY)

  out <- c(
    avg_temp        = dmean(g_ta),  max_temp  = dmean(g_tx),
    min_temp        = dmean(g_tn),  solar_radiation = dmean(g_si),
    temp_range      = dmean(g_tx - g_tn),
    gdd             = gdd_of(g_ta, T_BASE_GDD),
    heat_days_33    = days_gt(g_tx, 33),
    heat_days_30    = days_gt(g_tx, 30),
    col_avg_temp    = dmean(c_ta),  col_min_temp = dmean(c_tn),
    col_temp_range  = dmean(c_tx - c_tn), col_solar = dmean(c_si),
    cool_night_days = days_lt(c_tn, 15),
    col_range_x_solar = dmean((c_tx - c_tn) * c_si),
    early_avg_temp  = dmean(sub(ta, EARLY_DOY)),
    early_min_temp  = dmean(sub(tn, EARLY_DOY)),
    early_temp_range= dmean(sub(tx, EARLY_DOY) - sub(tn, EARLY_DOY)),
    early_solar     = dmean(sub(si, EARLY_DOY)),
    late_avg_temp   = dmean(sub(ta, LATE_DOY)),
    late_min_temp   = dmean(sub(tn, LATE_DOY)),
    late_temp_range = dmean(sub(tx, LATE_DOY) - sub(tn, LATE_DOY)),
    late_solar      = dmean(sub(si, LATE_DOY)),
    pre_avg_temp    = dmean(sub(ta, PRE_DOY)),
    pre_max_temp    = dmean(sub(tx, PRE_DOY)),
    pre_min_temp    = dmean(sub(tn, PRE_DOY)),
    pre_solar       = dmean(sub(si, PRE_DOY)),
    pre_gdd         = gdd_of((sub(tx, PRE_DOY) + sub(tn, PRE_DOY)) / 2, T_BASE_BLOOM),
    gdd_post_bloom_60d = gdd_of(sub(ta, GDL60_DOY), T_BASE_GDD),
    chill_units     = sum(ifel(sub(ta, CHILL_DOY) < CHILL_BASE,
                               CHILL_BASE - sub(ta, CHILL_DOY), 0)),
    precipitation_sum = read_monthly_precip(scn, yr, GROW_MONTHS)
  )
  out <- rast(out)

  if (!file.exists(static_path)) saveRDS(build_static(out[[1]]), static_path)
  st <- readRDS(static_path)

  df <- as.data.frame(values(out))
  df <- cbind(st, df)
  df$dtr_growth <- df$temp_range                 # GDL 후보명 별칭
  keep <- is.finite(df$avg_temp) & is.finite(df$elevation)
  df[keep, , drop = FALSE]
}

cache_file <- function(scn, yr) file.path(CACHE_DIR, sprintf("cov_%s_%d.rds", scn, yr))

build_cache <- function(scenarios = SCENARIOS, years = SAMPLE_YEARS) {
  for (scn in scenarios) for (yr in years) {
    cf <- cache_file(scn, yr)
    if (file.exists(cf)) { cat("skip ", cf, "\n"); next }
    cat(sprintf("[%s] %s %d 계산 중 ...\n", format(Sys.time(), "%H:%M:%S"), scn, yr))
    df <- try(compute_year(scn, yr))
    if (inherits(df, "try-error")) { cat("  !! 실패, 건너뜀\n"); next }
    saveRDS(df, cf); cat("  ->", nrow(df), "개 육지 셀 저장\n")
  }
}

## ---- 5. 공용: 모형 용어 -> 캐시 컬럼 별칭 ----------------------------
ALIASES <- c(precipitation = "precipitation_sum", hot_days = "heat_days_33",
             extreme_heat_days = "heat_days_33", solar = "solar_radiation",
             dtr_growth = "temp_range")
resolve_term <- function(term, df_names) {
  if (term %in% df_names) return(term)
  if (term %in% names(ALIASES) && ALIASES[[term]] %in% df_names) return(ALIASES[[term]])
  NA_character_
}

if (sys.nframe() == 0L) build_cache()   # 직접 실행 시 캐시 생성
message("00_covariate_engine_review.R loaded. CACHE_DIR = ", CACHE_DIR)
