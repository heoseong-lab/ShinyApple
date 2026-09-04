# =====================================================================
# 02_projection_uncertainty.R — 심사 Major 2: 모수 불확실성 전파
# ---------------------------------------------------------------------
# 적합된 GAMM 의 계수 공분산(가능하면 평활모수 불확실성을 포함한
# unconditional 공분산)에서 B회 사후 시뮬레이션을 뽑아,
#   (1) 전국 평균 궤적(표본 연도)의 95% 신뢰구간
#   (2) 기간평균 변화(2081-2100 - 2021-2040)의 신뢰구간
#   (3) CIRG 면적 비율(<1.0, >=1.6)의 신뢰구간
# 을 계산한다. 수확 = 만개 + GDL 로 결합하여 수확 구간도 산출한다.
# 선행: 00 엔진의 캐시. 소요: 캐시가 있으면 형질당 수 분.
# 주: 여기의 면적 비율은 기후 원격자(0.01도) 기준이므로 본문 EPSG:5179
#     수치와 점추정이 약간 다를 수 있다. 목적은 '구간의 폭'이며,
#     본문 점추정에 상대구간으로 병기하는 것을 권장한다.
# =====================================================================
source("D:/Climate_change_20260824/Review_response_20260825/00_covariate_engine_review.R")
suppressMessages({ library(mgcv); library(MASS); library(readr); library(dplyr) })

B <- 200; set.seed(42)
UNC_SCENARIOS <- c("SSP126", "SSP585")     # 필요시 4개로 확장
# [패치 2026-08-25 v2] 기간당 표본 연도 2개(2025,2035 / 2085,2095)로는 연차 변동이
# 기간평균에 그대로 남는다(CIRG 에서 발표 기간평균과의 괴리가 이것 때문임이 확인됨).
# 기간당 5개 연도로 확장한다. 아래 연도의 캐시를 먼저 만들 것:
#   build_cache(c("SSP126","SSP585"), c(2021, 2030, 2040, 2081, 2090, 2100))
UNC_YEARS <- sort(unique(c(SAMPLE_YEARS, 2021, 2030, 2040, 2081, 2090, 2100)))
BASE_YRS <- UNC_YEARS[UNC_YEARS <= 2040]
END_YRS  <- UNC_YEARS[UNC_YEARS >= 2081]

TRAITS <- list(   # 01 과 동일 레지스트리 (log 플래그 추가)
  CIRG     = list(folder="04_CIRG",     rds="best_cirg_model_gamm.rds",      log=FALSE),
  SSC      = list(folder="05_SSC",      rds="best_sugar_model_gamm.rds",     log=FALSE),
  Acidity  = list(folder="06_Acidity",  rds="best_acidity_model_gamm.rds",   log=FALSE),
  Firmness = list(folder="07_Firmness", rds="best_firmness_model_gamm.rds",  log=FALSE),
  LD       = list(folder="08_LD_ratio", rds="best_ld_ratio_model_gamm.rds",  log=FALSE),
  GDL      = list(folder="02_GDL",      rds="best_log_gdl_model_gamm_v4.rds", log=TRUE)
)

## ---- 공용 헬퍼 -------------------------------------------------------
load_gam <- function(tr) {
  m <- readRDS(file.path(BASE, tr$folder, tr$rds))
  if (is.list(m) && !is.null(m$gam)) m <- m$gam
  m
}
draw_betas <- function(mod, B) {
  V <- tryCatch(vcov(mod, unconditional = TRUE), error = function(e) vcov(mod))
  MASS::mvrnorm(B, coef(mod), V)
}
re_cols <- function(mod, labels = c("s(Region)")) {
  unlist(lapply(mod$smooth, function(s)
    if (s$label %in% labels) s$first.para:s$last.para else NULL))
}
# 캐시 df -> 해당 모형용 newdata (없는 항은 투영 규칙대로 상수 대입)
make_nd <- function(mod, cv, yr, cal_df = NULL) {
  nd <- cv
  need <- setdiff(unique(unlist(lapply(mod$smooth, function(s) s$term))),
                  c("lon", "lat", "Region"))
  for (tm in need) {
    if (tm %in% names(nd)) next
    al <- resolve_term(tm, names(nd))
    if (!is.na(al)) { nd[[tm]] <- nd[[al]]; next }
    if (tm == "heavy_rain_days") { nd[[tm]] <- 0; next }
    if (tm == "Year")            { nd[[tm]] <- yr; next }
    if (tm == "DAFB" && !is.null(cal_df) && "DAFB" %in% names(cal_df)) {
      nd[[tm]] <- mean(cal_df$DAFB, na.rm = TRUE); next }
    stop("newdata 에 없는 항: ", tm)
  }
  lev <- levels(mod$model$Region)
  nd$Region <- factor(lev[1], levels = lev)
  nd
}
# 셀 x B 예측행렬 (지역 RE 열은 0 처리 = 투영과 동일)
pred_draws <- function(mod, nd, betas, log_back = FALSE) {
  Xp <- predict(mod, newdata = nd, type = "lpmatrix")
  rc <- re_cols(mod); if (length(rc)) Xp[, rc] <- 0
  P <- Xp %*% t(betas)
  if (log_back) P <- exp(P)
  P
}
qs <- function(x) quantile(x, c(.025, .5, .975), na.rm = TRUE)

## ---- 만개 모형: 보정 자료로 재적합 (RDS 없음) ------------------------
bloom_fit <- local({
  ap <- read.csv(file.path(BASE, "00_Common", "apple_fruit_quality.csv"), check.names = FALSE)
  names(ap) <- make.names(names(ap))
  ap <- ap |> mutate(Full.bloom = as.Date(Full.bloom),
                     Year = as.integer(format(Full.bloom, "%Y")),
                     Bloom_DOY = as.integer(format(Full.bloom, "%j"))) |>
    filter(!is.na(Bloom_DOY))
  w <- read.csv(file.path(BASE, "00_Common", "weather_data_all_v4.csv")) |>
    mutate(date = as.Date(date), Year = as.integer(format(date, "%Y")),
           DOY = as.integer(format(date, "%j")))
  pre <- w |> filter(DOY %in% PRE_DOY) |> group_by(Region, Year) |>
    summarise(pre_avg_temp = mean(avg_temp, na.rm = TRUE),
              pre_max_temp = mean(max_temp, na.rm = TRUE),
              pre_min_temp = mean(min_temp, na.rm = TRUE),
              pre_gdd = sum(pmax((max_temp + min_temp)/2 - T_BASE_BLOOM, 0), na.rm = TRUE),
              pre_solar = mean(solar_radiation, na.rm = TRUE), .groups = "drop")
  regions <- data.frame(
    Region = c("Gunwi","Cheongsong","Yeongju","Jangsu","Geochang","Chungju","Pocheon","Hwaseong"),
    lon = c(128.57,129.16,128.62,127.52,127.91,127.99,127.20,126.82),
    lat = c(36.24,36.43,36.81,35.65,35.67,36.97,38.11,37.20),
    elevation = c(80.7,635.5,135.5,418.7,220.4,147.6,216.8,45.7))
  md <- ap |> dplyr::select(Region, Year, Bloom_DOY) |>
    inner_join(pre, by = c("Region","Year")) |> left_join(regions, by = "Region") |>
    na.omit()
  vars <- c("pre_avg_temp","pre_max_temp","pre_min_temp","pre_gdd","pre_solar","elevation")
  sc <- lapply(md[vars], function(v) c(mu = mean(v), sd = sd(v)))
  for (v in vars) md[[v]] <- (md[[v]] - sc[[v]]["mu"]) / sc[[v]]["sd"]
  md$Region <- factor(md$Region)
  f <- as.formula(paste0("Bloom_DOY ~ ",
        paste0("s(", vars, ", k = 4)", collapse = " + "),
        " + s(lon, lat, k = 8) + s(Region, bs = 're')"))
  list(mod = gam(f, data = md, method = "REML", select = TRUE), scale = sc, vars = vars)
})

## ---- 본 계산 ---------------------------------------------------------
betas <- lapply(TRAITS, function(tr) draw_betas(load_gam(tr), B))
mods  <- lapply(TRAITS, load_gam)
bl_betas <- draw_betas(bloom_fit$mod, B)

traj <- list(); area <- list()
nat_store <- list()   # trait -> scenario -> year -> B 국가평균

for (scn in UNC_SCENARIOS) for (yr in UNC_YEARS) {
  cf <- cache_file(scn, yr); if (!file.exists(cf)) next
  cv <- readRDS(cf); cat(scn, yr, ": 셀", nrow(cv), "\n")

  for (tn in names(TRAITS)) {
    mod <- mods[[tn]]
    nd  <- make_nd(mod, cv, yr)
    P   <- pred_draws(mod, nd, betas[[tn]], log_back = TRAITS[[tn]]$log)
    nat <- colMeans(P, na.rm = TRUE)
    nat_store[[tn]][[scn]][[as.character(yr)]] <- nat
    traj[[length(traj)+1]] <- data.frame(trait = tn, scenario = scn, year = yr,
      t(qs(nat)) |> `colnames<-`(c("q025","q50","q975")))
    if (tn == "CIRG") {
      area[[length(area)+1]] <- data.frame(scenario = scn, year = yr,
        below1_q025 = qs(colMeans(P < 1.0, na.rm = TRUE))[1] * 100,
        below1_q50  = qs(colMeans(P < 1.0, na.rm = TRUE))[2] * 100,
        below1_q975 = qs(colMeans(P < 1.0, na.rm = TRUE))[3] * 100,
        ge16_q025 = qs(colMeans(P >= 1.6, na.rm = TRUE))[1] * 100,
        ge16_q50  = qs(colMeans(P >= 1.6, na.rm = TRUE))[2] * 100,
        ge16_q975 = qs(colMeans(P >= 1.6, na.rm = TRUE))[3] * 100)
    }
    rm(P); gc(verbose = FALSE)
  }
  # 만개 (표준화 적용) 및 수확 = 만개 + GDL
  ndb <- cv
  for (v in bloom_fit$vars) {
    src <- if (v == "elevation") cv[["elevation"]] else cv[[v]]
    ndb[[v]] <- (src - bloom_fit$scale[[v]]["mu"]) / bloom_fit$scale[[v]]["sd"]
  }
  lev <- levels(bloom_fit$mod$model$Region)
  ndb$Region <- factor(lev[1], levels = lev)
  Pb <- pred_draws(bloom_fit$mod, ndb, bl_betas)
  natb <- colMeans(Pb, na.rm = TRUE); rm(Pb); gc(verbose = FALSE)
  nat_store[["Bloom"]][[scn]][[as.character(yr)]] <- natb
  traj[[length(traj)+1]] <- data.frame(trait = "Bloom", scenario = scn, year = yr,
      t(qs(natb)) |> `colnames<-`(c("q025","q50","q975")))
  nath <- natb + nat_store[["GDL"]][[scn]][[as.character(yr)]]
  nat_store[["Harvest"]][[scn]][[as.character(yr)]] <- nath
  traj[[length(traj)+1]] <- data.frame(trait = "Harvest", scenario = scn, year = yr,
      t(qs(nath)) |> `colnames<-`(c("q025","q50","q975")))
}

## ---- 기간평균 변화의 신뢰구간 (draw 정합 유지) -----------------------
chg <- list()
for (tn in names(nat_store)) for (scn in names(nat_store[[tn]])) {
  g <- nat_store[[tn]][[scn]]
  bys <- intersect(as.character(BASE_YRS), names(g))
  eys <- intersect(as.character(END_YRS),  names(g))
  if (!length(bys) || !length(eys)) next
  base_b <- rowMeans(sapply(g[bys], identity))
  end_b  <- rowMeans(sapply(g[eys], identity))
  d <- end_b - base_b; p <- 100 * (end_b / base_b - 1)
  chg[[length(chg)+1]] <- data.frame(trait = tn, scenario = scn,
    base_mean = mean(base_b), end_mean = mean(end_b),
    change_q025 = qs(d)[1], change_q50 = qs(d)[2], change_q975 = qs(d)[3],
    pct_q025 = qs(p)[1], pct_q50 = qs(p)[2], pct_q975 = qs(p)[3])
}

write_csv(bind_rows(traj), file.path(OUTDIR, "unc_trajectory_CI.csv"))
write_csv(bind_rows(area), file.path(OUTDIR, "unc_cirg_area_CI.csv"))
write_csv(bind_rows(chg),  file.path(OUTDIR, "unc_period_change_CI.csv"))
cat("\n=== 기간평균 변화 95% CI ===\n"); print(bind_rows(chg), digits = 3)
cat("\n저장 완료:", OUTDIR, "\n")
