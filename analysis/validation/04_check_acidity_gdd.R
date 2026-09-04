# =====================================================================
# 04_check_acidity_gdd.R — 산도 투영 gdd 계산 방식 확정 진단 (1-2분)
# ---------------------------------------------------------------------
# 배경: 06_Acidity\main_analysis_basic.R 의 '투영' 절(554행 부근)은
#         gdd = sum(max(ta_g - 10, 0), na.rm = TRUE)
#       를 쓴다. 보정 절(110행)은 sum(pmax(...)) 로 일별 초과분의 계절 '적산'
#       (관측 범위 1728-2708 °C·d)을 만드는 반면, terra 에서 max(스택, 0) 이
#       층을 하나로 접는다면 투영 gdd 는 '일 최대 초과값'(약 15-25) 하나가
#       되어 보정과 전혀 다른 변수가 모형에 들어간 셈이 된다.
#       (다른 형질 스크립트들은 같은 자리에서 terra::ifel 을 쓴다.)
# 이 스크립트는 (1) terra 의 실제 동작, (2) 실제 연도(SSP585 2095)의 두 방식
# 값, (3) 그 차이가 전국 평균 산도 예측에 주는 영향을 출력한다.
# =====================================================================
source("D:/Climate_change_20260824/Review_response_20260825/00_covariate_engine_review.R")
suppressMessages({ library(mgcv) })

cat("\n[1] terra 의미론 테스트 -------------------------------------------\n")
tst <- rast(nrows = 2, ncols = 2, nlyrs = 4)
values(tst) <- matrix(c(8, 12, 15, 20), nrow = 4, ncol = 4, byrow = TRUE) |> t()
m_max  <- max(tst - 10, 0)                       # 산도 스크립트 방식
m_ifel <- ifel(tst > 10, tst - 10, 0)            # 다른 스크립트 방식
cat(sprintf("  nlyr(max(stack-10, 0))  = %d   (4 이면 pmax 처럼 층 유지, 1 이면 층 붕괴)\n", nlyr(m_max)))
cat(sprintf("  sum(max(...)) 셀값      = %s\n",
            paste(round(values(sum(m_max))[1:2], 1), collapse = ", ")))
cat(sprintf("  sum(ifel(...)) 셀값     = %s   (기대값: 0+2+5+10 = 17)\n",
            paste(round(values(sum(m_ifel))[1:2], 1), collapse = ", ")))

cat("\n[2] 실제 연도 검증: SSP585 2095 -----------------------------------\n")
ta   <- read_daily("SSP585", "TA", 2095)
ta_g <- ta[[GROW_DOY[GROW_DOY <= nlyr(ta)]]]
g_script <- sum(max(ta_g - 10, 0), na.rm = TRUE)   # 원 스크립트 그대로
g_correct <- sum(ifel(ta_g > 10, ta_g - 10, 0))
v1 <- unlist(global(g_script,  "mean", na.rm = TRUE)); n1 <- nlyr(g_script)
v2 <- unlist(global(g_correct, "mean", na.rm = TRUE))
cat(sprintf("  원 스크립트 방식 gdd: 전국 평균 %.1f (결과 층수 %d)\n", v1, n1))
cat(sprintf("  적산(보정 정의) gdd : 전국 평균 %.1f\n", v2))
cat("  보정 자료의 gdd 범위: 1727.5 - 2708.3 (평균 2216)\n")
if (abs(v1 - v2) / max(v2, 1) > 0.5) {
  cat("  ==> 판정: 투영 gdd 가 보정 정의와 다르다. 발표된 산도 투영은\n")
  cat("      보정 범위를 크게 벗어난 gdd 값으로 평활항을 평가한 것이다 (버그 확정).\n")
} else {
  cat("  ==> 판정: 두 방식이 일치한다. terra 가 max() 를 층별로 처리했고\n")
  cat("      산도 편차의 원인은 다른 곳에 있다 (추가 진단 필요).\n")
}

cat("\n[3] 전국 평균 산도 예측에 대한 영향 (근사) -------------------------\n")
cf <- cache_file("SSP585", 2095)
if (file.exists(cf)) {
  cv <- readRDS(cf)
  mod <- readRDS(file.path(BASE, "06_Acidity", "best_acidity_model_gamm.rds"))
  if (is.list(mod) && !is.null(mod$gam)) mod <- mod$gam
  lev <- levels(mod$model$Region)
  nd <- cv; nd$Region <- factor(lev[1], levels = lev)
  for (tm in c("solar_radiation", "precipitation", "col_solar", "gdd", "late_min_temp")) {
    if (!tm %in% names(nd)) {
      al <- resolve_term(tm, names(nd)); if (!is.na(al)) nd[[tm]] <- nd[[al]]
    }
  }
  p_ok <- mean(predict(mod, newdata = nd, exclude = "s(Region)"), na.rm = TRUE)
  nd2 <- nd; nd2$gdd <- v1                       # 스크립트 방식 값(상수 근사)으로 대체
  p_bug <- mean(predict(mod, newdata = nd2, exclude = "s(Region)"), na.rm = TRUE)
  cat(sprintf("  올바른 gdd 로 예측한 2095 전국 평균 산도: %.4f\n", p_ok))
  cat(sprintf("  스크립트 방식 gdd(%.1f, 상수 근사)로 예측: %.4f\n", v1, p_bug))
  cat(sprintf("  차이: %+.4f  (엔진-발표 편차 약 +0.05 와 부합하는지 확인)\n", p_ok - p_bug))
  cat("  * 발표 CSV(SSP585 2095) 전국 평균: 0.247, 엔진(올바른 gdd): 0.297\n")
} else {
  cat("  캐시(SSP585 2095)가 없어 [3] 은 건너뜀. build_cache 후 재실행.\n")
}
cat("\n완료. 위 세 출력(특히 [2] 판정)을 그대로 붙여 알려주십시오.\n")
