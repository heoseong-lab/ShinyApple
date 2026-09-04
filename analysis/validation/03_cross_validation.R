# =====================================================================
# 03_cross_validation.R — 심사 Major 3: 표본 외 검증 (LOSO / LOYO)
# ---------------------------------------------------------------------
# 각 형질의 '최종 채택 모형식'을 그대로, 지점 하나 제외(LOSO, 8-fold)와
# 연도 하나 제외(LOYO, 8-fold)로 재적합하여 보류 표본의 예측
# R2(1 - SSE/SST, 전체 합동)와 RMSE 를 원단위로 보고한다.
# 지역 RE 는 투영과 동일하게 예측에서 제외한다(신규 지점·격자에 해당).
# 수확 = (만개 예측) + (GDL 예측) 을 관측 수확일과 대조하여 함께 검증한다.
# NetCDF 불필요, 관측 CSV + RDS 만 사용. 소요: 수 분.
# 주: LOSO 훈련셋의 고유 지점이 7개이므로 s(lon,lat) 기저는 k=6 으로
#     자동 축소한다(원 모형 k=8, 지점 8개와 동일 규칙).
# =====================================================================
suppressMessages({ library(mgcv); library(dplyr); library(readr); library(lubridate) })

BASE   <- "D:/Climate_change_20260824"
OUTDIR <- file.path(BASE, "Review_response_20260825")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
LOSO_K_SPACE <- 6

TRAITS <- list(
  CIRG     = list(folder="04_CIRG",     csv="apple_quality_with_weather_available.csv",
                  rds="best_cirg_model_gamm.rds",       resp="CIRG",       log=FALSE),
  SSC      = list(folder="05_SSC",      csv="apple_sugar_with_weather_available.csv",
                  rds="best_sugar_model_gamm.rds",      resp="Sugar.content", log=FALSE),
  Acidity  = list(folder="06_Acidity",  csv="apple_acidity_with_weather.csv",
                  rds="best_acidity_model_gamm.rds",    resp="Acidity",    log=FALSE),
  Firmness = list(folder="07_Firmness", csv="apple_firmness_with_weather.csv",
                  rds="best_firmness_model_gamm.rds",   resp="Firmness",   log=FALSE),
  LD       = list(folder="08_LD_ratio", csv="apple_ld_ratio_with_weather.csv",
                  rds="best_ld_ratio_model_gamm.rds",   resp="LD.ratio",   log=FALSE),
  GDL      = list(folder="02_GDL",      csv="apple_gdl_with_weather_v4.csv",
                  rds="best_log_gdl_model_gamm_v4.rds", resp="GDL",        log=TRUE)
)

clean_by_cooks <- function(d, response, predictor = "avg_temp") {
  fit <- lm(as.formula(paste(response, "~", predictor)), data = d)
  out <- which(cooks.distance(fit) > 4 / nrow(d))
  if (length(out)) d <- d[-out, , drop = FALSE]
  d$Region <- factor(d$Region)
  d
}
adj_formula <- function(mod, k_space = NULL) {
  f <- paste(deparse(formula(mod)), collapse = " ")
  if (!is.null(k_space))
    f <- gsub("s\\(lon,\\s*lat,\\s*k\\s*=\\s*\\d+\\)",
              sprintf("s(lon, lat, k = %d)", k_space), f)
  as.formula(f)
}
pred_hold <- function(fit, test, log_back = FALSE) {
  test$Region <- factor(levels(fit$model$Region)[1],
                        levels = levels(fit$model$Region))
  p <- as.numeric(predict(fit, newdata = test, exclude = "s(Region)"))
  if (log_back) exp(p) else p
}
pooled_metrics <- function(obs, pred) {
  ok <- is.finite(obs) & is.finite(pred)
  sst <- sum((obs[ok] - mean(obs[ok]))^2)
  c(R2_pred = 1 - sum((obs[ok] - pred[ok])^2) / sst,
    RMSE_pred = sqrt(mean((obs[ok] - pred[ok])^2)), n = sum(ok))
}

## ---- RDS 기반 6개 형질 ----------------------------------------------
run_cv <- function(d, mod, resp_metric, log_back, scheme) {
  fold_var <- if (scheme == "LOSO") "Region" else "Year"
  folds <- sort(unique(d[[fold_var]]))
  obs <- c(); prd <- c(); fold_rows <- list()
  for (fv in folds) {
    tr <- d[d[[fold_var]] != fv, , drop = FALSE]
    te <- d[d[[fold_var]] == fv, , drop = FALSE]
    tr$Region <- droplevels(factor(tr$Region))
    f <- adj_formula(mod, k_space = if (scheme == "LOSO") LOSO_K_SPACE else NULL)
    fit <- try(gam(f, data = tr, method = "REML", select = TRUE), silent = TRUE)
    if (inherits(fit, "try-error")) { warning(scheme, " fold ", fv, " 적합 실패"); next }
    p <- try(pred_hold(fit, te, log_back), silent = TRUE)
    if (inherits(p, "try-error")) { warning(scheme, " fold ", fv, " 예측 실패"); next }
    o <- te[[resp_metric]]
    obs <- c(obs, o); prd <- c(prd, p)
    fold_rows[[length(fold_rows)+1]] <- data.frame(scheme = scheme, fold = as.character(fv),
      n = length(o), RMSE = sqrt(mean((o - p)^2, na.rm = TRUE)))
  }
  list(metrics = pooled_metrics(obs, prd), folds = bind_rows(fold_rows),
       pred = data.frame(scheme = scheme, obs = obs, pred = prd))
}

summ <- list(); folds_all <- list(); preds_all <- list()
for (tn in names(TRAITS)) {
  tr <- TRAITS[[tn]]
  d <- read.csv(file.path(BASE, tr$folder, tr$csv), check.names = TRUE)
  d <- clean_by_cooks(d, make.names(if (tr$log) "log_GDL" else tr$resp))
  mod <- readRDS(file.path(BASE, tr$folder, tr$rds))
  if (is.list(mod) && !is.null(mod$gam)) mod <- mod$gam
  resp_col <- make.names(tr$resp)      # 원단위 관측 (GDL 은 GDL 일수)
  for (sc in c("LOSO", "LOYO")) {
    r <- run_cv(d, mod, resp_col, tr$log, sc)
    summ[[length(summ)+1]] <- data.frame(trait = tn, scheme = sc, t(r$metrics))
    r$folds$trait <- tn; folds_all[[length(folds_all)+1]] <- r$folds
    r$pred$trait <- tn;  preds_all[[length(preds_all)+1]] <- r$pred
    cat(sprintf("%-8s %s: R2_pred = %.3f, RMSE = %.4g (n=%d)\n",
        tn, sc, r$metrics["R2_pred"], r$metrics["RMSE_pred"], r$metrics["n"]))
  }
}

## ---- 만개 + 수확(= 만개 + GDL) --------------------------------------
# 만개: 00_Common 자료로 모형식 재구성 (본문 Methods 와 동일 사양)
ap <- read.csv(file.path(BASE, "00_Common", "apple_fruit_quality.csv"), check.names = FALSE)
names(ap) <- make.names(names(ap))
ap <- ap |> mutate(Full.bloom = as.Date(Full.bloom),
                   Ripening.date = as.Date(Ripening.date),
                   Year = year(Full.bloom),
                   Bloom_DOY = yday(Full.bloom),
                   Harvest_DOY = yday(Ripening.date))
w <- read.csv(file.path(BASE, "00_Common", "weather_data_all_v4.csv")) |>
  mutate(date = as.Date(date), Year = year(date), DOY = yday(date))
pre <- w |> filter(DOY %in% 32:100) |> group_by(Region, Year) |>
  summarise(pre_avg_temp = mean(avg_temp, na.rm = TRUE),
            pre_max_temp = mean(max_temp, na.rm = TRUE),
            pre_min_temp = mean(min_temp, na.rm = TRUE),
            pre_gdd = sum(pmax((max_temp + min_temp)/2 - 5, 0), na.rm = TRUE),
            pre_solar = mean(solar_radiation, na.rm = TRUE), .groups = "drop")
regions <- data.frame(
  Region = c("Gunwi","Cheongsong","Yeongju","Jangsu","Geochang","Chungju","Pocheon","Hwaseong"),
  lon = c(128.57,129.16,128.62,127.52,127.91,127.99,127.20,126.82),
  lat = c(36.24,36.43,36.81,35.65,35.67,36.97,38.11,37.20),
  elevation = c(80.7,635.5,135.5,418.7,220.4,147.6,216.8,45.7))
bd <- ap |> dplyr::select(Region, Year, Bloom_DOY, Harvest_DOY) |>
  inner_join(pre, by = c("Region","Year")) |> left_join(regions, by = "Region") |> na.omit()
vars <- c("pre_avg_temp","pre_max_temp","pre_min_temp","pre_gdd","pre_solar","elevation")

bloom_cv <- function(scheme) {
  fold_var <- if (scheme == "LOSO") "Region" else "Year"
  out <- list()
  for (fv in sort(unique(bd[[fold_var]]))) {
    tr <- bd[bd[[fold_var]] != fv, ]; te <- bd[bd[[fold_var]] == fv, ]
    sc_par <- lapply(tr[vars], function(v) c(mu = mean(v), sd = sd(v)))
    trs <- tr; tes <- te
    for (v in vars) { trs[[v]] <- (tr[[v]] - sc_par[[v]]["mu"]) / sc_par[[v]]["sd"]
                      tes[[v]] <- (te[[v]] - sc_par[[v]]["mu"]) / sc_par[[v]]["sd"] }
    trs$Region <- droplevels(factor(trs$Region))
    kx <- if (scheme == "LOSO") LOSO_K_SPACE else 8
    f <- as.formula(paste0("Bloom_DOY ~ ",
          paste0("s(", vars, ", k = 4)", collapse = " + "),
          sprintf(" + s(lon, lat, k = %d) + s(Region, bs = 're')", kx)))
    fit <- try(gam(f, data = trs, method = "REML", select = TRUE), silent = TRUE)
    if (inherits(fit, "try-error")) next
    tes$Region <- factor(levels(fit$model$Region)[1], levels = levels(fit$model$Region))
    p <- as.numeric(predict(fit, newdata = tes, exclude = "s(Region)"))
    out[[length(out)+1]] <- data.frame(Region = te$Region, Year = te$Year,
                                       obs = te$Bloom_DOY, pred = p)
  }
  bind_rows(out)
}

for (sc in c("LOSO","LOYO")) {
  bp <- bloom_cv(sc)
  m <- pooled_metrics(bp$obs, bp$pred)
  summ[[length(summ)+1]] <- data.frame(trait = "Bloom", scheme = sc, t(m))
  cat(sprintf("%-8s %s: R2_pred = %.3f, RMSE = %.4g (n=%d)\n", "Bloom", sc,
      m["R2_pred"], m["RMSE_pred"], m["n"]))
  # 수확 = 만개 예측 + GDL 예측 (GDL 은 같은 fold 방식의 보류 예측 사용)
  gp <- bind_rows(preds_all) |> filter(trait == "GDL", scheme == sc)
  gd <- read.csv(file.path(BASE, "02_GDL", "apple_gdl_with_weather_v4.csv"),
                 check.names = TRUE) |> clean_by_cooks("log_GDL")
  if (nrow(gp) == nrow(gd)) {
    gd$pred_gdl <- gp$pred
    hv <- gd |> mutate(Harvest_obs = yday(as.Date(Ripening.date))) |>
      dplyr::select(Region, Year, Harvest_obs, pred_gdl) |>
      inner_join(bp |> rename(pred_bloom = pred) |>
                   dplyr::select(Region, Year, pred_bloom),
                 by = c("Region","Year")) |>
      mutate(pred_harvest = pred_bloom + pred_gdl)
    m2 <- pooled_metrics(hv$Harvest_obs, hv$pred_harvest)
    summ[[length(summ)+1]] <- data.frame(trait = "Harvest", scheme = sc, t(m2))
    cat(sprintf("%-8s %s: R2_pred = %.3f, RMSE = %.4g (n=%d)\n", "Harvest", sc,
        m2["R2_pred"], m2["RMSE_pred"], m2["n"]))
  }
}

res <- bind_rows(summ)
write_csv(res, file.path(OUTDIR, "cv_predictive_metrics.csv"))
write_csv(bind_rows(folds_all), file.path(OUTDIR, "cv_fold_details.csv"))
cat("\n=== 최종 표 (보충표 후보) ===\n"); print(res, digits = 3)
cat("\n저장:", file.path(OUTDIR, "cv_predictive_metrics.csv"), "\n")
