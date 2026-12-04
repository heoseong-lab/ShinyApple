# =====================================================================
# nested_cv_manuscript.R
# Nested leave-one-site-out (LOSO) and leave-one-year-out (LOYO)
# cross-validation of the manuscript's OWN model-building pipeline, run on
# the manuscript's own covariate tables (apple_*_with_weather*.csv).
# Every data-dependent step is repeated inside each training fold:
#   Cook's-distance outlier removal (4/n), |r| > 0.1 pre-screen,
#   |r| > 0.9 collinearity reduction, lmer(ML) backward AIC, GAMM fit
#   (k = 4 smooths, s(lon,lat), s(Region, re), REML, select = TRUE), and
#   the baseline-vs-spatial choice by marginal R2.
# Held-out site-years are predicted with the region random effect
# excluded, as in the grid projections. Harvest = bloom + GDL.
# =====================================================================
suppressPackageStartupMessages({ library(mgcv); library(lme4) })
BASE <- Sys.getenv("APPLE_BASE", "H:/Climate_change_20260824")
OUT  <- Sys.getenv("APPLE_OUT", file.path(BASE, "Revision_20260929", "results", "cv_manuscript"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
set.seed(20261008)

BASIC <- c("avg_temp","max_temp","min_temp","solar_radiation","temp_range","precipitation",
           "col_avg_temp","col_min_temp","col_temp_range","col_solar","cool_night_days",
           "col_range_x_solar","elevation")
EXT   <- c("DAFB", BASIC[1:12], "gdd","early_avg_temp","early_solar","early_precip",
           "late_avg_temp","late_min_temp","late_temp_range","late_solar","hot_days",
           "heavy_rain_days","elevation")
EXT_LD <- c(EXT[1:14], "early_min_temp","early_temp_range", EXT[15:24])

TR <- list(
  CIRG     = list(file = "04_CIRG/apple_quality_with_weather_available.csv", resp = "CIRG",
                  cand = BASIC, route = "screen", log = FALSE, std = FALSE, cook = TRUE),
  SSC      = list(file = "05_SSC/apple_sugar_with_weather_available.csv", resp = "Sugar.content",
                  cand = BASIC, route = "screen", log = FALSE, std = FALSE, cook = TRUE),
  Acidity  = list(file = "06_Acidity/apple_acidity_with_weather.csv", resp = "Acidity",
                  cand = EXT, route = "full", log = FALSE, std = FALSE, cook = TRUE),
  Firmness = list(file = "07_Firmness/apple_firmness_with_weather.csv", resp = "Firmness",
                  cand = EXT, route = "full", log = FALSE, std = FALSE, cook = TRUE),
  LD       = list(file = "08_LD_ratio/apple_ld_ratio_with_weather.csv", resp = "LD.ratio",
                  cand = EXT_LD, route = "full", log = FALSE, std = FALSE, cook = TRUE),
  GDL      = list(file = "02_GDL/apple_gdl_with_weather_v4.csv", resp = "GDL",
                  cand = c("avg_temp","max_temp","min_temp","solar_radiation","precipitation_sum",
                           "gdd_post_bloom_60d","chill_units","dtr_growth","heat_days_30","elevation"),
                  route = "full", log = TRUE, std = FALSE, cook = TRUE),
  Bloom    = list(file = NA, resp = "Bloom_DOY",
                  cand = c("pre_avg_temp","pre_max_temp","pre_min_temp","pre_gdd","pre_solar","elevation"),
                  route = "all", log = FALSE, std = TRUE, cook = FALSE))

## ---- data ---------------------------------------------------------------
read_tr <- function(tr) {
  if (is.na(tr$file)) return(bloom_table())
  d <- read.csv(file.path(BASE, tr$file), check.names = TRUE)
  if (!"Year" %in% names(d)) d$Year <- as.integer(format(as.Date(d$Ripening.date), "%Y"))
  if (!"lon" %in% names(d)) d <- merge(d, SITES[, c("Region","lon","lat")], by = "Region", sort = FALSE)
  d$id <- paste(d$Region, d$Year, sep = "_")
  d <- d[complete.cases(d[, c(tr$resp, tr$cand, "lon", "lat")]), ]
  d
}
SITES <- data.frame(Region = c("Gunwi","Cheongsong","Yeongju","Jangsu","Geochang","Chungju","Pocheon","Hwaseong"),
  lon = c(128.57,129.16,128.62,127.52,127.91,127.99,127.20,126.82),
  lat = c(36.24,36.43,36.81,35.65,35.67,36.97,38.11,37.20),
  elevation = c(80.653,635.549,135.464,418.681,220.393,147.639,216.810,45.670))
bloom_table <- function() {
  ap <- read.csv(file.path(BASE, "00_Common", "apple_fruit_quality.csv"), fileEncoding = "UTF-8-BOM", check.names = TRUE)
  names(ap)[1] <- "Region"
  ap$Full.bloom <- as.Date(ap$Full.bloom); ap$Ripening.date <- as.Date(ap$Ripening.date)
  ap$Year <- as.integer(format(ap$Full.bloom, "%Y"))
  ap$Bloom_DOY <- as.integer(format(ap$Full.bloom, "%j"))
  ap$Harvest_DOY <- as.integer(format(ap$Ripening.date, "%j"))
  w <- read.csv(file.path(BASE, "00_Common", "weather_data_all_v4.csv"), fileEncoding = "UTF-8-BOM")
  names(w)[1] <- "date"; w$date <- as.Date(w$date)
  w$Year <- as.integer(format(w$date, "%Y")); w$DOY <- as.integer(format(w$date, "%j"))
  w <- w[w$DOY %in% 32:100, ]
  g <- split(w, paste(w$Region, w$Year, sep = "_"))
  pre <- do.call(rbind, lapply(g, function(z) data.frame(Region = z$Region[1], Year = z$Year[1],
    pre_avg_temp = mean(z$avg_temp), pre_max_temp = mean(z$max_temp), pre_min_temp = mean(z$min_temp),
    pre_gdd = sum(pmax((z$max_temp + z$min_temp) / 2 - 5, 0)), pre_solar = mean(z$solar_radiation))))
  d <- merge(ap[, c("Region","Year","Bloom_DOY","Harvest_DOY")], pre, by = c("Region","Year"))
  d <- merge(d, SITES, by = "Region", sort = FALSE)
  d$id <- paste(d$Region, d$Year, sep = "_")
  d[order(d$Year, d$Region), ]
}

## ---- pipeline steps (verbatim logic of main_analysis_spatiotemporal.R) ----
yof <- function(d, tr) if (tr$log) log(d[[tr$resp]]) else d[[tr$resp]]
cook_clean <- function(d, tr) {
  if (!tr$cook) return(d)
  f <- lm(yof(d, tr) ~ d$avg_temp); cd <- cooks.distance(f)
  out <- which(cd > 4 / nrow(d)); if (length(out)) d <- d[-out, ]
  d
}
select_vars <- function(d, tr) {
  y <- yof(d, tr); cand <- tr$cand[vapply(tr$cand, function(v) sd(d[[v]]) > 0, TRUE)]
  if (tr$route == "all") return(cand)
  r <- vapply(cand, function(v) cor(d[[v]], y), 1)
  pre <- names(r)[abs(r) > 0.1]
  if (!length(pre)) pre <- cand[1:2]
  if (tr$route == "screen") return(pre)
  if (length(pre) > 2) {                         # collinearity, pairwise as in the original loop
    cm <- cor(d[, pre]); rm_ <- c()
    for (i in 1:(ncol(cm) - 1)) for (j in (i + 1):ncol(cm)) if (abs(cm[i, j]) > 0.9) {
      v1 <- colnames(cm)[i]; v2 <- colnames(cm)[j]
      rm_ <- c(rm_, if (abs(r[v1]) < abs(r[v2])) v1 else v2) }
    pre <- setdiff(pre, unique(rm_))
  }
  dd <- d; dd$.y <- y; dd$Region <- factor(dd$Region)
  aic <- function(v) tryCatch(AIC(suppressMessages(lmer(as.formula(paste(".y ~", paste(v, collapse = " + "), "+ (1|Region)")),
                                                        data = dd, REML = FALSE))), error = function(e) Inf)
  cur <- pre; best <- aic(cur)
  repeat {
    if (length(cur) <= 1) break
    a <- vapply(cur, function(v) aic(setdiff(cur, v)), 1)
    if (min(a) < best) { cur <- setdiff(cur, names(which.min(a))); best <- min(a) } else break
  }
  cur
}
fit_gamm <- function(d, tr, vars, spatial, k_sp) {
  d$Region <- factor(d$Region); sc <- NULL
  if (tr$std) { sc <- lapply(vars, function(v) c(m = mean(d[[v]]), s = sd(d[[v]]))); names(sc) <- vars
    for (v in vars) d[[v]] <- (d[[v]] - sc[[v]]["m"]) / sc[[v]]["s"] }
  d$.y <- yof(d, tr)
  rhs <- paste0("s(", vars, ", k = 4)", collapse = " + ")
  if (spatial) rhs <- paste(rhs, sprintf("+ s(lon, lat, k = %d)", k_sp))
  rhs <- paste(rhs, "+ s(Region, bs = 're')")
  m <- gam(as.formula(paste(".y ~", rhs)), data = d, method = "REML", select = TRUE)
  list(gam = m, vars = vars, sc = sc, spatial = spatial, lev = levels(d$Region), tr = tr, d = d)
}
pred_marg <- function(fit, nd) {
  if (!is.null(fit$sc)) for (v in names(fit$sc)) nd[[v]] <- (nd[[v]] - fit$sc[[v]]["m"]) / fit$sc[[v]]["s"]
  nd$Region <- factor(fit$lev[1], levels = fit$lev)
  p <- as.numeric(predict(fit$gam, newdata = nd, exclude = "s(Region)"))
  if (fit$tr$log) exp(p) else p
}
r2m_of <- function(fit) { y <- fit$d$.y; p <- as.numeric(predict(fit$gam, exclude = "s(Region)")); 1 - sum((y - p)^2) / sum((y - mean(y))^2) }

## the whole pipeline on one training set; returns the retained model
build <- function(d, tr, k_sp) {
  dc <- cook_clean(d, tr); vars <- select_vars(dc, tr)
  fb <- fit_gamm(dc, tr, vars, FALSE, k_sp)
  fs <- tryCatch(fit_gamm(dc, tr, vars, TRUE, k_sp), error = function(e) NULL)
  fit <- if (!is.null(fs) && r2m_of(fs) > r2m_of(fb)) fs else fb
  fit$n_out <- nrow(d) - nrow(dc); fit
}

## ---- nested CV ----------------------------------------------------------------
pooled <- function(obs, pred, null) {
  ok <- is.finite(obs) & is.finite(pred)
  c(n = sum(ok), R2_pred = 1 - sum((obs - pred)[ok]^2) / sum((obs[ok] - mean(obs[ok]))^2),
    RMSE = sqrt(mean((obs - pred)[ok]^2)), RMSE_null = sqrt(mean((obs - null)[ok]^2)),
    MSSS = 1 - sum((obs - pred)[ok]^2) / sum((obs - null)[ok]^2), r = cor(obs[ok], pred[ok]))
}
DATA <- lapply(TR, read_tr)
rows <- list(); preds <- list(); sel <- list(); full <- list()
for (tn in names(TR)) {
  tr <- TR[[tn]]; d <- DATA[[tn]]
  ff <- build(d, tr, 8); full[[tn]] <- data.frame(trait = tn, n = nrow(ff$d), spatial = ff$spatial,
    vars = paste(ff$vars, collapse = " + "), R2m_insample = r2m_of(ff))
  for (sc in c("LOSO","LOYO")) {
    f <- if (sc == "LOSO") d$Region else as.character(d$Year)
    P <- data.frame(trait = tn, scheme = sc, id = d$id, obs = d[[tr$resp]], pred = NA_real_, null = NA_real_)
    for (lev in unique(f)) {
      trn <- d[f != lev, ]; tst <- d[f == lev, ]
      k_sp <- if (sc == "LOSO") length(unique(trn$Region)) - 1 else 8
      fit <- build(trn, tr, k_sp)
      P$pred[f == lev] <- pred_marg(fit, tst); P$null[f == lev] <- mean(trn[[tr$resp]])
      sel[[length(sel) + 1]] <- data.frame(trait = tn, scheme = sc, fold = lev, spatial = fit$spatial,
                                           vars = paste(fit$vars, collapse = " + "))
      cat(sprintf("%-8s %s %-10s %s%s\n", tn, sc, lev, paste(fit$vars, collapse = "+"), if (fit$spatial) " +s(lon,lat)" else ""))
    }
    preds[[length(preds) + 1]] <- P
    rows[[length(rows) + 1]] <- data.frame(trait = tn, scheme = sc, t(pooled(P$obs, P$pred, P$null)))
  }
}
preds <- do.call(rbind, preds)
## harvest = bloom + GDL (held-out predictions of the same fold scheme)
for (sc in c("LOSO","LOYO")) {
  b <- preds[preds$trait == "Bloom" & preds$scheme == sc, ]; g <- preds[preds$trait == "GDL" & preds$scheme == sc, ]
  m <- merge(b, g, by = "id", suffixes = c("_b", "_g"))
  hv <- DATA$Bloom[match(m$id, DATA$Bloom$id), "Harvest_DOY"]
  rows[[length(rows) + 1]] <- data.frame(trait = "Harvest", scheme = sc,
    t(pooled(hv, m$pred_b + m$pred_g, m$null_b + m$null_g)))
}
res <- do.call(rbind, rows); fullt <- do.call(rbind, full)
res <- merge(res, fullt[, c("trait","R2m_insample","vars")], by = "trait", all.x = TRUE)
res <- res[order(match(res$trait, c("CIRG","SSC","Acidity","Firmness","LD","Bloom","GDL","Harvest")), res$scheme), ]
write.csv(res, file.path(OUT, "nested_cv_manuscript_pipeline.csv"), row.names = FALSE)
write.csv(preds, file.path(OUT, "nested_cv_manuscript_predictions.csv"), row.names = FALSE)
write.csv(do.call(rbind, sel), file.path(OUT, "nested_cv_manuscript_fold_selection.csv"), row.names = FALSE)
print(res[, c("trait","scheme","n","R2m_insample","R2_pred","MSSS","RMSE","RMSE_null","r")], digits = 3, row.names = FALSE)
