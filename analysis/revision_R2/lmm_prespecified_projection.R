# =====================================================================
# lmm_prespecified_projection.R   (round-2 revision, Reviewer 1, Comment 11)
# ---------------------------------------------------------------------
# Projects the PRESPECIFIED three-covariate linear mixed model for fruit
# color (CIRG) of Table S8 and compares it, on the identical grid, years
# and covariate fields, with the screened GAMM used in the manuscript.
#
#   CIRG ~ max_temp + col_avg_temp + elevation + (1 | Region)      (lme4, REML)
#     max_temp     growing-season (full bloom to harvest) mean of daily Tmax
#     col_avg_temp coloring-period (final 40 d before harvest) mean temperature
#     elevation    site elevation (m)
#
# Calibration: 04_CIRG/apple_quality_with_weather_available.csv
#   (harvest-anchored windows, the table of the manuscript's CIRG model).
#   Record handling as in the manuscript pipeline: Cook's distance from
#   lm(CIRG ~ avg_temp), cut-off 4/n; this removes the invalid Chungju 2024
#   record (checked below).
# Projection: the covariate caches of Review_response_20261201
#   (cov_cache_all/cov_<SSP>_<year>.rds, calendar-fixed windows DOY 112-302
#   and 262-302, land cells, SSP1-2.6 2039-2040 Tmax gap-filled), the same
#   cell set, cos-latitude weights and land north of 33.9 N as the posterior
#   simulation of Tables S11/S12 (03_uncertainty_20yr.R). The random effect is
#   excluded. Because the LMM is linear, the 20-year mean prediction field
#   equals the prediction at the 20-year mean covariate field.
# Parameter uncertainty: 200 draws from MVN(fixef, vcov), set.seed(2026).
#
# Inputs are read only; every output is written to revision_R2/output.
# Run:  Rscript lmm_prespecified_projection.R
# =====================================================================
t_start <- Sys.time()
suppressPackageStartupMessages({ library(lme4) })

.this_dir <- {
  a <- commandArgs(trailingOnly = FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
}
.repo_engine <- file.path(.this_dir, "..", "revision_R1", "netcdf_analyses", "R", "00_engine.R")
ENGINE <- Sys.getenv("APPLE_ENGINE", if (file.exists(.repo_engine)) normalizePath(.repo_engine) else "H:/Climate_change_20260824/Review_response_20261201/R/00_engine.R")
source(ENGINE)            # BASE, CACHE_DIR, PERIODS, SCENARIOS, nat_w, wavg, wshare, cache_file, load_gam, make_nd, lp_matrix, TRAITS
args_out <- Sys.getenv("APPLE_R2_OUT", "")
OUT_R2 <- if (nzchar(args_out)) args_out else {
  a <- commandArgs(trailingOnly = FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  file.path(if (length(f)) dirname(normalizePath(f)) else getwd(), "output")
}
dir.create(OUT_R2, recursive = TRUE, showWarnings = FALSE)
wcsv <- function(x, name) write.csv(x, file.path(OUT_R2, name), row.names = FALSE)
cat("Output folder:", OUT_R2, "\n")

B_LMM  <- 200L
THR_GE <- c(1.2, 1.4, 1.6, 2.0); THR_LT <- c(1.0, 1.2)
qs <- function(x) stats::quantile(x, c(.025, .5, .975), na.rm = TRUE, names = FALSE)
FX <- c("max_temp", "col_avg_temp", "elevation")

## ---- 1. calibration data and fit ------------------------------------------
cal <- read.csv(file.path(BASE, "04_CIRG", "apple_quality_with_weather_available.csv"), check.names = TRUE)
cal <- cal[stats::complete.cases(cal[, c("CIRG", "avg_temp", FX, "Region")]), ]
n_all <- nrow(cal)
cd <- cooks.distance(lm(CIRG ~ avg_temp, data = cal))
drop_idx <- which(cd > 4 / n_all)
dropped <- cal[drop_idx, c("Region", "Year", "CIRG")]; dropped$cooks_d <- cd[drop_idx]
cat(sprintf("\n[fit] %d records; Cook's distance > 4/n (%.4f) removes %d: %s\n", n_all, 4 / n_all, length(drop_idx),
            paste(sprintf("%s %d (CIRG %.3f, D = %.3f)", dropped$Region, dropped$Year, dropped$CIRG, dropped$cooks_d), collapse = "; ")))
stopifnot(any(dropped$Region == "Chungju" & dropped$Year == 2024))
d <- if (length(drop_idx)) cal[-drop_idx, ] else cal
d$Region <- factor(d$Region)

f_lmm <- CIRG ~ max_temp + col_avg_temp + elevation + (1 | Region)
m <- lmer(f_lmm, data = d, REML = TRUE)
print(summary(m), correlation = FALSE)
beta <- fixef(m); V <- as.matrix(vcov(m)); se <- sqrt(diag(V))
fe <- data.frame(term = names(beta), estimate = beta, se = se, ci_low = beta - 1.959964 * se, ci_high = beta + 1.959964 * se,
                 unit = c("CIRG", "CIRG per degC", "CIRG per degC", "CIRG per m"))
fe$estimate_per100m <- ifelse(fe$term == "elevation", fe$estimate * 100, NA)
vc <- as.data.frame(VarCorr(m))
p_marg <- drop(model.matrix(m) %*% beta)              # random effect excluded
r2m <- 1 - sum((d$CIRG - p_marg)^2) / sum((d$CIRG - mean(d$CIRG))^2)
cal_rng <- sapply(d[FX], range)
fit_info <- data.frame(n = nrow(d), n_sites = nlevels(d$Region), n_excluded = length(drop_idx),
                       excluded = paste(sprintf("%s %d", dropped$Region, dropped$Year), collapse = "; "),
                       site_variance = vc$vcov[vc$grp == "Region"], residual_variance = vc$vcov[vc$grp == "Residual"],
                       R2_marginal = r2m, REML_criterion = as.numeric(REMLcrit(m)), scaling = "none (covariates on their original scale)",
                       cal_max_temp_min = cal_rng[1, "max_temp"], cal_max_temp_max = cal_rng[2, "max_temp"],
                       cal_col_avg_temp_min = cal_rng[1, "col_avg_temp"], cal_col_avg_temp_max = cal_rng[2, "col_avg_temp"],
                       cal_elev_min = cal_rng[1, "elevation"], cal_elev_max = cal_rng[2, "elevation"])
cat("\n[fit] fixed effects (Wald 95% CI):\n"); print(fe, digits = 3, row.names = FALSE)
cat(sprintf("[fit] site variance %.5f, residual variance %.5f, marginal R2 %.3f, n = %d\n",
            fit_info$site_variance, fit_info$residual_variance, r2m, nrow(d)))
wcsv(fe, "lmm_fixed_effects.csv"); wcsv(fit_info, "lmm_fit_info.csv")

## ---- 1b. check of the specification against Table S8 (LOSO / LOYO) ----------
## Cook's rule repeated in each training fold; all 63 records scored; random effect excluded.
cv_one <- function(scheme) {
  f <- if (scheme == "LOSO") cal$Region else as.character(cal$Year); pred <- rep(NA_real_, n_all); nul <- pred
  for (lev in unique(f)) {
    trn <- cal[f != lev, ]; cdk <- cooks.distance(lm(CIRG ~ avg_temp, data = trn)); o <- which(cdk > 4 / nrow(trn))
    if (length(o)) trn <- trn[-o, ]
    mk <- lmer(f_lmm, data = trn, REML = TRUE)
    pred[f == lev] <- drop(cbind(1, as.matrix(cal[f == lev, FX])) %*% fixef(mk)); nul[f == lev] <- mean(trn$CIRG)
  }
  obs <- cal$CIRG; k <- !(cal$Region == "Chungju" & cal$Year == 2024)
  data.frame(scheme = scheme, n = n_all, R2_pred = 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2),
             RMSE = sqrt(mean((obs - pred)^2)), RMSE_null = sqrt(mean((obs - nul)^2)), bias = mean(pred - obs),
             R2_pred_n62 = 1 - sum((obs - pred)[k]^2) / sum((obs[k] - mean(obs[k]))^2))
}
cvt <- rbind(cv_one("LOSO"), cv_one("LOYO"))
cat("\n[check] cross-validation of this specification (Table S8 reports 0.32 / 0.214 sites, 0.22 / 0.230 years):\n")
print(cvt, digits = 3, row.names = FALSE); wcsv(cvt, "lmm_cv_check_tableS8.csv")

## ---- 2. grid, cells and years (as in 03_uncertainty_20yr.R) -----------------
avail <- function(scn, yrs) yrs[file.exists(cache_file(scn, yrs))]
cells <- NULL; used <- list()
for (scn in SCENARIOS) for (pn in names(PERIODS)) {
  ys <- avail(scn, PERIODS[[pn]]); used[[paste(scn, pn)]] <- ys
  for (y in ys) { cc <- readRDS(cache_file(scn, y))$cell; cells <- if (is.null(cells)) cc else intersect(cells, cc) }
}
ref <- readRDS(cache_file(SCENARIOS[1], used[[1]][1])); ref <- ref[match(cells, ref$cell), c("cell", "lon", "lat", "elevation")]
w <- nat_w(ref$lat); n <- nrow(ref)
cat(sprintf("\n[grid] %d common land cells (%d with weight > 0, north of %.1f N); years: %s\n", n, sum(w > 0), LAT_MAINLAND,
            paste(names(used), sapply(used, length), collapse = "; ")))
sample_only <- any(sapply(used, length) < 20)
if (sample_only) cat("[grid] WARNING: not every year of the periods is cached.\n")

GAM <- load_gam(TRAITS$CIRG)
cat("[gamm] screened GAMM terms:", paste(model_terms(GAM), collapse = ", "), "\n")

## ---- 3. per-year pass: mean covariate fields, GAMM point fields, yearly means
XBAR <- list(); GFLD <- list(); YEARLY <- list(); EXTRA <- list()
for (scn in SCENARIOS) for (pn in names(PERIODS)) {
  ys <- used[[paste(scn, pn)]]
  xs <- matrix(0, n, 3, dimnames = list(NULL, FX)); gs <- numeric(n)
  for (y in ys) {
    cv <- readRDS(cache_file(scn, y)); cv <- cv[match(cells, cv$cell), ]
    X <- as.matrix(cv[, FX]); xs <- xs + X
    pl <- drop(cbind(1, X) %*% beta)
    pg <- drop(lp_matrix(GAM, make_nd(GAM, cv, y)) %*% coef(GAM))
    gs <- gs + pg
    YEARLY[[length(YEARLY) + 1]] <- data.frame(scenario = scn, period = pn, year = y,
      LMM_national_mean = wavg(pl, w), GAMM_national_mean = wavg(pg, w),
      LMM_ge1.6_pct = wshare(pl >= 1.6, w), GAMM_ge1.6_pct = wshare(pg >= 1.6, w),
      max_temp_mean = wavg(cv$max_temp, w), col_avg_temp_mean = wavg(cv$col_avg_temp, w),
      share_max_temp_above_calmax_pct = wshare(cv$max_temp > cal_rng[2, "max_temp"], w))
  }
  XBAR[[scn]][[pn]] <- xs / length(ys); GFLD[[scn]][[pn]] <- gs / length(ys)
  cat(sprintf("  %s %s: %d years processed\n", scn, pn, length(ys)))
}
yearly <- do.call(rbind, YEARLY); wcsv(yearly, "yearly_national_lmm_gamm.csv")

## ---- 4. summary statistics of a period-mean field -----------------------------
field_stats <- function(f) {
  o <- c(national_mean = wavg(f, w))
  for (t in THR_GE) o[sprintf("ge%.1f_pct", t)] <- wshare(f >= t, w)
  for (t in THR_LT) o[sprintf("lt%.1f_pct", t)] <- wshare(f < t, w)
  o
}
p1 <- names(PERIODS)[1]; p2 <- names(PERIODS)[2]
central <- list(); change <- list()
for (scn in SCENARIOS) {
  S <- list(LMM = lapply(XBAR[[scn]], function(x) drop(cbind(1, x) %*% beta)), GAMM = GFLD[[scn]])
  for (mn in names(S)) {
    a <- field_stats(S[[mn]][[p1]]); b <- field_stats(S[[mn]][[p2]])
    central[[length(central) + 1]] <- data.frame(model = mn, scenario = scn, period = p1, n_years = length(used[[paste(scn, p1)]]), t(a))
    central[[length(central) + 1]] <- data.frame(model = mn, scenario = scn, period = p2, n_years = length(used[[paste(scn, p2)]]), t(b))
    r <- data.frame(model = mn, scenario = scn, national_mean_base = a[["national_mean"]], national_mean_end = b[["national_mean"]],
                    national_mean_change = b[["national_mean"]] - a[["national_mean"]],
                    national_mean_change_pct = 100 * (b[["national_mean"]] / a[["national_mean"]] - 1))
    for (t in THR_GE) { k <- sprintf("ge%.1f_pct", t)
      r[[sprintf("ge%.1f_base", t)]] <- a[[k]]; r[[sprintf("ge%.1f_end", t)]] <- b[[k]]
      r[[sprintf("ge%.1f_relchange_pct", t)]] <- if (a[[k]] > 0) 100 * (b[[k]] / a[[k]] - 1) else NA }
    for (t in THR_LT) { k <- sprintf("lt%.1f_pct", t)
      r[[sprintf("lt%.1f_base", t)]] <- a[[k]]; r[[sprintf("lt%.1f_end", t)]] <- b[[k]] }
    change[[length(change) + 1]] <- r
  }
}
central <- do.call(rbind, central); change <- do.call(rbind, change)
wcsv(central, "central_period_stats_lmm_gamm.csv"); wcsv(change, "central_change_lmm_gamm.csv")
cat("\n=== Central estimates, 20-year mean fields (% of land north of 33.9 N, cos-lat weighted) ===\n")
print(central, digits = 4, row.names = FALSE)
cat("\n=== Change 2021-2040 -> 2081-2100 ===\n")
print(change[, c("model", "scenario", "national_mean_base", "national_mean_end", "national_mean_change_pct",
                 "ge1.6_base", "ge1.6_end", "ge1.6_relchange_pct", "lt1.0_base", "lt1.0_end")], digits = 4, row.names = FALSE)

## ---- 5. parameter uncertainty of the LMM (200 draws) ---------------------------
set.seed(2026)
BET <- MASS::mvrnorm(B_LMM, beta, V)                  # B x 4
wcsv(data.frame(draw = seq_len(B_LMM), BET, check.names = FALSE), "lmm_coefficient_draws.csv")
unc_rows <- list(); unc_chg <- list()
for (scn in SCENARIOS) {
  D <- list()
  for (pn in names(PERIODS)) {
    P <- cbind(1, XBAR[[scn]][[pn]]) %*% t(BET)        # n x B : 20-year mean field of each draw
    D[[pn]] <- list(nat = apply(P, 2, wavg, w = w),
                    ge = sapply(THR_GE, function(t) apply(P >= t, 2, wshare, w = w)),
                    lt = sapply(THR_LT, function(t) apply(P < t, 2, wshare, w = w)))
    colnames(D[[pn]]$ge) <- sprintf("ge%.1f", THR_GE); colnames(D[[pn]]$lt) <- sprintf("lt%.1f", THR_LT)
    rows <- rbind(c("national_mean", qs(D[[pn]]$nat)))
    for (k in colnames(D[[pn]]$ge)) rows <- rbind(rows, c(paste0(k, "_pct"), qs(D[[pn]]$ge[, k])))
    for (k in colnames(D[[pn]]$lt)) rows <- rbind(rows, c(paste0(k, "_pct"), qs(D[[pn]]$lt[, k])))
    unc_rows[[length(unc_rows) + 1]] <- data.frame(scenario = scn, period = pn, quantity = rows[, 1],
      q025 = as.numeric(rows[, 2]), q50 = as.numeric(rows[, 3]), q975 = as.numeric(rows[, 4]))
    rm(P); gc(verbose = FALSE)
  }
  a <- D[[p1]]; b <- D[[p2]]
  pct <- 100 * (b$nat / a$nat - 1)
  r <- data.frame(scenario = scn, quantity = "national_mean_change_pct", q025 = qs(pct)[1], q50 = qs(pct)[2], q975 = qs(pct)[3],
                  share_draws_decline_pct = 100 * mean(b$nat < a$nat))
  for (k in colnames(a$ge)) {
    rel <- 100 * (b$ge[, k] / a$ge[, k] - 1); rel[!is.finite(rel)] <- NA
    r <- rbind(r, data.frame(scenario = scn, quantity = paste0(k, "_relchange_pct"), q025 = qs(rel)[1], q50 = qs(rel)[2], q975 = qs(rel)[3],
                             share_draws_decline_pct = 100 * mean(b$ge[, k] < a$ge[, k])))
  }
  unc_chg[[length(unc_chg) + 1]] <- r
}
unc_rows <- do.call(rbind, unc_rows); unc_chg <- do.call(rbind, unc_chg)
wcsv(unc_rows, "lmm_uncertainty_period.csv"); wcsv(unc_chg, "lmm_uncertainty_change.csv")
cat("\n=== LMM parameter uncertainty (200 draws): period values ===\n"); print(unc_rows, digits = 4, row.names = FALSE)
cat("\n=== LMM parameter uncertainty: change between periods (share_draws_decline = % of draws with a decline / contraction) ===\n")
print(unc_chg, digits = 4, row.names = FALSE)

## ---- 6. extrapolation of the LMM covariates -----------------------------------------
ext <- list()
for (scn in SCENARIOS) for (pn in names(PERIODS)) {
  xb <- XBAR[[scn]][[pn]]; yy <- yearly[yearly$scenario == scn & yearly$period == pn, ]
  ext[[length(ext) + 1]] <- data.frame(scenario = scn, period = pn,
    max_temp_mean = wavg(xb[, "max_temp"], w), col_avg_temp_mean = wavg(xb[, "col_avg_temp"], w),
    pct_land_max_temp_above_calmax_periodmean = wshare(xb[, "max_temp"] > cal_rng[2, "max_temp"], w),
    pct_land_max_temp_above_calmax_mean_of_years = mean(yy$share_max_temp_above_calmax_pct),
    pct_land_col_avg_temp_above_calmax = wshare(xb[, "col_avg_temp"] > cal_rng[2, "col_avg_temp"], w),
    pct_land_elev_above_calmax = wshare(xb[, "elevation"] > cal_rng[2, "elevation"], w),
    pct_land_all_three_in_range = wshare(xb[, "max_temp"] >= cal_rng[1, "max_temp"] & xb[, "max_temp"] <= cal_rng[2, "max_temp"] &
                                         xb[, "col_avg_temp"] >= cal_rng[1, "col_avg_temp"] & xb[, "col_avg_temp"] <= cal_rng[2, "col_avg_temp"] &
                                         xb[, "elevation"] >= cal_rng[1, "elevation"] & xb[, "elevation"] <= cal_rng[2, "elevation"], w))
}
ext <- do.call(rbind, ext); wcsv(ext, "lmm_extrapolation.csv")
cat(sprintf("\n=== Extrapolation (calibrated growing-season Tmax range %.2f-%.2f C) ===\n", cal_rng[1, "max_temp"], cal_rng[2, "max_temp"]))
print(ext, digits = 4, row.names = FALSE)

## ---- 7. cell fields for maps -------------------------------------------------------
fld <- ref
for (scn in SCENARIOS) for (pn in names(PERIODS)) {
  tag <- paste0(scn, "_", gsub("-", "_", pn))
  fld[[paste0("LMM_", tag)]] <- drop(cbind(1, XBAR[[scn]][[pn]]) %*% beta)
  fld[[paste0("GAMM_", tag)]] <- GFLD[[scn]][[pn]]
}
saveRDS(fld, file.path(OUT_R2, "cirg_period_fields_lmm_gamm.rds"))

## ---- log ------------------------------------------------------------------------------
t_end <- Sys.time()
cat(sprintf("\nRun time: %.1f min\n", as.numeric(difftime(t_end, t_start, units = "mins"))))
writeLines(c(sprintf("Run started %s, finished %s (%.1f min)", format(t_start), format(t_end), as.numeric(difftime(t_end, t_start, units = "mins"))),
             sprintf("Engine: %s", ENGINE), sprintf("Sample-years only: %s", sample_only), "", capture.output(sessionInfo())),
           file.path(OUT_R2, "session_info.txt"))
