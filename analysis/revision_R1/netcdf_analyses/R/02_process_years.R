# =====================================================================
# 02_process_years.R  One pass over the daily NetCDF files per scenario-year
# ---------------------------------------------------------------------
# (A) calendar-fixed windows (as in the manuscript): covariate cache
#     cov_cache_all/cov_<SSP>_<year>.rds, used by 03_uncertainty_20yr.R
# (B) phenology-following windows (Reviewer 1, Comment 16): full bloom is
#     predicted per grid cell, harvest = bloom + predicted growing day
#     length is iterated to convergence, and all covariates are recomputed
#     over the cell's own windows; predictions with fixed and with
#     phenology-following windows are stored side by side.
# Finished scenario-years are skipped, so the run can be interrupted and
# restarted. The four sample years are processed first.
# =====================================================================
if (!exists("BASE")) stop("source 00_engine.R first (run_all.R does this)")
MODS  <- lapply(TRAITS, load_gam)
BLOOM <- fit_bloom()
SUMMARY_CSV <- file.path(RES_DIR, "dynamic_windows_by_year.csv")
THR_GE <- c(1.2, 1.4, 1.6, 2.0); THR_LT <- c(1.0, 1.2)
KEY_COVS <- c("avg_temp", "max_temp", "col_avg_temp", "col_min_temp", "cool_night_days", "col_solar", "late_min_temp", "gdd", "solar_radiation", "precipitation_sum")

process_year <- function(scn, yr) {
  f_cache <- cache_file(scn, yr); f_dyn <- dyn_file(scn, yr)
  if (file.exists(f_cache) && file.exists(f_dyn)) { cat("skip", scn, yr, "\n"); return(invisible(TRUE)) }
  t0 <- Sys.time(); cat(sprintf("[%s] %s %d: reading ...\n", format(t0, "%H:%M:%S"), scn, yr))
  L <- load_year(scn, yr); M <- L$M; st <- L$st; D <- L$D; n <- nrow(st); w <- nat_w(st$lat)

  ## (A) fixed calendar windows -------------------------------------------------
  cf <- cbind(st, covs_windows(M, NAT_FB, NAT_RP, L$pr12))
  saveRDS(cf, f_cache)
  bloom <- pred_point(BLOOM$mod, bloom_nd(BLOOM, cf))                 # the forcing window is fixed in both versions
  P_fix <- lapply(names(TRAITS), function(tn) pred_point(MODS[[tn]], make_nd(MODS[[tn]], cf, yr), TRAITS[[tn]]$log)); names(P_fix) <- names(TRAITS)
  harv_fix <- bloom + P_fix$GDL

  ## (B) windows that follow the predicted phenology --------------------------------
  b <- as.integer(pmin(pmax(round(bloom), 60), 170))
  clamp_h <- function(h) as.integer(pmin(D - 1L, pmax(b + 100L, round(h))))
  need <- model_terms(MODS$GDL)                                     # only the cumulative sums that the model uses are built
  CS <- list(); cs_of <- function(key, expr) { if (is.null(CS[[key]])) CS[[key]] <<- rcs(expr); CS[[key]] }
  gdd60 <- { cs <- rcs(pmax(M$TA - T_BASE_GDD, 0)); g <- wsum(cs, b, b + 60L); if ("gdd" %in% need) CS$gdd <- cs; rm(cs); g }
  gdl_cov <- function(h) {
    d <- st; d$gdd_post_bloom_60d <- gdd60; d$chill_units <- cf$chill_units; d$precipitation_sum <- cf$precipitation_sum
    if ("avg_temp" %in% need) d$avg_temp <- wmean(cs_of("ta", M$TA), b, h)
    if ("max_temp" %in% need) d$max_temp <- wmean(cs_of("tx", M$TX), b, h)
    if ("min_temp" %in% need) d$min_temp <- wmean(cs_of("tn", M$TN), b, h)
    if (any(c("solar_radiation", "solar") %in% need)) d$solar_radiation <- wmean(cs_of("si", M$SI), b, h)
    if ("heat_days_30" %in% need) d$heat_days_30 <- wsum(cs_of("h30", (M$TX > 30) * 1), b, h)
    if (any(c("heat_days_33", "hot_days", "extreme_heat_days") %in% need)) d$heat_days_33 <- wsum(cs_of("h33", (M$TX > 33) * 1), b, h)
    if ("gdd" %in% need) d$gdd <- wsum(CS$gdd, b, h)
    if (any(c("temp_range", "dtr_growth") %in% need)) { d$temp_range <- wmean(cs_of("dtr", M$TX - M$TN), b, h); d$dtr_growth <- d$temp_range }
    miss <- setdiff(need, c(names(d), names(ALIASES)))
    if (length(miss)) d <- cbind(st, covs_windows(M, b, h, L$pr12))          # general fallback
    d
  }
  h <- clamp_h(harv_fix); iters <- 0L; maxd <- NA; hist <- list(h)
  for (it in 1:12) {
    gdl <- pred_point(MODS$GDL, make_nd(MODS$GDL, gdl_cov(h), yr), TRUE)
    h_new <- clamp_h(bloom + gdl); if (it > 4) h_new <- clamp_h((h + h_new) / 2)   # damping if it oscillates
    dd <- abs(h_new - h); maxd <- max(dd); iters <- it; h <- h_new
    cat(sprintf("    iteration %d: max change %d d, mean harvest DOY %.1f\n", it, maxd, wavg(h, w)))
    if (maxd <= 1) break
  }
  rm(CS); gc(verbose = FALSE)
  cd <- cbind(st, covs_windows(M, b, h, L$pr12))
  P_dyn <- lapply(names(TRAITS), function(tn) pred_point(MODS[[tn]], make_nd(MODS[[tn]], cd, yr), TRAITS[[tn]]$log)); names(P_dyn) <- names(TRAITS)
  harv_dyn <- bloom + P_dyn$GDL

  ## outputs ------------------------------------------------------------------------
  cell <- data.frame(cell = st$cell, lon = st$lon, lat = st$lat, elevation = st$elevation, bloom = bloom, b_win = b, h_win = h,
                     harvest_fix = harv_fix, harvest_dyn = harv_dyn)
  for (tn in names(TRAITS)) { cell[[paste0(tn, "_fix")]] <- P_fix[[tn]]; cell[[paste0(tn, "_dyn")]] <- P_dyn[[tn]] }
  for (v in c("max_temp", "col_avg_temp")) { cell[[paste0(v, "_fix")]] <- cf[[v]]; cell[[paste0(v, "_dyn")]] <- cd[[v]] }
  saveRDS(cell, f_dyn)
  row <- data.frame(scenario = scn, year = yr, n_cells = n, n_days = D, iterations = iters, last_max_change_d = maxd,
                    share_clamped_pct = 100 * mean(h == D - 1L | h == b + 100L),
                    bloom = wavg(bloom, w), harvest_fix = wavg(harv_fix, w), harvest_dyn = wavg(harv_dyn, w),
                    window_start_dyn = wavg(b, w), window_end_dyn = wavg(h, w))
  for (tn in names(TRAITS)) { row[[paste0(tn, "_fix")]] <- wavg(P_fix[[tn]], w); row[[paste0(tn, "_dyn")]] <- wavg(P_dyn[[tn]], w) }
  for (t in THR_GE) { row[[sprintf("CIRG_ge%.1f_fix", t)]] <- wshare(P_fix$CIRG >= t, w); row[[sprintf("CIRG_ge%.1f_dyn", t)]] <- wshare(P_dyn$CIRG >= t, w) }
  for (t in THR_LT) { row[[sprintf("CIRG_lt%.1f_fix", t)]] <- wshare(P_fix$CIRG < t, w);  row[[sprintf("CIRG_lt%.1f_dyn", t)]] <- wshare(P_dyn$CIRG < t, w) }
  for (v in KEY_COVS) { row[[paste0(v, "_fix")]] <- wavg(cf[[v]], w); row[[paste0(v, "_dyn")]] <- wavg(cd[[v]], w) }
  row$CIRG_fix_unweighted_all <- mean(P_fix$CIRG, na.rm = TRUE)       # comparable with the published annual national means
  row$minutes <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2)
  upsert_csv(row, SUMMARY_CSV, c("scenario", "year"))
  cat(sprintf("    done in %.1f min: CIRG fixed %.3f, phenology-following %.3f; harvest DOY %.1f -> %.1f\n",
              row$minutes, row$CIRG_fix, row$CIRG_dyn, row$harvest_fix, row$harvest_dyn))
  invisible(TRUE)
}

FAILED <- file.path(RES_DIR, "failed_scenario_years.csv")
for (yr in YEARS) for (scn in SCENARIOS) {
  r <- try(process_year(scn, yr), silent = TRUE)
  if (inherits(r, "try-error")) {
    msg <- gsub("[\r\n]+", " ", conditionMessage(attr(r, "condition"))); cat("    !! failed:", msg, "\n")
    upsert_csv(data.frame(scenario = scn, year = yr, error = msg), FAILED, c("scenario", "year"))
  }
  gc(verbose = FALSE)
}

## ---- summary by period (sample years and all available years) -------------------------
if (file.exists(SUMMARY_CSV)) {
  s <- read.csv(SUMMARY_CSV, check.names = FALSE)
  num <- setdiff(names(s)[sapply(s, is.numeric)], c("year", "n_cells", "n_days", "iterations", "minutes"))
  agg <- function(d, label) {
    out <- list()
    for (scn in unique(d$scenario)) for (pn in names(PERIODS)) {
      x <- d[d$scenario == scn & d$year %in% PERIODS[[pn]], ]; if (!nrow(x)) next
      out[[length(out) + 1]] <- cbind(data.frame(years = label, scenario = scn, period = pn, n_years = nrow(x)), as.data.frame(as.list(colMeans(x[num], na.rm = TRUE)), check.names = FALSE))
    }
    do.call(rbind, out)
  }
  per <- rbind(agg(s[s$year %in% SAMPLE_YEARS, ], "sample years"), agg(s, "all available years"))
  write.csv(per, file.path(RES_DIR, "dynamic_windows_by_period.csv"), row.names = FALSE)
  chg <- list()
  for (lab in unique(per$years)) for (scn in unique(per$scenario)) {
    a <- per[per$years == lab & per$scenario == scn & per$period == "2021-2040", ]; z <- per[per$years == lab & per$scenario == scn & per$period == "2081-2100", ]
    if (!nrow(a) || !nrow(z)) next
    for (tn in c(names(TRAITS), "harvest")) for (k in c("fix", "dyn")) {
      v <- paste0(tn, "_", k); pct <- !(tn %in% c("GDL", "harvest"))
      chg[[length(chg) + 1]] <- data.frame(years = lab, scenario = scn, trait = tn, windows = k, n_years_base = a$n_years, n_years_end = z$n_years,
                                           base = a[[v]], end = z[[v]], change = z[[v]] - a[[v]], change_pct = if (pct) 100 * (z[[v]] / a[[v]] - 1) else NA)
    }
  }
  if (length(chg)) { chg <- do.call(rbind, chg); write.csv(chg, file.path(RES_DIR, "dynamic_windows_change.csv"), row.names = FALSE)
    cat("\n=== change 2021-2040 -> 2081-2100, fixed (fix) vs phenology-following (dyn) windows ===\n"); print(chg, digits = 4, row.names = FALSE) }
}
