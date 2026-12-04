# =====================================================================
# 03_uncertainty_20yr.R  Parameter uncertainty and extrapolation for the
# 20-year period means (Reviewer 1, Comments 1, 23, 24 and 27)
# ---------------------------------------------------------------------
# Uses every cached year of 2021-2040 and 2081-2100 (02_process_years.R).
# For each trait, B coefficient vectors are drawn from the posterior of
# the fitted model; for each draw the 20-year mean field is computed, and
# from it the national mean and (for the color index) the land area at or
# above / below each reference level, exactly as the manuscript derives
# its statistics from period-mean fields. The calibrated-range mask of the
# color-index model is evaluated on the period-mean covariates.
# =====================================================================
if (!exists("BASE")) stop("source 00_engine.R first (run_all.R does this)")
set.seed(42)
MODS <- lapply(TRAITS, load_gam); BLOOM <- fit_bloom()
THR_GE <- c(1.2, 1.4, 1.6, 2.0); THR_LT <- c(1.0, 1.2)
qs <- function(x) stats::quantile(x, c(.025, .5, .975), na.rm = TRUE, names = FALSE)
avail <- function(scn, yrs) yrs[file.exists(cache_file(scn, yrs))]

# common cell set (cells present in every cached year that is used)
cells <- NULL; used <- list()
for (scn in SCENARIOS) for (pn in names(PERIODS)) {
  ys <- avail(scn, PERIODS[[pn]]); used[[paste(scn, pn)]] <- ys
  for (y in ys) { cc <- readRDS(cache_file(scn, y))$cell; cells <- if (is.null(cells)) cc else intersect(cells, cc) }
}
if (is.null(cells)) stop("no covariate caches found - run 02_process_years.R first")
ref <- readRDS(cache_file(SCENARIOS[1], used[[1]][1])); ref <- ref[match(cells, ref$cell), c("cell", "lon", "lat", "elevation")]
w <- nat_w(ref$lat); n <- nrow(ref)
cat(sprintf("[uncertainty] %d common land cells; years used: %s\n", n, paste(names(used), sapply(used, length), collapse = "; ")))
get_cv <- function(scn, y) { cv <- readRDS(cache_file(scn, y)); cv[match(cells, cv$cell), ] }

all_traits <- c(names(TRAITS), "Bloom")
NAT <- list(); AREA <- list(); FIELD <- list(); YEARLY <- list()
for (tn in all_traits) {
  mod <- if (tn == "Bloom") BLOOM$mod else MODS[[tn]]; lg <- tn != "Bloom" && TRAITS[[tn]]$log
  bet <- draw_betas(mod, B_DRAWS); bhat <- coef(mod)
  for (scn in SCENARIOS) for (pn in names(PERIODS)) {
    ys <- used[[paste(scn, pn)]]; if (!length(ys)) next
    S <- matrix(0, n, B_DRAWS); S0 <- numeric(n)
    for (y in ys) {
      cv <- get_cv(scn, y); nd <- if (tn == "Bloom") bloom_nd(BLOOM, cv) else make_nd(mod, cv, y)
      X <- lp_matrix(mod, nd); P <- X %*% t(bet); p0 <- drop(X %*% bhat)
      if (lg) { P <- exp(P); p0 <- exp(p0) }
      S <- S + P; S0 <- S0 + p0
      ny <- qs(apply(P, 2, wavg, w = w))
      YEARLY[[length(YEARLY) + 1]] <- data.frame(trait = tn, scenario = scn, year = y, point = wavg(p0, w), q025 = ny[1], q975 = ny[3])
      rm(X, P); gc(verbose = FALSE)
    }
    S <- S / length(ys); S0 <- S0 / length(ys)
    NAT[[tn]][[scn]][[pn]] <- list(draws = apply(S, 2, wavg, w = w), point = wavg(S0, w), n_years = length(ys))
    if (tn == "CIRG") {
      a <- list()
      for (t in THR_GE) a[[sprintf("ge%.1f", t)]] <- list(draws = apply(S >= t, 2, wshare, w = w), point = wshare(S0 >= t, w))
      for (t in THR_LT) a[[sprintf("lt%.1f", t)]] <- list(draws = apply(S < t, 2, wshare, w = w),  point = wshare(S0 < t, w))
      AREA[[scn]][[pn]] <- a
      rq <- t(apply(S, 1, stats::quantile, probs = c(.025, .975), na.rm = TRUE, names = FALSE))
      FIELD[[scn]][[pn]] <- data.frame(ref, CIRG = S0, CIRG_q025 = rq[, 1], CIRG_q975 = rq[, 2], share_draws_ge1.6 = rowMeans(S >= 1.6))
    }
    cat(sprintf("  %s %s %s: %d years, national mean %.4g (95%% interval %.4g to %.4g)\n", tn, scn, pn, length(ys),
                NAT[[tn]][[scn]][[pn]]$point, qs(NAT[[tn]][[scn]][[pn]]$draws)[1], qs(NAT[[tn]][[scn]][[pn]]$draws)[3]))
    rm(S); gc(verbose = FALSE)
  }
}
# harvest date = full bloom + growing day length (draws paired by index, as in the August analysis)
for (scn in SCENARIOS) for (pn in names(PERIODS)) if (!is.null(NAT$Bloom[[scn]][[pn]]) && !is.null(NAT$GDL[[scn]][[pn]]))
  NAT$Harvest[[scn]][[pn]] <- list(draws = NAT$Bloom[[scn]][[pn]]$draws + NAT$GDL[[scn]][[pn]]$draws,
                                   point = NAT$Bloom[[scn]][[pn]]$point + NAT$GDL[[scn]][[pn]]$point, n_years = NAT$GDL[[scn]][[pn]]$n_years)

p1 <- names(PERIODS)[1]; p4 <- names(PERIODS)[length(PERIODS)]
means <- list(); chg <- list()
for (tn in names(NAT)) for (scn in names(NAT[[tn]])) {
  g <- NAT[[tn]][[scn]]
  for (pn in names(g)) means[[length(means) + 1]] <- data.frame(trait = tn, scenario = scn, period = pn, n_years = g[[pn]]$n_years, point = g[[pn]]$point,
                                                                q025 = qs(g[[pn]]$draws)[1], q50 = qs(g[[pn]]$draws)[2], q975 = qs(g[[pn]]$draws)[3])
  if (is.null(g[[p1]]) || is.null(g[[p4]])) next
  d <- g[[p4]]$draws - g[[p1]]$draws; p <- 100 * (g[[p4]]$draws / g[[p1]]$draws - 1)
  chg[[length(chg) + 1]] <- data.frame(trait = tn, scenario = scn, n_years_base = g[[p1]]$n_years, n_years_end = g[[p4]]$n_years,
    change_point = g[[p4]]$point - g[[p1]]$point, change_q025 = qs(d)[1], change_q50 = qs(d)[2], change_q975 = qs(d)[3],
    pct_point = 100 * (g[[p4]]$point / g[[p1]]$point - 1), pct_q025 = qs(p)[1], pct_q50 = qs(p)[2], pct_q975 = qs(p)[3],
    share_draws_decrease_pct = 100 * mean(d < 0), share_draws_increase_pct = 100 * mean(d > 0))
}
write.csv(do.call(rbind, means), file.path(RES_DIR, "unc20_period_means.csv"), row.names = FALSE)
write.csv(do.call(rbind, chg),   file.path(RES_DIR, "unc20_change.csv"), row.names = FALSE)
write.csv(do.call(rbind, YEARLY), file.path(RES_DIR, "unc20_yearly_national.csv"), row.names = FALSE)

area <- list(); achg <- list()
for (scn in names(AREA)) {
  for (pn in names(AREA[[scn]])) for (k in names(AREA[[scn]][[pn]])) { a <- AREA[[scn]][[pn]][[k]]
    area[[length(area) + 1]] <- data.frame(scenario = scn, period = pn, level = k, point = a$point, q025 = qs(a$draws)[1], q50 = qs(a$draws)[2], q975 = qs(a$draws)[3]) }
  if (is.null(AREA[[scn]][[p1]]) || is.null(AREA[[scn]][[p4]])) next
  for (k in names(AREA[[scn]][[p1]])) { a <- AREA[[scn]][[p1]][[k]]; z <- AREA[[scn]][[p4]][[k]]
    dpp <- z$draws - a$draws                                   # change in percentage points of the land area
    is_ge <- grepl("^ge", k) && a$point > 0
    rel <- if (is_ge) 100 * (1 - z$draws / a$draws) else rep(NA_real_, length(dpp)); rel[!is.finite(rel)] <- NA
    achg[[length(achg) + 1]] <- data.frame(scenario = scn, level = k, base_point = a$point, end_point = z$point,
      change_pp_point = z$point - a$point, change_pp_q025 = qs(dpp)[1], change_pp_q50 = qs(dpp)[2], change_pp_q975 = qs(dpp)[3],
      contraction_pct_point = if (is_ge) 100 * (1 - z$point / a$point) else NA, contraction_pct_q025 = qs(rel)[1], contraction_pct_q50 = qs(rel)[2], contraction_pct_q975 = qs(rel)[3],
      share_draws_area_smaller_pct = 100 * mean(z$draws < a$draws), share_draws_area_larger_pct = 100 * mean(z$draws > a$draws)) }
}
write.csv(do.call(rbind, area), file.path(RES_DIR, "unc20_cirg_area.csv"), row.names = FALSE)
if (length(achg)) write.csv(do.call(rbind, achg), file.path(RES_DIR, "unc20_cirg_area_change.csv"), row.names = FALSE)

## ---- calibrated-range mask on the period-mean covariates ------------------------------------
bycov <- list(); msk <- list()
for (tn in names(TRAITS)) {
  mod <- MODS[[tn]]; stb <- summary(mod)$s.table; tms <- model_terms(mod); tms <- setdiff(tms, c("Year", "heavy_rain_days"))
  edf <- sapply(tms, function(v) { i <- grep(paste0("^s\\(", v, "\\)$"), rownames(stb)); if (length(i)) stb[i[1], "edf"] else NA })
  rng <- sapply(tms, function(v) range(mod$model[[v]], na.rm = TRUE))
  for (scn in SCENARIOS) for (pn in names(PERIODS)) {
    ys <- used[[paste(scn, pn)]]; if (!length(ys)) next
    acc <- matrix(0, n, length(tms), dimnames = list(NULL, tms))
    for (y in ys) { nd <- make_nd(mod, get_cv(scn, y), y); acc <- acc + as.matrix(nd[, tms, drop = FALSE]) }
    acc <- acc / length(ys)
    below <- sweep(acc, 2, rng[1, ], `<`); above <- sweep(acc, 2, rng[2, ], `>`)
    for (v in tms) bycov[[length(bycov) + 1]] <- data.frame(trait = tn, term = v, edf = edf[[v]], scenario = scn, period = pn, n_years = length(ys),
        cal_min = rng[1, v], cal_max = rng[2, v], pct_below = wshare(below[, v], w), pct_above = wshare(above[, v], w), pct_outside = wshare(below[, v] | above[, v], w))
    if (tn == "CIRG") {
      act <- tms[is.finite(edf) & edf > 0.05]
      inr <- rowSums(below[, act, drop = FALSE] | above[, act, drop = FALSE]) == 0
      f <- FIELD[[scn]][[pn]]; f$in_range <- inr; FIELD[[scn]][[pn]] <- f
      r <- data.frame(scenario = scn, period = pn, n_years = length(ys), active_covariates = paste(act, collapse = " + "), land_in_range_pct = wshare(inr, w),
                      land_pred_above_obs_max_pct = wshare(f$CIRG > max(mod$model[[1]], na.rm = TRUE), w), max_pred = max(f$CIRG[w > 0], na.rm = TRUE))
      for (t in THR_GE) { r[[sprintf("ge%.1f_all_pct", t)]] <- wshare(f$CIRG >= t, w); r[[sprintf("ge%.1f_in_range_pct_of_land", t)]] <- wshare(f$CIRG >= t & inr, w)
                          r[[sprintf("ge%.1f_share_in_range_pct", t)]] <- 100 * sum(w[f$CIRG >= t & inr]) / sum(w[f$CIRG >= t]) }
      for (t in THR_LT) { r[[sprintf("lt%.1f_all_pct", t)]] <- wshare(f$CIRG < t, w); r[[sprintf("lt%.1f_in_range_pct_of_land", t)]] <- wshare(f$CIRG < t & inr, w) }
      msk[[length(msk) + 1]] <- r
    }
  }
}
write.csv(do.call(rbind, bycov), file.path(RES_DIR, "mask20_by_covariate.csv"), row.names = FALSE)
write.csv(do.call(rbind, msk),   file.path(RES_DIR, "mask20_cirg.csv"), row.names = FALSE)
saveRDS(FIELD, file.path(RES_DIR, "cirg_period_fields.rds"))
cat("\n=== 20-year change, 95% simulation interval ===\n"); print(do.call(rbind, chg)[, c("trait", "scenario", "n_years_base", "n_years_end", "pct_point", "pct_q025", "pct_q975", "change_point", "change_q025", "change_q975", "share_draws_decrease_pct")], digits = 3, row.names = FALSE)
if (length(achg)) { cat("\n=== CIRG area (% of land): change between periods ===\n"); print(do.call(rbind, achg)[, c("scenario", "level", "base_point", "end_point", "change_pp_q025", "change_pp_q975", "contraction_pct_point", "contraction_pct_q025", "contraction_pct_q975", "share_draws_area_smaller_pct")], digits = 3, row.names = FALSE) }
cat("\n=== CIRG calibrated-range mask ===\n"); print(do.call(rbind, msk)[, 1:7], digits = 3, row.names = FALSE)
