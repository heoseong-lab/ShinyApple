# =====================================================================
# 00_engine.R  (2026-12-01)  Shared engine for the reviewer-response runs
# ---------------------------------------------------------------------
# Paths default to the H: drive. Override with the environment variables
# APPLE_BASE (project folder) and APPLE_NC_BASE (folder that holds
# SSP1-26, SSP2-45, SSP3-70, SSP5-85).
# Daily NetCDF layers are read once per scenario-year into land-cell
# matrices; every covariate of the trait models is then computed over
# windows that may be fixed on the calendar or differ by grid cell.
# Covariate names and window rules are those of
# Review_response_20260825/00_covariate_engine_review.R.
# =====================================================================
suppressMessages({ library(terra); library(mgcv); library(MASS) })
options(stringsAsFactors = FALSE, warn = 1)

BASE    <- Sys.getenv("APPLE_BASE",    "H:/Climate_change_20260824")
NC_BASE <- Sys.getenv("APPLE_NC_BASE", "H:")
OUTDIR  <- file.path(BASE, "Review_response_20261201")
CACHE_DIR <- file.path(OUTDIR, "cov_cache_all")
DYN_DIR   <- file.path(OUTDIR, "dynamic_windows")
RES_DIR   <- file.path(OUTDIR, "results")
for (d in c(CACHE_DIR, DYN_DIR, RES_DIR)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

SSP_DIRS <- c(SSP126 = "SSP1-26", SSP245 = "SSP2-45", SSP370 = "SSP3-70", SSP585 = "SSP5-85")
env_vec <- function(name, default) {
  v <- Sys.getenv(name, ""); if (!nzchar(v)) return(default)
  trimws(strsplit(v, ",")[[1]])
}
SCENARIOS <- env_vec("APPLE_SCENARIOS", c("SSP126", "SSP585"))
SAMPLE_YEARS <- c(2025, 2035, 2085, 2095)
PERIODS <- list("2021-2040" = 2021:2040, "2081-2100" = 2081:2100)
YEARS <- as.integer(env_vec("APPLE_YEARS", c(SAMPLE_YEARS, setdiff(unlist(PERIODS), SAMPLE_YEARS))))
LAT_MAINLAND <- 33.9          # cells south of this latitude (Jeju) are excluded from national statistics
B_DRAWS <- as.integer(Sys.getenv("APPLE_B", "200"))

## ---- window anchors (identical to the projection pipeline) ----------
.ap <- read.csv(file.path(BASE, "00_Common", "apple_fruit_quality.csv"), check.names = FALSE)
names(.ap) <- make.names(names(.ap))
NAT_FB <- round(mean(as.integer(format(as.Date(.ap$Full.bloom),    "%j")), na.rm = TRUE))
NAT_RP <- round(mean(as.integer(format(as.Date(.ap$Ripening.date), "%j")), na.rm = TRUE))
PRE_DOY <- c(32L, 100L)       # forcing window of the bloom model
T_BASE_GDD <- 10; T_BASE_BLOOM <- 5; CHILL_BASE <- 7.2
message(sprintf("[engine] BASE = %s ; NC_BASE = %s ; bloom DOY %d, ripening DOY %d", BASE, NC_BASE, NAT_FB, NAT_RP))

## ---- NetCDF lookup ----------------------------------------------------
.nc_list <- new.env()
nc_files <- function(scn) {
  if (!is.null(.nc_list[[scn]])) return(.nc_list[[scn]])
  d <- file.path(NC_BASE, SSP_DIRS[[scn]])
  if (!dir.exists(d)) stop("Scenario folder not found: ", d)
  fs <- list.files(d, pattern = "\\.nc$", recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  assign(scn, fs, envir = .nc_list); fs
}
find_nc <- function(scn, var, yr) {
  fs <- nc_files(scn)
  fs <- fs[grepl(paste0("_", var, "_gridraw_"), basename(fs), ignore.case = TRUE)]
  if (!length(fs)) stop("No NetCDF for ", var, " in ", scn)
  y1 <- suppressWarnings(as.integer(sub(".*_(\\d{4})\\.nc$", "\\1", basename(fs))))
  rng <- grepl("\\d{4}_\\d{4}\\.nc$", basename(fs))
  hit <- which(!rng & !is.na(y1) & y1 == yr)
  if (length(hit)) {
    sz <- file.size(fs[!rng]); f <- fs[hit[1]]
    if (is.finite(file.size(f)) && file.size(f) < 0.98 * stats::median(sz, na.rm = TRUE))
      stop(sprintf("File looks truncated (%.0f of about %.0f bytes): %s", file.size(f), stats::median(sz, na.rm = TRUE), f))
    return(list(file = f, mode = "yearly"))
  }
  r2 <- regmatches(basename(fs), regexpr("\\d{4}_\\d{4}(?=\\.nc$)", basename(fs), perl = TRUE))
  ok <- which(rng)[vapply(r2, function(r) { p <- as.integer(strsplit(r, "_")[[1]]); yr >= p[1] && yr <= p[2] }, logical(1))]
  if (!length(ok)) stop("No file for year ", yr, ": ", var, " (", scn, ")")
  list(file = fs[ok[1]], mode = "range")
}
## ---- gap-filled files take precedence (B3: SSP1-2.6 TAMAX 2039 and 2040; see nc_filled/fill_log.txt) ----
NC_OVERRIDE <- Sys.getenv("APPLE_NC_OVERRIDE", file.path(dirname(RES_DIR), "nc_filled"))
find_nc_source <- find_nc
find_nc <- function(scn, var, yr) {
  if (dir.exists(NC_OVERRIDE)) {
    fo <- list.files(NC_OVERRIDE, pattern = sprintf("_%s_.*_%s_gridraw_.*_%d\\.nc$", scn, var, yr), full.names = TRUE, ignore.case = TRUE)
    if (length(fo)) { cat("  using gap-filled file:", basename(fo[1]), "\n"); return(list(file = fo[1], mode = "yearly")) }
  }
  find_nc_source(scn, var, yr)
}
read_daily <- function(scn, var, yr) {
  f <- find_nc(scn, var, yr); r <- rast(f$file)
  if (f$mode == "range") {
    tt <- terra::time(r)
    if (is.null(tt) || all(is.na(tt))) stop("No time metadata in ", f$file)
    r <- r[[which(format(as.Date(tt), "%Y") == as.character(yr))]]
  }
  n_exp <- if ((yr %% 4 == 0 & yr %% 100 != 0) | yr %% 400 == 0) 366L else 365L
  if (!nlyr(r) %in% c(365L, 366L, 360L)) stop(sprintf("%s %s %d: %d layers (expected %d) - file incomplete?", scn, var, yr, nlyr(r), n_exp))
  r
}
read_monthly12 <- function(scn, yr) {
  f <- find_nc(scn, "RN", yr); r <- rast(f$file); tt <- terra::time(r)
  if (!is.null(tt) && !all(is.na(tt))) {
    idx <- which(format(as.Date(tt), "%Y") == as.character(yr))
    idx <- idx[order(as.integer(format(as.Date(tt[idx]), "%m")))]
  } else idx <- (yr - 2021) * 12 + 1:12
  if (length(idx) != 12 || max(idx) > nlyr(r)) stop("Monthly precipitation index failed for ", yr)
  r[[idx]]
}
# land-cell matrix (cells x layers), read in row blocks to limit memory
read_matrix <- function(r, land) {
  nr <- nrow(r); nc <- ncol(r); nl <- nlyr(r)
  out <- matrix(NA_real_, sum(land), nl)
  readStart(r); on.exit(readStop(r))
  bs <- 50L; pos <- 0L
  for (r0 in seq(1L, nr, by = bs)) {
    nb <- min(bs, nr - r0 + 1L)
    idx <- land[((r0 - 1L) * nc + 1L):((r0 - 1L + nb) * nc)]
    k <- sum(idx); if (!k) next
    v <- readValues(r, row = r0, nrows = nb, col = 1, ncols = nc, mat = TRUE)
    out[pos + seq_len(k), ] <- v[idx, , drop = FALSE]; pos <- pos + k
  }
  out
}

## ---- static layers (lon, lat, elevation) -------------------------------
static_layers <- function(template) {
  cand <- c(file.path(CACHE_DIR, "static_layers.rds"),
            file.path(BASE, "Review_response_20260825", "cov_cache", "static_layers.rds"))
  for (p in cand) if (file.exists(p)) { st <- readRDS(p); if (nrow(st) == ncell(template)) return(st) }
  message("[engine] building static layers from the DEM ...")
  dem <- rast(file.path(BASE, "00_Common", "Korea90m_GRS80.img"))
  elev <- resample(project(dem, crs(template)), template, method = "bilinear")
  xy <- crds(template, df = TRUE, na.rm = FALSE)
  ll <- as.data.frame(project(as.matrix(xy), from = crs(template), to = "EPSG:4326")); names(ll) <- c("lon", "lat")
  st <- cbind(ll, elevation = values(elev)[, 1]); saveRDS(st, cand[1]); st
}

## ---- windowed statistics on land-cell matrices --------------------------
rcs <- function(m) { for (j in seq_len(ncol(m))[-1]) m[, j] <- m[, j] + m[, j - 1L]; m }   # row-wise cumulative sum
wsum <- function(cs, a, b) {                       # inclusive window sum; a, b scalar or one value per cell
  n <- nrow(cs); D <- ncol(cs); i <- seq_len(n)
  a <- pmax(1L, as.integer(rep_len(a, n))); b <- pmin(D, as.integer(rep_len(b, n)))
  out <- cs[cbind(i, pmax(b, 1L))]; k <- a > 1L
  out[k] <- out[k] - cs[cbind(i[k], a[k] - 1L)]
  out[b < a] <- NA_real_; out
}
wmean <- function(cs, a, b) {
  n <- nrow(cs); D <- ncol(cs)
  len <- pmin(D, as.integer(rep_len(b, n))) - pmax(1L, as.integer(rep_len(a, n))) + 1L
  wsum(cs, a, b) / len
}
# All covariates of the trait models for bloom day b and harvest (ripening) day h.
# M = list(TA, TX, TN, SI): cells x days; pr12: cells x 12 monthly precipitation totals.
covs_windows <- function(M, b, h, pr12) {
  n <- nrow(M$TA); b <- as.integer(rep_len(b, n)); h <- as.integer(rep_len(h, n)); o <- list()
  cs <- rcs(M$TA)
  o$avg_temp <- wmean(cs, b, h);            o$col_avg_temp   <- wmean(cs, h - 40L, h)
  o$early_avg_temp <- wmean(cs, b + 1L, b + 60L); o$late_avg_temp <- wmean(cs, h - 60L, h)
  o$pre_avg_temp <- wmean(cs, PRE_DOY[1], PRE_DOY[2])
  cs <- rcs(pmax(M$TA - T_BASE_GDD, 0)); o$gdd <- wsum(cs, b, h); o$gdd_post_bloom_60d <- wsum(cs, b, b + 60L)
  cs <- rcs(pmax(CHILL_BASE - M$TA, 0)); o$chill_units <- wsum(cs, 1L, b - 1L)
  cs <- rcs(M$TX); o$max_temp <- wmean(cs, b, h); o$pre_max_temp <- wmean(cs, PRE_DOY[1], PRE_DOY[2])
  cs <- rcs((M$TX > 30) * 1); o$heat_days_30 <- wsum(cs, b, h)
  cs <- rcs((M$TX > 33) * 1); o$heat_days_33 <- wsum(cs, b, h)
  cs <- rcs(M$TN)
  o$min_temp <- wmean(cs, b, h);            o$col_min_temp   <- wmean(cs, h - 40L, h)
  o$early_min_temp <- wmean(cs, b + 1L, b + 60L); o$late_min_temp <- wmean(cs, h - 60L, h)
  o$pre_min_temp <- wmean(cs, PRE_DOY[1], PRE_DOY[2])
  cs <- rcs((M$TN < 15) * 1); o$cool_night_days <- wsum(cs, h - 40L, h)
  dtr <- M$TX - M$TN; cs <- rcs(dtr)
  o$temp_range <- wmean(cs, b, h);          o$col_temp_range <- wmean(cs, h - 40L, h)
  o$early_temp_range <- wmean(cs, b + 1L, b + 60L); o$late_temp_range <- wmean(cs, h - 60L, h)
  cs <- rcs(dtr * M$SI); o$col_range_x_solar <- wmean(cs, h - 40L, h); rm(dtr)
  cs <- rcs(M$SI)
  o$solar_radiation <- wmean(cs, b, h);     o$col_solar   <- wmean(cs, h - 40L, h)
  o$early_solar <- wmean(cs, b + 1L, b + 60L); o$late_solar <- wmean(cs, h - 60L, h)
  o$pre_solar <- wmean(cs, PRE_DOY[1], PRE_DOY[2])
  cs <- rcs(pmax((M$TX + M$TN) / 2 - T_BASE_BLOOM, 0)); o$pre_gdd <- wsum(cs, PRE_DOY[1], PRE_DOY[2])
  cs <- rcs(pr12); o$precipitation_sum <- wsum(cs, floor(b / 30.5) + 1, floor(h / 30.5) + 1)
  o$dtr_growth <- o$temp_range
  as.data.frame(o)
}
# Read one scenario-year: land mask, daily matrices, monthly precipitation, static layers
load_year <- function(scn, yr) {
  ta <- read_daily(scn, "TA", yr); st <- static_layers(ta)
  land <- is.finite(values(ta[[1]], mat = FALSE)) & is.finite(st$elevation)
  M <- list(TA = read_matrix(ta, land))
  for (v in c("TAMAX", "TAMIN", "SI")) {
    r <- read_daily(scn, v, yr)
    if (ncell(r) != ncell(ta) || nlyr(r) != nlyr(ta)) stop(sprintf("%s %d: %s has %d layers, TA has %d", scn, yr, v, nlyr(r), nlyr(ta)))
    M[[c(TAMAX = "TX", TAMIN = "TN", SI = "SI")[[v]]]] <- read_matrix(r, land)
  }
  for (v in names(M)) if (anyNA(M[[v]])) stop(sprintf("%s %d: missing values in %s over land cells - file incomplete?", scn, yr, v))
  pr <- read_monthly12(scn, yr); if (ncell(pr) != ncell(ta)) stop("precipitation grid differs from the temperature grid")
  st <- st[land, , drop = FALSE]; st$cell <- which(land)
  list(M = M, pr12 = read_matrix(pr, land), st = st, D = nlyr(ta))
}

## ---- models -------------------------------------------------------------
TRAITS <- list(
  CIRG     = list(folder = "04_CIRG",     rds = "best_cirg_model_gamm.rds",       log = FALSE),
  SSC      = list(folder = "05_SSC",      rds = "best_sugar_model_gamm.rds",      log = FALSE),
  Acidity  = list(folder = "06_Acidity",  rds = "best_acidity_model_gamm.rds",    log = FALSE),
  Firmness = list(folder = "07_Firmness", rds = "best_firmness_model_gamm.rds",   log = FALSE),
  LD       = list(folder = "08_LD_ratio", rds = "best_ld_ratio_model_gamm.rds",   log = FALSE),
  GDL      = list(folder = "02_GDL",      rds = "best_log_gdl_model_gamm_v4.rds", log = TRUE))
load_gam <- function(tr) { m <- readRDS(file.path(BASE, tr$folder, tr$rds)); if (is.list(m) && !is.null(m$gam)) m <- m$gam; m }
ALIASES <- c(precipitation = "precipitation_sum", hot_days = "heat_days_33", extreme_heat_days = "heat_days_33",
             solar = "solar_radiation", dtr_growth = "temp_range")
model_terms <- function(mod) setdiff(unique(unlist(lapply(mod$smooth, function(s) s$term))), c("lon", "lat", "Region"))
make_nd <- function(mod, cv, yr) {
  nd <- cv
  for (tm in model_terms(mod)) {
    if (tm %in% names(nd)) next
    if (tm %in% names(ALIASES) && ALIASES[[tm]] %in% names(nd)) { nd[[tm]] <- nd[[ALIASES[[tm]]]]; next }
    if (tm == "heavy_rain_days") { nd[[tm]] <- 0; next }          # as in the projections
    if (tm == "Year") { nd[[tm]] <- yr; next }
    stop("term missing from newdata: ", tm)
  }
  lev <- levels(mod$model$Region); nd$Region <- factor(lev[1], levels = lev); nd
}
re_cols <- function(mod) unlist(lapply(mod$smooth, function(s) if (s$label == "s(Region)") s$first.para:s$last.para else NULL))
lp_matrix <- function(mod, nd) { X <- predict(mod, newdata = nd, type = "lpmatrix"); rc <- re_cols(mod); if (length(rc)) X[, rc] <- 0; X }
pred_point <- function(mod, nd, log_back = FALSE) { p <- drop(lp_matrix(mod, nd) %*% coef(mod)); if (log_back) exp(p) else p }
draw_betas <- function(mod, B) { V <- tryCatch(vcov(mod, unconditional = TRUE), error = function(e) vcov(mod)); MASS::mvrnorm(B, coef(mod), V) }

# Full-bloom model: refitted from the calibration data (no stored object), as in 02_projection_uncertainty.R
fit_bloom <- function() {
  ap <- .ap; ap$Full.bloom <- as.Date(ap$Full.bloom)
  ap$Year <- as.integer(format(ap$Full.bloom, "%Y")); ap$Bloom_DOY <- as.integer(format(ap$Full.bloom, "%j"))
  ap <- ap[!is.na(ap$Bloom_DOY), c("Region", "Year", "Bloom_DOY")]
  w <- read.csv(file.path(BASE, "00_Common", "weather_data_all_v4.csv")); w$date <- as.Date(w$date)
  w$Year <- as.integer(format(w$date, "%Y")); w$DOY <- as.integer(format(w$date, "%j"))
  w <- w[w$DOY >= PRE_DOY[1] & w$DOY <= PRE_DOY[2], ]
  w$g <- pmax((w$max_temp + w$min_temp) / 2 - T_BASE_BLOOM, 0)
  key <- interaction(w$Region, w$Year, drop = TRUE)
  pre <- data.frame(Region = tapply(as.character(w$Region), key, `[`, 1), Year = tapply(w$Year, key, `[`, 1),
                    pre_avg_temp = tapply(w$avg_temp, key, mean, na.rm = TRUE), pre_max_temp = tapply(w$max_temp, key, mean, na.rm = TRUE),
                    pre_min_temp = tapply(w$min_temp, key, mean, na.rm = TRUE), pre_gdd = tapply(w$g, key, sum, na.rm = TRUE),
                    pre_solar = tapply(w$solar_radiation, key, mean, na.rm = TRUE))
  regions <- data.frame(
    Region = c("Gunwi", "Cheongsong", "Yeongju", "Jangsu", "Geochang", "Chungju", "Pocheon", "Hwaseong"),
    lon = c(128.57, 129.16, 128.62, 127.52, 127.91, 127.99, 127.20, 126.82),
    lat = c(36.24, 36.43, 36.81, 35.65, 35.67, 36.97, 38.11, 37.20),
    elevation = c(80.7, 635.5, 135.5, 418.7, 220.4, 147.6, 216.8, 45.7))
  md <- merge(merge(ap, pre, by = c("Region", "Year")), regions, by = "Region"); md <- md[stats::complete.cases(md), ]
  vars <- c("pre_avg_temp", "pre_max_temp", "pre_min_temp", "pre_gdd", "pre_solar", "elevation")
  sc <- lapply(md[vars], function(v) c(mu = mean(v), sd = sd(v)))
  for (v in vars) md[[v]] <- (md[[v]] - sc[[v]]["mu"]) / sc[[v]]["sd"]
  md$Region <- factor(md$Region)
  f <- as.formula(paste0("Bloom_DOY ~ ", paste0("s(", vars, ", k = 4)", collapse = " + "), " + s(lon, lat, k = 8) + s(Region, bs = 're')"))
  list(mod = gam(f, data = md, method = "REML", select = TRUE), scale = sc, vars = vars, n = nrow(md))
}
bloom_nd <- function(bf, cv) {
  nd <- cv; for (v in bf$vars) nd[[v]] <- (cv[[v]] - bf$scale[[v]]["mu"]) / bf$scale[[v]]["sd"]
  lev <- levels(bf$mod$model$Region); nd$Region <- factor(lev[1], levels = lev); nd
}

## ---- national statistics ---------------------------------------------------
nat_w <- function(lat) ifelse(lat >= LAT_MAINLAND, cos(lat * pi / 180), 0)
wavg <- function(x, w) { k <- is.finite(x) & w > 0; sum(x[k] * w[k]) / sum(w[k]) }
wshare <- function(cond, w) { k <- !is.na(cond) & w > 0; 100 * sum(w[k & cond]) / sum(w[k]) }
cache_file <- function(scn, yr) file.path(CACHE_DIR, sprintf("cov_%s_%d.rds", scn, yr))
dyn_file   <- function(scn, yr) file.path(DYN_DIR,   sprintf("dyn_%s_%d.rds", scn, yr))
upsert_csv <- function(row, path, keys) {
  if (file.exists(path)) {
    old <- read.csv(path, check.names = FALSE)
    same <- Reduce(`&`, lapply(keys, function(k) as.character(old[[k]]) == as.character(row[[k]][1])))
    old <- old[!same, , drop = FALSE]
    for (nm in setdiff(names(row), names(old))) old[[nm]] <- rep(NA, nrow(old))
    for (nm in setdiff(names(old), names(row))) row[[nm]] <- NA
    row <- rbind(old, row[names(old)])
  }
  write.csv(row, path, row.names = FALSE)
}
message("[engine] loaded. Output folder: ", OUTDIR)
