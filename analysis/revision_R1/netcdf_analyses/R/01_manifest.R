# =====================================================================
# 01_manifest.R  Manifest of the climate files (Reviewer 1, Comments 19 and 30)
# Lists every NetCDF file of the four scenarios with its size, and flags
# scenario-years whose daily files are missing or have an unexpected size.
# =====================================================================
if (!exists("BASE")) source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "00_engine.R"))
man <- do.call(rbind, lapply(names(SSP_DIRS), function(scn) {
  d <- file.path(NC_BASE, SSP_DIRS[[scn]]); if (!dir.exists(d)) return(NULL)
  fs <- list.files(d, pattern = "\\.nc$", recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  if (!length(fs)) return(NULL)
  bn <- basename(fs)
  data.frame(scenario = scn, variable = sub(".*_skorea_([A-Za-z0-9]+)_gridraw_.*", "\\1", bn),
             frequency = sub(".*_gridraw_([a-z]+)_.*", "\\1", bn),
             year = suppressWarnings(as.integer(ifelse(grepl("_\\d{4}_\\d{4}\\.nc$", bn), NA, sub(".*_(\\d{4})\\.nc$", "\\1", bn)))),
             file = bn, bytes = file.size(fs), modified = format(file.mtime(fs), "%Y-%m-%d"))
}))
write.csv(man, file.path(RES_DIR, "nc_manifest.csv"), row.names = FALSE)
daily <- man[man$frequency == "daily" & !is.na(man$year), ]
leap <- function(y) (y %% 4 == 0 & y %% 100 != 0) | y %% 400 == 0
prob <- list()
for (scn in unique(man$scenario)) for (v in c("TA", "TAMAX", "TAMIN", "SI")) {
  d <- daily[daily$scenario == scn & daily$variable == v, ]
  for (y in setdiff(2021:2100, d$year)) prob[[length(prob) + 1]] <- data.frame(scenario = scn, variable = v, year = y, problem = "file missing", bytes = NA, expected_bytes = NA)
  if (!nrow(d)) next
  exp_b <- ifelse(leap(d$year), stats::median(d$bytes[leap(d$year)]), stats::median(d$bytes[!leap(d$year)]))
  bad <- which(abs(d$bytes - exp_b) > 0.001 * exp_b)
  for (i in bad) prob[[length(prob) + 1]] <- data.frame(scenario = scn, variable = v, year = d$year[i], problem = "unexpected file size", bytes = d$bytes[i], expected_bytes = exp_b[i])
}
prob <- if (length(prob)) do.call(rbind, prob) else data.frame(scenario = character(), variable = character(), year = integer(), problem = character(), bytes = numeric(), expected_bytes = numeric())
write.csv(prob, file.path(RES_DIR, "nc_manifest_problems.csv"), row.names = FALSE)
cat(sprintf("[manifest] %d NetCDF files listed; %d daily scenario-year files missing or of unexpected size\n", nrow(man), nrow(prob)))
if (nrow(prob)) { print(utils::head(prob, 20), row.names = FALSE); if (nrow(prob) > 20) cat("... see nc_manifest_problems.csv for the full list\n") }
