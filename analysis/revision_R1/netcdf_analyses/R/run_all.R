# =====================================================================
# run_all.R  Runs the three steps in order and writes results/run_log.txt
# Start it with run_all.bat (double-click) or:  Rscript R/run_all.R
# =====================================================================
args <- commandArgs(FALSE); here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args, value = TRUE)[1]), winslash = "/"))
source(file.path(here, "00_engine.R"), encoding = "UTF-8")
log_con <- file(file.path(RES_DIR, "run_log.txt"), open = "at"); sink(log_con, split = TRUE)
cat("\n==== run started", format(Sys.time()), "====\n")
cat("scenarios:", paste(SCENARIOS, collapse = ", "), "| years:", length(YEARS), "| terra", as.character(packageVersion("terra")), "| R", R.version.string, "\n")
steps <- Sys.getenv("APPLE_STEPS", "1,2,3"); steps <- trimws(strsplit(steps, ",")[[1]])
run_step <- function(k, file) if (k %in% steps) {
  t0 <- Sys.time(); cat("\n---- step", k, ":", file, "----\n")
  r <- try(source(file.path(here, file), encoding = "UTF-8"), silent = TRUE)
  if (inherits(r, "try-error")) cat("!! step", k, "stopped:", conditionMessage(attr(r, "condition")), "\n")
  cat(sprintf("---- step %s finished in %.1f min ----\n", k, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
run_step("1", "01_manifest.R")
run_step("2", "02_process_years.R")
run_step("3", "03_uncertainty_20yr.R")
cat("\n==== run finished", format(Sys.time()), "====\n"); cat("Results are in:", RES_DIR, "\n")
writeLines(format(Sys.time()), file.path(RES_DIR, "FINISHED.txt"))
sink(); close(log_con)
