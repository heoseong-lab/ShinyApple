# Revision R1 (December 2026)

Scripts added for the first revision of the manuscript (MDPI *Agriculture*,
agriculture-4706827). The scripts of the submitted version are unchanged and
remain in `analysis/traits`, `analysis/figures` and `analysis/validation`.

Paths point to the author's project tree. The R scripts read their folders from
environment variables (`APPLE_BASE`, `APPLE_NC_BASE` and others, with defaults
on the `H:` drive); the Python scripts hold their paths in constants at the top
of each file. Adjust them before running.

## netcdf_analyses/

Analyses that read the daily scenario files (NetCDF) of the Korea
Meteorological Administration directly. Requires R with `terra`, `mgcv` and
`MASS`. Start with `run_all.bat`, or `Rscript R/run_all.R`.

| File | Content | Reviewer 1 |
|---|---|---|
| `R/00_engine.R` | Shared engine: reads the daily layers of one scenario-year into land-cell matrices, computes every covariate of the trait models over windows that are fixed on the calendar or differ by grid cell, and loads the fitted models | |
| `R/01_manifest.R` | Manifest of all NetCDF files with their sizes; flags missing files and files of unexpected size (`nc_manifest.csv`, `nc_manifest_problems.csv`) | Comments 19, 30 |
| `R/02_process_years.R` | (A) Covariate cache with calendar-fixed windows. (B) Phenology-following windows: full bloom and harvest are predicted for each grid cell and all covariates are recomputed over the cell's own windows (`dynamic_windows_*.csv`; Table S12) | Comment 16 |
| `R/03_uncertainty_20yr.R` | Parameter uncertainty of the 20-year period means by posterior simulation, land area by color-index level with intervals, and the calibrated-range mask (`unc20_*.csv`, `mask20_*.csv`, `cirg_period_fields.rds`; Tables S10 and S13, Figures S3 and S4, Data S2 and the 20-year rows of Data S1) | Comments 1, 23, 24, 27 |
| `R/run_all.R`, `run_all.bat` | Run the three steps in order. Options: `APPLE_SCENARIOS` (default `SSP126,SSP585`), `APPLE_YEARS`, `APPLE_B` (number of draws, default 200), `APPLE_STEPS` | |
| `run_b3.bat` | Repeats steps 2 and 3 after the gap-filling below | Comment 19 |
| `nc_filled/fill_tamax_ssp126.py`, `nc_filled/nc3.py` | Gap-filling of the SSP1-2.6 daily maximum temperature of 2039 (file truncated after November 19) and 2040 (file missing): the excess of the daily maximum over the daily mean on the same calendar date of the nearest year with data is added to the daily mean of the year itself | Comment 19 |
| `nc_filled/fill_log.txt` | Check of the procedure on a complete year (2038) | Comment 19 |
| `manifest/nc_manifest.csv`, `manifest/nc_manifest_problems.csv` | Output of `R/01_manifest.R`: the 1,287 scenario files with their sizes, and the two files of SSP1-2.6 that were unusable as received. File names and sizes only | Comments 19, 30 |

## cross_validation/

| File | Content |
|---|---|
| `nested_cv_manuscript.R` | Nested leave-one-site-out and leave-one-year-out cross-validation of the model-building pipeline for all traits (Table 1; Reviewer 1, Comments 22 and 28). Outlier screening, covariate screening and selection, and the choice between the baseline and the spatial formulation are repeated inside each training fold. Harvest date is evaluated as full bloom plus growing day length |

## weather_stations/

Identification of the weather stations behind the calibration covariates
(Table S5; Reviewer 1, Comment 5). Python 3 standard library and `curl`.

| File | Content |
|---|---|
| `get_kma_station_info.py` | Downloads the station metadata lists (ASOS, AAOS, AWS) from the KMA Open MET Data Portal |
| `nearest_stations.py` | Nearest stations to the eight calibration sites (great-circle distance) |
| `match_stations.py`, `match_all.py` | Identify the synoptic station behind each site series of the calibration weather table by comparing daily temperature and precipitation with the public daily records |
| `verify_stations.py` | Verifies the identified stations over one month of every year of 2017-2025 and writes the summary table |
| `fetch_nearest_daily.py` | Daily records (April to October, 2017-2025) of the synoptic stations nearest the sites |
| `compare_nearest.py`, `compare_nearest_gs.py`, `site_contrast.py` | Differences between the series used for calibration and the nearest synoptic station (growing season, day of year 112-302; coloring period, day of year 262-302) |
| `check_filled_days.py` | Days on which the calibration table holds filled values |

## farmmap/

Farmland mask (Table S16; Reviewer 1, Comment 20). Requires Python with
`numpy`, `pyproj` and `rasterio`.

| File | Content |
|---|---|
| `farmmap_grid.py` | Sums the parcel areas of the national Farm Map (paddy, upland field, orchard, facility) by 0.01-degree grid cell and joins them with the color-index rasters |
| `farmmap_stats.py` | Summary statistics of the gridded areas |

## figures/

| Folder | Content |
|---|---|
| `R1_20261204/` | Figures 1, 2 and 5 of the revised manuscript. The scripts are those of `analysis/figures` (`v4_00_setup.R`, `v4_02_fig1.R`, `v4_03_fig2.R`, `fig5_area_trends.R`) with the folder paths replaced by environment variables. `run_figs_R1.bat` redraws Figures 1, 2, 3 and 5 |
| `Fig3_Composite_R1/` | Figure 3 of the revised manuscript: panel b uses the 62 valid site-years (the invalid color record of Chungju 2024 is excluded), and the L/D ratio is recomputed as longitudinal over transverse diameter. `fig3_pca_stability_R1.R` gives the stability of the principal component analysis (Table S9; Reviewer 1, Comment 26) |

## Not included

See `analysis/REPRODUCE.md` for the order of all steps. The inputs of these scripts are not in the repository: the KMA scenario files,
the digital elevation model, the administrative boundaries, the Farm Map
archives, the daily weather table and the fitted model objects. The result
files written by these scripts are not part of this folder either.
