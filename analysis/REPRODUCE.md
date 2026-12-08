# Reproduction guide

This guide describes how the maps, area statistics and validation tables of the
manuscript are regenerated from the scripts in `analysis/`. It covers the
analyses of the submitted manuscript and of the first (R1) and second (R2)
revisions.

The scripts start from the input data, which are obtained from the sources in
Section 1. The fitted model objects, the prediction rasters and the
cross-validation outputs are not stored in the repository; they are regenerated
by the scripts. The tables under `data/` belong to the Shiny application and are
those of the submitted version; the scripts in `analysis/` do not read them.

## 1. Inputs

| Input | Source | Used as |
|---|---|---|
| Fruit quality and phenology of 'Fuji' at eight sites, 2018-2025 | National Institute of Horticultural and Herbal Science, https://fruit.nihhs.go.kr | `00_Common/apple_fruit_quality.csv` |
| Daily weather records, 2017-2025 | Korea Meteorological Administration (KMA), through the Public Data Portal, https://www.data.go.kr. The stations are listed in Table S1 of the manuscript | `00_Common/weather_data_all_v4.csv` |
| SSP scenario data for South Korea at 1 km (five-model ensemble mean, 5ENSMN), SSP1-2.6, SSP2-4.5, SSP3-7.0 and SSP5-8.5, 2021-2100 | KMA Climate Information Portal, https://www.climate.go.kr | folders `SSP1-26`, `SSP2-45`, `SSP3-70`, `SSP5-85` |
| Digital elevation model of South Korea, 90 m | V-World, https://www.vworld.kr (not redistributed) | `00_Common/Korea90m_GRS80.img` |
| Administrative boundaries | Korea Standard Code Management System, https://www.code.go.kr (not redistributed) | `map/ctprvn.shp` |
| Farm Map (national farmland parcel map), archives `FARM_MAP_A.zip` and `FARM_MAP_B.zip` | V-World, https://www.vworld.kr/dtmk/dtmk_ntads_s002.do?dsId=30593 | `landcover/farmmap/` |

The scenario data are 1,287 NetCDF files (about 850 GB): for each scenario, 80
yearly files of daily mean (`TA`), maximum (`TAMAX`) and minimum (`TAMIN`)
temperature and solar radiation (`SI`), one file of monthly precipitation (`RN`)
and one file of yearly growing degree days (`GDD10`). Every file is listed with
its size in `revision_R1/netcdf_analyses/manifest/nc_manifest.csv`. Two files of
SSP1-2.6 were unusable as received (`nc_manifest_problems.csv`): the daily
maximum temperature file of 2039 was truncated and that of 2040 was missing
(see Step 2).

## 2. Software

The analyses were run with R 4.6.1 on Windows 11 with `terra` 1.9-27, `mgcv`
1.9-4, `nlme` 3.1-169, `lme4` 2.0-1 and `MASS` 7.3-65. The trait and figure
scripts also load `dplyr`, `tidyr`, `lubridate`, `readr`, `sf`, `MuMIn`, `caret`,
`ggplot2`, `patchwork`, `cowplot`, `ggrepel`, `ggnewscale`, `stringr`, `scales` and
`ragg`. The Python
scripts need Python 3 with `numpy`; the farmland scripts also need `pyproj` and
`rasterio`.

Paths in the scripts point to the author's project tree. The scripts of the
revision read their folders from environment variables (`APPLE_BASE`,
`APPLE_NC_BASE` and others); in the other scripts the path lines at the top
must be edited.

## 3. Steps

### Step 1. Trait models and annual prediction rasters (`traits/`)

Each trait script reads the two raw tables, builds the covariate table of the
trait, fits the generalized additive mixed model, saves the fitted model
object, and projects the model onto the scenario grids. The projection writes
one GeoTIFF per scenario and year (4 scenarios x 80 years = 320 rasters per
trait) into `predicted_rasters/`, together with tables of yearly national
statistics and of yearly values at the eight sites.

Order: `01_bloom_gamm.R`; `02_gdl_gamm.R` and `02_gdl_project_v4.R`;
`03_harvest_bloom_plus_gdl.R` (harvest date as full bloom plus growing day
length); `04_cirg_gamm.R`; `05_ssc_gamm.R`; `06_acidity_gamm.R` and
`06_acidity_project_fixed.R`; `07_firmness_gamm.R`; `08_ld_ratio_gamm.R`.

### Step 2. The two gap-filled scenario-years

`revision_R1/netcdf_analyses/nc_filled/fill_tamax_ssp126.py` rebuilds the
daily maximum temperature of SSP1-2.6 for 2039 (days after November 19) and
2040; `nc_filled/fill_log.txt` records the check of the procedure on a complete
year. For these two years the annual rasters of Step 1 are replaced by the
fixed-window predictions that Step 5 computes from the gap-filled files for
each land cell (columns `<trait>_fix` of `dynamic_windows/dyn_SSP126_<year>.rds`),
and the two rows of each yearly table are recomputed from the replaced rasters.
In 2038, a year with complete data, these per-cell predictions differed from
the rasters of Step 1 by at most 0.011 color-index units.

### Step 3. Maps and area statistics (`figures/`, `revision_R1/figures/`)

- Figure 4 (maps of the color index in four 20-year periods under SSP5-8.5):
  `figures/fig4_spatial_cirg.R`, which averages the annual rasters of each
  period.
- Table 2 and Figure 5 (land area by level of the color index):
  `revision_R1/figures/R1_20261204/fig5_area_trends_R1.R`. For each scenario
  and period the annual rasters are averaged, cropped to the mainland window,
  projected to EPSG:5179 (bilinear), and summarized as the share of land cells
  at or above 1.2, 1.4, 1.6 and 2.0 and below 1.0.
- Figure 6 (maps of end-of-century change under SSP5-8.5):
  `figures/v4_01_harvest.R` and `figures/v4_04_fig6.R`.
- Figures 1 and 2: `revision_R1/figures/R1_20261204/` (`run_figs_R1.bat`).
- Figure 3: `revision_R1/figures/Fig3_Composite_R1/` (`run_fig3_R1.bat`).

### Step 4. Cross-validation

`revision_R1/cross_validation/nested_cv_manuscript.R` gives the nested
leave-one-site-out and leave-one-year-out statistics of Table 1. Every
data-dependent step of model building (outlier screening, covariate screening
and selection, and the choice between the baseline and the spatial formulation)
is repeated inside each training fold. It needs the covariate tables written in
Step 1 and runs without the scenario data.

### Step 5. Analyses on the daily scenario files (`revision_R1/netcdf_analyses/`)

`run_all.bat` (or `Rscript R/run_all.R`) runs three steps: the file manifest;
the covariate cache with calendar-fixed windows and the projections with
phenology-following windows (Table S6); and the posterior simulation of
parameter uncertainty for the 20-year means, the land area by color-index level
with intervals, and the calibrated-range mask (Tables S11 and S12, Figures S3
and S4). The run of December 1, 2026 (SSP1-2.6 and SSP5-8.5; 2021-2040 and
2081-2100) took about six hours, four to five minutes per scenario-year. `run_b3.bat` repeats steps 2 and 3 after the gap-filling of
Step 2.

The earlier analyses on sample years are in `validation/`:
`00_covariate_engine_review.R` (covariate cache), `01_extrapolation_coverage.R`
(share of land cells outside the calibrated range of each covariate; Table S13),
`02_projection_uncertainty.R` and `03_cross_validation.R`.

### Step 6. Weather stations and farmland

`revision_R1/weather_stations/` identifies the weather stations behind the
calibration covariates (Table S1), and `revision_R1/farmmap/` computes the
farmland and orchard weights of Table S7. See `revision_R1/README.md`.

### Step 7. Prespecified linear mixed model projection (`revision_R2/`)

`revision_R2/lmm_prespecified_projection.R` fits the prespecified
three-covariate linear mixed model for fruit color (`CIRG ~ max_temp +
col_avg_temp + elevation + (1 | Region)`), verifies its nested cross-validation
statistics, projects it on the 20-year covariate caches of Step 5 under
SSP1-2.6 and SSP5-8.5, and propagates parameter uncertainty from 200
multivariate-normal fixed-effect draws (`Table S8 (continued)`).
