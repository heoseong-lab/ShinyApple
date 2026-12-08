# Analysis code

R scripts behind the manuscript "Climate warming is projected to contract
high-color terrain for 'Fuji' apples in South Korea" (submitted as "Climate
warming contracts red-color refugia for 'Fuji' apples in South Korea"). The
order of the steps, the inputs and the software versions are given in
`REPRODUCE.md`. Paths inside the scripts are absolute and point to
the author's project tree; adjust the `BASE` / `setwd()` line at the top of each
script before running.

## traits/

One GAMM per quality or phenology trait, followed by projection of the fitted
model onto the CMIP6 SSP climate grids (2021-2100, four scenarios).

| Script | Trait |
|---|---|
| `01_bloom_gamm.R` | Full bloom date (fixed pre-bloom forcing window) |
| `02_gdl_gamm.R`, `02_gdl_project_v4.R` | Growing day length (log scale, v4 covariates) |
| `03_harvest_bloom_plus_gdl.R` | Harvest date = bloom + GDL (adopted formulation) |
| `03_harvest_consistent.R`, `03_harvest_delta.R` | Harvest raster assembly and delta maps |
| `04_cirg_gamm.R` | Fruit color (CIRG) |
| `05_ssc_gamm.R` | Soluble solids content |
| `06_acidity_gamm.R` | Titratable acidity (baseline formulation used in the paper) |
| `06_acidity_project_fixed.R` | Acidity re-projection after the GDD fix (see note below) |
| `06_acidity_variants_audit.R` | Acidity model-variant comparison (year term, spatial smooth) |
| `07_firmness_gamm.R`, `07_firmness_yearRE_check.R` | Fruit firmness and its year-effect check |
| `08_ld_ratio_gamm.R` | L/D ratio (fruit shape) |
| `09_harvest_dafb_alt.R` | Alternative DAFB harvest model (not used in the paper) |

**Note on the acidity projection.** The original projection code accumulated
growing degree days with `sum(max(ta - 10, 0))`. In `terra`, `max(stack, const)`
collapses the layers, so the projected covariate was a single daily maximum
(about 24) rather than the seasonal accumulation used in calibration (about
1,700-3,000). All affected scripts now use `sum(ifel(ta > 10, ta - 10, 0))`, and
`06_acidity_project_fixed.R` regenerates the projection from the saved model
without refitting. The corrected end-of-century change under SSP5-8.5 is -16.3%
(the uncorrected value was -26.3%). `data/summary/acidity_gdd_fix_comparison.csv`
records both.

## figures/

`00_setup_common.R` holds the shared theme, scenario colors, site metadata and
path constants; the figure scripts source it. Manuscript figures 1, 2 and 6 are
produced by the `v4_*` set (run `v4_run_all.R`), which uses the re-projected GDL
rasters. Figure 3 requires `fig3_00_tables_rebuild.R` first, because its panel c
reads precomputed site tables.

## validation/

Supporting analyses of model transferability: covariate coverage relative to the
calibration range, propagation of parameter uncertainty by posterior simulation,
leave-one-site-out and leave-one-year-out cross-validation, and the diagnostic
that identified the GDD issue described above.

## revision_R1/

Scripts added for the first revision of the manuscript (December 2026): the
analyses that read the daily scenario files directly (phenology-following
windows, parameter uncertainty of the 20-year means, calibrated-range mask,
gap-filling of two scenario-years), the identification of the weather stations
behind the calibration covariates, the farmland mask, and the scripts of the
redrawn Figures 1, 2, 3 and 5, the nested cross-validation, and the manifest of
the scenario files. See `revision_R1/README.md`.

## revision_R2/

Script added for the second revision (`lmm_prespecified_projection.R`):
projection and 200-draw parameter uncertainty propagation for the prespecified
three-covariate linear mixed model of fruit color (`Table S8 (continued)`).
