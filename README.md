# ShinyApple

Interactive R/Shiny companion for the paper figures on climate-driven apple phenology and fruit quality in Korea.

Source: https://github.com/heoseong-lab/ShinyApple

The layout follows the same simple Shiny + DT style as [ShinyCore](https://github.com/heoseong/ShinyCore) and teaching apps such as [ShinyDT](https://stevenkimcsumb.shinyapps.io/ShinyDT/). Choose an SSP scenario and trait, recreate Fig 1–5, and inspect the underlying CSVs.

## What the app shows

- **Fig 1** Phenology cascade
- **Fig 2** National mean timeseries
- **Fig 3** Composite (site CIRG, response surface, quality PCA)
- **Fig 4** Spatial CIRG maps
- **Fig 5** CIRG land-area trends
- **Fig 6** Spatial delta maps (SSP5-8.5)
- **SFig** Observed vs predicted
- **Data** DT table with search, column filters, and CSV download

Manuscript images are in `www/Fig1` … `www/SFig`. Each figure tab opens the paper image first; **Interactive** recreates selected plots from CSV. Full-resolution versions of the same figures are in `figures/png/`.

## Repository layout

- `app.R`, `R/` — the Shiny app
- `data/` — national and site-level projections per trait, observations, area statistics, and summary tables
- `figures/png/` — manuscript figures at full resolution
- `analysis/` — the R code behind the paper (trait models, figure scripts, validation, and the scripts of the first revision in `analysis/revision_R1/`); see `analysis/README.md`
- `analysis/REPRODUCE.md` — reproduction guide: inputs and where to obtain them, software versions, and the order of the scripts that regenerate the maps, area statistics and validation tables

Last updated 2026-09-04. The acidity projections were regenerated after a
growing-degree-day accumulation error was found and fixed; see the note in
`analysis/README.md`.

Figures 1, 2, 3 and 5 in `www/` and `figures/png/` were replaced on December 4,
2026 by those of the revised manuscript, and the scripts of the revision were
added under `analysis/revision_R1/`. The tables under `data/` are still those of
the submitted version: they differ from the revised manuscript in the SSP1-2.6
values of 2039 and 2040 and in the statistics derived from them, so the
Interactive tabs do not reproduce these four figures exactly.

Harvest date is Bloom + growing day length (`harvest_bloomGDL`), matching the paper Fig 1–2. IPCC AR6 SSP colours are used throughout.

## Run locally

R 4.x and RStudio (or any R session) are enough.

```r
install.packages(c(
  "shiny", "DT", "ggplot2", "dplyr", "tidyr", "readr",
  "patchwork", "scales", "ggrepel", "maps"
))

# from the ShinyApple folder
shiny::runApp(".")
```

In RStudio, open `app.R` and click **Run App**.

## Deploy to shinyapps.io

This repository does not include shinyapps.io tokens. After you create an account and run `rsconnect::setAccountInfo(...)`:

```r
rsconnect::deployApp(".", appName = "ShinyApple")
```

The app includes a keep-alive ping so shinyapps.io is less likely to time out during idle viewing.

## Data in this repository

| Folder | Contents |
|---|---|
| `data/national/` | National mean ± SD by year and SSP (8 traits) |
| `data/site/` | Orchard-level annual predictions (8 sites × 4 SSPs × 2021–2100) |
| `data/observations/` | Orchard observations used for the CIRG response surface |
| `www/Fig1` … `www/SFig` | Manuscript figures (JPG/PNG) shown in the app |

**Not included** (too large for GitHub / shinyapps.io):

- `Korea90m_GRS80.img` DEM (~524 MB)
- `predicted_rasters/` (~320 GeoTIFFs per trait)
- `map/ctprvn.shp`
- daily weather files and GAMM `.rds` models

Fig 1a therefore uses `maps::map_data("world")` instead of DEM hillshade. Fig 4–5 use orchard points plus the precomputed area tables instead of live raster maps. Original figure scripts (still using `D:/` paths) are in `paper-scripts/`.

## Traits

Fruit color (CIRG), soluble solids, titratable acidity, fruit firmness, L/D ratio, full bloom, growing day length, harvest date. Fruit weight (`5-1`) is not in the source folder and is omitted.

## License

MIT. See `LICENSE`.
