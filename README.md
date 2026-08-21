# ShinyApple

Interactive R/Shiny companion for the paper figures on climate-driven apple phenology and fruit quality in Korea.

Source: https://github.com/heoseong-lab/ShinyApple

The layout follows the same simple Shiny + DT style as [ShinyCore](https://github.com/heoseong/ShinyCore) and teaching apps such as [ShinyDT](https://stevenkimcsumb.shinyapps.io/ShinyDT/). Choose an SSP scenario and trait, recreate Fig 1–5, and inspect the underlying CSVs.

## What the app shows

- **Fig 1** Phenology cascade: eight orchards on a Korea outline, bloom–harvest timeline, late-century percent change
- **Fig 2** National mean timeseries (annual line + LOESS) for eight traits and four SSPs
- **Fig 3** Site predictions faceted by orchard, ordered by elevation
- **Fig 4** CIRG response surface (elevation × latitude), land-area trends, orchard CIRG map
- **Fig 5** Orchard-level change (2081–2100 minus 2021–2040)
- **Data** DT table with search, column filters, and CSV download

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
| `data/fig4_area/` | Land-area statistics already computed from the CIRG rasters |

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
