dataset_choices <- c(
  "National predictions" = "national",
  "Site predictions" = "site",
  "Orchard observations (CIRG / weather)" = "observations",
  "Fig 4 area statistics" = "fig4_area",
  "Fig 4 area by threshold (wide)" = "fig4_by_thr"
)

get_dataset <- function(id, trait_keys = traits$key) {
  switch(
    id,
    national = {
      APP$national |>
        dplyr::filter(key %in% trait_keys) |>
        dplyr::mutate(trait = vapply(key, trait_label, character(1))) |>
        dplyr::select(trait, key, Year, Scenario, mean, sd)
    },
    site = {
      APP$site |>
        dplyr::filter(key %in% trait_keys) |>
        dplyr::mutate(trait = vapply(key, trait_label, character(1))) |>
        dplyr::select(trait, key, Region, Year, Period, Scenario, predicted)
    },
    observations = APP$observations,
    fig4_area = APP$fig4_area,
    fig4_by_thr = APP$fig4_by_thr,
    APP$national
  )
}
