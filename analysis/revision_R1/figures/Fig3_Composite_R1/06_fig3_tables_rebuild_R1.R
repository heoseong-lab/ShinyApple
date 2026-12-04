# =====================================================================
# 06_fig3_tables_rebuild.R — Fig. 3c 입력 표 3종 재생성 (산도 수정 반영)
# ---------------------------------------------------------------------
# 배경: fig3_composite.R 의 패널 c(SSC x 산도 산점도 + PCA 삽입)는 2026-06-26
#       에 만들어진 표 3개를 읽는다. 그 표에는 gdd 버그가 있던 시절의 지점별
#       산도(예: Hwaseong 세기말 0.224)가 그대로 박혀 있다. 수정 후 값은
#       0.278 이므로 표를 다시 만들어야 한다.
# 이 스크립트는 legacy 생성 코드(nature_food_figures.R 216-330행)의 로직을
#       그대로 옮겨, 교체된 산도 CSV 를 읽어 표 3개를 다시 쓴다.
#       (그림 스크립트 자체는 수정하지 않는다. 표만 갈아끼운다.)
# 소요: 10초 미만. 실행 후 fig3_composite.R 을 다시 돌리면 된다.
# =====================================================================
suppressMessages({ library(dplyr); library(tidyr); library(readr); library(tibble) })

BASE <- sub("/$", "", Sys.getenv("APPLE_BASE", "H:/Climate_change_20260824"))
TAB  <- Sys.getenv("APPLE_FIG_TAB", file.path(BASE, "Figures/Fig3_Composite/tables_R1"))
dir.create(TAB, showWarnings = FALSE, recursive = TRUE)

region_levels <- c("Hwaseong", "Pocheon", "Chungju", "Cheongsong",
                   "Yeongju", "Gunwi", "Jangsu", "Geochang")
scenario_levels <- c("SSP126", "SSP245", "SSP370", "SSP585")
period_lab <- function(year) case_when(
  year <= 2040 ~ "2021-2040", year <= 2060 ~ "2041-2060",
  year <= 2080 ~ "2061-2080", TRUE ~ "2081-2100")

## ---- 0. 기존 표 백업 --------------------------------------------------
old_files <- c("fig4_scatter_ssc_acidity_ldratio_from_R.csv",
               "fig4_pca_scores_from_R.csv", "fig4_pca_loadings_from_R.csv")
for (f in old_files) {
  src <- file.path(TAB, f); bak <- file.path(TAB, sub("\\.csv$", "_bugged.csv", f))
  if (file.exists(src) && !file.exists(bak)) file.copy(src, bak)
}
cat("기존 표를 *_bugged.csv 로 백업했습니다.\n")

## ---- 1. 지점별 투영값 적재 -------------------------------------------
read_site <- function(path, col, trait) {
  read_csv(path, show_col_types = FALSE) |>
    transmute(Region = factor(Region, region_levels), Year = as.integer(Year),
              Scenario = factor(Scenario, scenario_levels),
              value = .data[[col]], trait = trait, Period = period_lab(Year))
}
site <- bind_rows(
  read_site(file.path(BASE, "04_CIRG/future_predictions_available.csv"),      "Predicted_CIRG",    "CIRG"),
  read_site(file.path(BASE, "05_SSC/future_predictions_sugar_available.csv"), "Predicted_Sugar",   "SSC"),
  read_site(file.path(BASE, "06_Acidity/future_predictions_acidity.csv"),     "Predicted_Acidity", "Acidity")
)

fig4_quality_period <- site |>
  filter(Scenario == "SSP585", Period %in% c("2021-2040", "2081-2100")) |>
  group_by(Region, Period, trait) |>
  summarise(mean_value = mean(value, na.rm = TRUE), .groups = "drop") |>
  pivot_wider(names_from = trait, values_from = mean_value)

fig4_ld_period <- read_csv(file.path(BASE, "08_LD_ratio/future_predictions_ld_ratio.csv"),
                           show_col_types = FALSE) |>
  transmute(Region = factor(Region, region_levels), Year = as.integer(Year),
            Scenario = factor(Scenario, scenario_levels),
            LD_ratio = Predicted_LDratio, Period = period_lab(Year)) |>
  filter(Scenario == "SSP585", Period %in% c("2021-2040", "2081-2100")) |>
  group_by(Region, Period) |>
  summarise(LD_ratio = mean(LD_ratio, na.rm = TRUE), .groups = "drop")

## ---- 2. 산점도 표 ----------------------------------------------------
fig4_data <- fig4_quality_period |>
  left_join(fig4_ld_period, by = c("Region", "Period")) |>
  select(Region, Period, SSC, Acidity, CIRG, LD_ratio) |>
  pivot_wider(names_from = Period, values_from = c(SSC, Acidity, CIRG, LD_ratio),
              names_sep = "_") |>
  mutate(cirg_change     = `CIRG_2081-2100` - `CIRG_2021-2040`,
         ld_ratio_change = `LD_ratio_2081-2100` - `LD_ratio_2021-2040`)
write_csv(fig4_data, file.path(TAB, "fig4_scatter_ssc_acidity_ldratio_from_R.csv"))

## ---- 3. PCA (관측 기준기간 + 투영 세기말) ----------------------------
# 기준기간은 관측 2018-2025 (버그 무관), 세기말은 투영값 (산도 갱신됨)
fig4_pca_baseline <- read_csv(file.path(BASE, "04_CIRG/apple_quality_with_weather_available.csv"),
                              show_col_types = FALSE) |>
  filter(Year >= 2018, Year <= 2025) |>
  # [R1] (1) the color record of Chungju 2024 is invalid (CIRG 0.21) and is excluded, as in Section 2.1;
  #      (2) L/D is recomputed as longitudinal / transverse diameter instead of the stored column.
  mutate(CIRG = ifelse(Region == "Chungju" & Year == 2024, NA_real_, CIRG),
         LD_recomputed = Longitudinal.diameter / Transverse.diameter) |>
  group_by(Region) |>
  summarise(CIRG = mean(CIRG, na.rm = TRUE), LD_ratio = mean(LD_recomputed, na.rm = TRUE),
            Acidity = mean(Acidity, na.rm = TRUE), SSC = mean(`Sugar.content`, na.rm = TRUE),
            .groups = "drop") |>
  mutate(Period = "Baseline")

fig4_pca_late <- fig4_quality_period |>
  left_join(fig4_ld_period, by = c("Region", "Period")) |>
  filter(Period == "2081-2100") |>
  transmute(Region, Period = "Late-century", CIRG = as.numeric(CIRG),
            LD_ratio = as.numeric(LD_ratio), Acidity = as.numeric(Acidity),
            SSC = as.numeric(SSC))

fig4_pca_input <- bind_rows(fig4_pca_baseline, fig4_pca_late) |>
  mutate(Period = factor(Period, levels = c("Baseline", "Late-century"))) |>
  drop_na(CIRG, LD_ratio, Acidity, SSC)

fig4_pca <- prcomp(fig4_pca_input |> select(CIRG, LD_ratio, Acidity, SSC),
                   center = TRUE, scale. = TRUE)
pv <- summary(fig4_pca)$importance["Proportion of Variance", 1:2] * 100

fig4_pca_scores <- as_tibble(fig4_pca$x[, 1:2]) |>
  bind_cols(fig4_pca_input |> select(Region, Period))
write_csv(fig4_pca_scores, file.path(TAB, "fig4_pca_scores_from_R.csv"))

fig4_pca_loadings <- as_tibble(fig4_pca$rotation[, 1:2], rownames = "variable") |>
  mutate(trait_label = recode(variable, CIRG = "CIRG", LD_ratio = "L/D ratio",
                              Acidity = "Acidity", SSC = "SSC"))
write_csv(fig4_pca_loadings, file.path(TAB, "fig4_pca_loadings_from_R.csv"))

## ---- 4. 확인 출력 ----------------------------------------------------
cat("\n=== 지점별 세기말(SSP5-8.5) 산도: 표 갱신 결과 ===\n")
print(fig4_data |> select(Region, `Acidity_2021-2040`, `Acidity_2081-2100`) |>
        arrange(`Acidity_2081-2100`) |> as.data.frame(), digits = 3)
cat(sprintf("\nPCA 설명분산: PC1 %.0f%%, PC2 %.0f%% (원고 본문 값 67%%, 21%% 와 대조할 것)\n", pv[1], pv[2]))
cat("PC1+PC2 =", sprintf("%.0f%%", sum(pv)), "(원고: 88%)\n")
cat("\n적재량(loadings) 부호 확인 - 원고는 '색·산도·당 감소 + L/D 증가' 방향을 서술함:\n")
print(as.data.frame(fig4_pca_loadings), digits = 3)
cat("\n표 3개 저장 완료:", TAB, "\n")
cat("이제 fig3_composite.R 을 다시 실행하십시오.\n")
cat("주의: 패널 c 의 라벨 좌표(lpos, fig3_composite.R 104-106행)는 구판 값에 맞춰\n")
cat("      수동 지정되어 있습니다. 산도가 약 +0.05 이동했으므로 라벨이 어긋나면\n")
cat("      label_y 값들을 새 Acidity_2081-2100 에 맞게 조정해야 합니다.\n")
