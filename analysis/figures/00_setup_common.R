# =====================================================================
# 00_setup_fig1.R  —  Fig 1 (Phenology-driven quality cascade) 공통 설정
# ---------------------------------------------------------------------
#  - D:/ 드라이브용 (기존 Figures_NatureFood/00_setup.R 는 E:/ 하드코딩)
#  - phenology(bloom/harvest) 는 8_FullBloom 에서 읽는다
#  - 테마/색/지점메타/save_fig 는 기존 파이프라인과 동일 스타일 유지
# =====================================================================

## ---- 0. 패키지 --------------------------------------------------------
pkgs <- c("ggplot2","dplyr","tidyr","readr","stringr","patchwork",
          "scales","sf","terra","ggnewscale","ggrepel","ragg","cowplot")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install)) install.packages(to_install, repos = "https://cloud.r-project.org")
invisible(lapply(pkgs, require, character.only = TRUE))

## ---- 1. 경로 ----------------------------------------------------------
BASE   <- "D:/Climate_change_20260824/"
OUTDIR <- file.path(BASE, "Figures", "Fig1_Phenology_Cascade")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
# [2026-08-24 폴더 재구성] 옛 폴더코드 -> 새 형질 폴더명 매핑
.trait_map <- c("1-1" = "04_CIRG", "2-1" = "05_SSC", "3_Acidity" = "06_Acidity",
                "4-1" = "07_Firmness", "6-1" = "02_GDL", "7-1" = "09_Harvest_DAFB_planA",
                "8_FullBloom" = "01_Bloom", "8-1" = "08_LD_ratio", "10_LD_ratio" = "08_LD_ratio")
trait_dir <- function(folder) {
  k <- as.character(folder); v <- unname(.trait_map[k])
  file.path(BASE, ifelse(is.na(v), k, v))
}
DEM_PATH <- file.path(BASE, "00_Common", "Korea90m_GRS80.img")
MAP_DIR  <- "D:/map"   # 행정경계 shapefile (프로젝트 폴더 밖, D: 루트에 그대로 둔다)

## ---- 2. 시나리오 코드/라벨/색 (IPCC AR6 표준, 색맹 안전) --------------
ssp_codes  <- c("SSP126","SSP245","SSP370","SSP585")
ssp_labels <- c("SSP1-2.6","SSP2-4.5","SSP3-7.0","SSP5-8.5")
ssp_colors <- c(SSP126 = "#173C66",  # 진파랑
                SSP245 = "#F79420",  # 주황
                SSP370 = "#E71D25",  # 빨강
                SSP585 = "#951B1E")  # 암적
names(ssp_labels) <- ssp_codes

## ---- 3. 기간(period) ---------------------------------------------------
BASE_YRS <- c(2021, 2040)   # 기준기간
END_YRS  <- c(2081, 2100)   # 세기말

## ---- 4. 지점 메타데이터 (Methods 좌표) -------------------------------
regions <- tibble::tribble(
  ~Region,      ~lon,     ~lat,      ~elevation_m,
  "Gunwi",      128.57,   36.2399,   80.7,
  "Cheongsong", 129.16,   36.4332,   635.5,
  "Yeongju",    128.62,   36.8138,   135.5,
  "Jangsu",     127.52,   35.6664,   418.7,
  "Geochang",   127.91,   35.6836,   220.4,
  "Chungju",    127.99,   36.9770,   147.6,
  "Pocheon",    127.20,   37.8921,   216.8,
  "Hwaseong",   126.82,   37.1968,   45.7
)

## ---- 5. 공통 테마 -----------------------------------------------------
FONT <- "Arial"
theme_nf <- function(base_size = 7) {
  theme_bw(base_size = base_size, base_family = FONT) +
    theme(
      panel.border = element_rect(linewidth = 0.4),
      panel.grid.minor = element_blank(),
      axis.ticks  = element_line(linewidth = 0.3),
      axis.text   = element_text(size = base_size, colour = "black"),
      axis.title  = element_text(size = base_size),
      strip.background = element_blank(),
      strip.text  = element_text(size = base_size, face = "bold"),
      legend.key.size = unit(3.5, "mm"),
      legend.text = element_text(size = base_size - 1),
      legend.title= element_text(size = base_size - 1),
      plot.tag    = element_text(size = 8, face = "bold"),
      plot.title  = element_text(size = base_size, face = "bold", hjust = 0)
    )
}

## ---- 6. 평균컬럼 자동선택 + 세기말 % 변화 헬퍼 -----------------------
# 연도×시나리오 national_predictions CSV -> 시나리오별 (기준기간 대비 세기말 %변화)
# 06_graphical_overview.R 의 read_pct 패턴 재사용.
mean_col <- function(d) grep("^mean_", names(d), value = TRUE)[1]

read_pct <- function(path, name) {
  if (!file.exists(path)) { warning("missing: ", path); return(NULL) }
  d <- readr::read_csv(path, show_col_types = FALSE)
  mc <- mean_col(d)
  d$Scenario <- factor(d$Scenario, ssp_codes)
  base <- d %>% filter(Year >= BASE_YRS[1], Year <= BASE_YRS[2]) %>%
    group_by(Scenario) %>% summarise(b = mean(.data[[mc]], na.rm = TRUE), .groups = "drop")
  endp <- d %>% filter(Year >= END_YRS[1], Year <= END_YRS[2]) %>%
    group_by(Scenario) %>% summarise(e = mean(.data[[mc]], na.rm = TRUE), .groups = "drop")
  inner_join(base, endp, by = "Scenario") %>%
    mutate(pct = (e / b - 1) * 100, abs_change = e - b, name = name)
}

# 연도×시나리오 평균 시계열(원자료 단위) 반환 — 패널 b 타임라인용
read_series <- function(path, value_name) {
  d <- readr::read_csv(path, show_col_types = FALSE)
  mc <- mean_col(d)
  d %>% transmute(Year, Scenario = factor(Scenario, ssp_codes),
                  !!value_name := .data[[mc]])
}

# 기준기간/세기말 평균 (시나리오별)
period_means <- function(path, value_name) {
  s <- read_series(path, value_name)
  bind_rows(
    s %>% filter(Year >= BASE_YRS[1], Year <= BASE_YRS[2]) %>%
      group_by(Scenario) %>% summarise(value = mean(.data[[value_name]], na.rm = TRUE), .groups="drop") %>%
      mutate(period = "2021-2040"),
    s %>% filter(Year >= END_YRS[1], Year <= END_YRS[2]) %>%
      group_by(Scenario) %>% summarise(value = mean(.data[[value_name]], na.rm = TRUE), .groups="drop") %>%
      mutate(period = "2081-2100")
  )
}

## ---- 7. Export 헬퍼 (TIFF + PNG, 900dpi) ----------------------------
save_fig <- function(plot, name, width_mm, height_mm) {
  tif_f <- file.path(OUTDIR, paste0(name, ".tif"))
  png_f <- file.path(OUTDIR, paste0(name, ".png"))
  ggsave(png_f, plot, width = width_mm, height = height_mm, units = "mm",
         dpi = 900, device = ragg::agg_png, bg = "white")
  ggsave(tif_f, plot, width = width_mm, height = height_mm, units = "mm",
         dpi = 900, device = ragg::agg_tiff, compression = "lzw", bg = "white")
  message("saved: ", png_f, " , ", tif_f)
}

message("00_setup_fig1.R loaded. BASE=", BASE)
