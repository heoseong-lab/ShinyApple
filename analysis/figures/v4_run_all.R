# =====================================================================
# run_all_v4.R  —  Fig 1, Fig 2, Fig 6 를 v4 산출물로 한 번에 재생성
# 사용법: R 작업 폴더를 D:/Climate_change_20260824/Figures/Figures_v4 로 두고 source("run_all_v4.R")
# 전제: D:/Climate_change_20260824/02_GDL/06_gdl_v4_project_only.R 이 끝나서 D:/Climate_change_20260824/02_GDL/predicted_rasters_v4 에
#       320개 GDL 래스터가 있어야 한다.
# =====================================================================
V4_DIR <- "D:/Climate_change_20260824/Figures/Figures_v4"   # 폴더를 옮기면 이 줄만 수정
setwd(V4_DIR)
source("00_setup_v4.R")

n_gdl <- length(list.files(GDL_RASTER_DIR, pattern = "^GDL_SSP\\d{3}_\\d{4}(_alt.*)?\\.tif$"))
if (n_gdl < 320) stop(sprintf("GDL v4 래스터가 %d/320 개입니다. 06_gdl_v4_project_only.R 이 끝난 뒤 실행하십시오.", n_gdl))

source("01_harvest_bloomGDL_v4.R")        # 수확 = 만개 + GDL(v4) 래스터/CSV + 기간평균 표
source("02_fig1_phenology_cascade_v4.R")  # Fig. 1 (a 지도, b 물후 타임라인, c 품질 % 변화)
source("03_fig2_national_timeseries_v4.R")# Fig. 2 (a-h 국가 평균 궤적)
source("04_fig6_delta_6panel_v4.R")       # Fig. 6 (a-f 변화 지도) + 분위수 표
message("\n=== v4 figure 생성 완료: ", OUTDIR, " ===")
