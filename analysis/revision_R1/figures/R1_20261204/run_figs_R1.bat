@echo off
rem ======================================================================
rem  run_figs_R1.bat - redraw Figures 1, 2, 3 and 5 of the revision (R1) with Arial
rem   Inputs : H:\Climate_change_20260824 (SSP1-2.6 rasters and tables of 2039 and 2040 already corrected)
rem   Scripts: copies of the author's scripts in which only the folder paths were changed to H:
rem            Figure 1  02_fig1_phenology_cascade_v4.R
rem            Figure 2  03_fig2_national_timeseries_v4.R
rem            Figure 3  ..\Fig3_Composite\R1\06_fig3_tables_rebuild_R1.R and fig3_composite_R1.R
rem            Figure 5  fig5_area_trends_R1.R  (reads 320 rasters; a few minutes)
rem   Output : subfolder "arial" of this folder
rem            Fig1_phenology_cascade_R1, Fig2_national_timeseries_R1, Fig3_composite_R1, Fig5_area_trends_R1 (.tif and .png)
rem   Logs   : log_fig1.txt, log_fig2.txt, log_fig3.txt, log_fig5.txt
rem   Figures 4 and 6 use SSP5-8.5 only and are unchanged.
rem ======================================================================
setlocal
set APPLE_BASE=H:/Climate_change_20260824/
set APPLE_MAP=H:/map
set APPLE_R1_DIR=H:/Climate_change_20260824/Figures/R1_20261204
set APPLE_FIG_SRC=H:/Climate_change_20260824/Figures/Fig3_Composite/R1
set APPLE_FIG_OUT=H:/Climate_change_20260824/Figures/R1_20261204/fig3_output
set APPLE_FIG_TAB=H:/Climate_change_20260824/Figures/R1_20261204/fig3_tables
set "RS="
for /d %%D in ("C:\Program Files\R\R-*") do if exist "%%D\bin\Rscript.exe" set "RS=%%D\bin\Rscript.exe"
if not defined RS for /f "delims=" %%P in ('where Rscript 2^>nul') do set "RS=%%P"
if not defined RS (
  echo Rscript.exe was not found. Edit the RS line in this file.
  pause
  exit /b 1
)
echo Using %RS%
cd /d "%~dp0"
rem remove the outputs of an earlier run so that a failed step cannot leave an old figure behind
for %%F in (Fig1_phenology_cascade_v4.tif Fig1_phenology_cascade_v4.png Fig2_national_timeseries_v4.tif Fig2_national_timeseries_v4.png fig3_output\Fig3_composite_R1.tif fig3_output\Fig3_composite_R1.png fig5_output\Fig4b_area_trends.tif fig5_output\Fig4b_area_trends.png) do if exist "%%F" del /q "%%F"
if exist arial\*.tif del /q arial\*.tif
if exist arial\*.png del /q arial\*.png
echo [1/4] Figure 1 (one to two minutes) ...
"%RS%" -e "source('02_fig1_phenology_cascade_v4.R', encoding='UTF-8')" > log_fig1.txt 2>&1
echo [2/4] Figure 2 ...
"%RS%" -e "source('03_fig2_national_timeseries_v4.R', encoding='UTF-8')" > log_fig2.txt 2>&1
echo [3/4] Figure 3 ...
"%RS%" -e "s = Sys.getenv('APPLE_FIG_SRC'); source(file.path(s, '06_fig3_tables_rebuild_R1.R'), encoding='UTF-8'); source(file.path(s, 'fig3_composite_R1.R'), encoding='UTF-8')" > log_fig3.txt 2>&1
echo [4/4] Figure 5 (a few minutes) ...
"%RS%" -e "source('fig5_area_trends_R1.R', encoding='UTF-8')" > log_fig5.txt 2>&1
if not exist arial mkdir arial
call :take Fig1_phenology_cascade_v4 Fig1_phenology_cascade_R1 log_fig1.txt
call :take Fig2_national_timeseries_v4 Fig2_national_timeseries_R1 log_fig2.txt
call :take fig3_output\Fig3_composite_R1 Fig3_composite_R1 log_fig3.txt
call :take fig5_output\Fig4b_area_trends Fig5_area_trends_R1 log_fig5.txt
echo.
echo Files in the folder "arial":
dir /b arial
echo.
echo Finished. If a figure is missing, open the log file named above.
pause
exit /b 0

:take
if exist "%~1.tif" (copy /y "%~1.tif" "arial\%~2.tif" >nul) else (echo NOT MADE: %~2.tif  - see %~3)
if exist "%~1.png" (copy /y "%~1.png" "arial\%~2.png" >nul) else (echo NOT MADE: %~2.png  - see %~3)
exit /b 0
