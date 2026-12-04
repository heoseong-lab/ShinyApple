@echo off
rem ======================================================================
rem  run_fig3_R1.bat - redraw Figure 3 for the revision (R1)
rem   1) rebuilds the input tables (L/D recomputed, invalid Chungju 2024 color record excluded)
rem   2) draws Fig3_composite_R1.png and .tif (panel b on the 62 valid site-years)
rem   3) prints the PCA stability statistics of Response 26
rem  Output: H:\Climate_change_20260824\Figures\Fig3_Composite\output_R1
rem ======================================================================
setlocal
set APPLE_BASE=H:/Climate_change_20260824/
set APPLE_FIG_SRC=%~dp0
set "RS="
for /d %%D in ("C:\Program Files\R\R-*") do if exist "%%D\bin\Rscript.exe" set "RS=%%D\bin\Rscript.exe"
if not defined RS for /f "delims=" %%P in ('where Rscript 2^>nul') do set "RS=%%P"
if not defined RS (
  echo Rscript.exe was not found. Edit the RS line in this file.
  pause
  exit /b 1
)
cd /d "%~dp0"
"%RS%" -e "source('06_fig3_tables_rebuild_R1.R', encoding='UTF-8'); source('fig3_composite_R1.R', encoding='UTF-8'); source('fig3_pca_stability_R1.R', encoding='UTF-8')" > fig3_R1_log.txt 2>&1
type fig3_R1_log.txt
echo.
echo Finished. See the output_R1 folder and fig3_R1_log.txt.
pause
