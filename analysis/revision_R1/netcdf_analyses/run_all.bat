@echo off
rem ======================================================================
rem  run_all.bat - reviewer-response analyses that need the SSP NetCDF files
rem  Double-click to run. The run can be closed and restarted at any time:
rem  finished scenario-years are skipped. Expected time: about 2 to 4 hours.
rem  Progress and results: results\run_log.txt and the results folder.
rem ======================================================================
setlocal
set APPLE_BASE=H:/Climate_change_20260824
set APPLE_NC_BASE=H:
cd /d "%~dp0"

set "RS="
for /d %%D in ("C:\Program Files\R\R-*") do if exist "%%D\bin\Rscript.exe" set "RS=%%D\bin\Rscript.exe"
if not defined RS for /f "delims=" %%P in ('where Rscript 2^>nul') do set "RS=%%P"
if not defined RS (
  echo Rscript.exe was not found. Edit the RS line in this file.
  pause
  exit /b 1
)
echo Using %RS%
"%RS%" R\run_all.R
echo.
echo Finished. Results are in the results folder. You can close this window.
pause
