@echo off
rem ======================================================================
rem  run_b3.bat - SSP1-2.6, 2039 and 2040, with the gap-filled TAMAX files (nc_filled)
rem  Step 2 processes only the two missing scenario-years (all others are skipped);
rem  step 3 repeats the 20-year uncertainty simulation with all 20 years of 2021-2040.
rem  The earlier results were copied to results_18yr_20261201.
rem  Expected time: about 15 to 40 minutes. When it ends, results\FINISHED_B3.txt appears.
rem ======================================================================
setlocal
set APPLE_BASE=H:/Climate_change_20260824
set APPLE_NC_BASE=H:
set APPLE_STEPS=2,3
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
echo %DATE% %TIME% > results\FINISHED_B3.txt
echo.
echo Finished. You can close this window.
pause
