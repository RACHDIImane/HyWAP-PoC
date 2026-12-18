@echo off
REM HyWAP co-registration - Windows example (run from the "hywap-coreg" conda prompt)
REM Edit the paths and date below, then double-click or run: examples\run_coreg.bat

set PAN=C:\path\to\PRISMA_PAN
set CUBE=C:\path\to\PRISMA_HSI
set DATE=2021-03-24
set S2=s2

REM Add --unsafe-ssl here if Sentinel-2 reads fail with "revocation status is unknown"
set SSL=

REM 1. download Sentinel-2 and measure the shifts (the cube is not modified)
python hywap_coreg.py %SSL% run --pan "%PAN%" --cube "%CUBE%" --date %DATE% --out %S2%

REM 2. correct a shift varying across the scene (new cube <CUBE>_coreg)
REM    For a uniform shift use instead:  python hywap_coreg.py coreg --pan "%PAN%" --cube "%CUBE%" --s2 %S2% --apply
python hywap_coreg.py warp --pan "%PAN%" --cube "%CUBE%" --s2 %S2% --resampling bilinear

pause
