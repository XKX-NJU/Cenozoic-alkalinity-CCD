@echo off
setlocal
cd /d "%~dp0"
powershell.exe -NoLogo -NoProfile -ExecutionPolicy Bypass -File "%~dp0loscar_tools.ps1" -CodeVersion Standard -Model NADW -WeatherabilityEnd 1.0 -FshChange 0.0 -DynamicOcean 1 -BioPump 1 -ConveyorStart 3 -ConveyorTarget 1 -ConveyorDegree 0.05 -SmokeTest
set "EXIT_CODE=%errorlevel%"
echo.
if not "%EXIT_CODE%"=="0" echo Demo failed. See the model logs under results.
if "%EXIT_CODE%"=="0" echo Demo completed. See results\W1.0-F0-PP-5%%.
pause
exit /b %EXIT_CODE%
