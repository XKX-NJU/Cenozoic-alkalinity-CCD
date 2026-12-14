@echo off
setlocal
echo.
echo Select code folder version:
echo   1. Standard code  (Loscar_NADW / Loscar_NPDW)
echo   2. FSHLF code     (Loscar_NADW_FSH / Loscar_NPDW_FSH)
choice /c 12 /n /m "Enter choice [1-2]: "
if errorlevel 2 set "CODE_VERSION=FSH"
if errorlevel 1 if not defined CODE_VERSION set "CODE_VERSION=Standard"

powershell.exe -NoLogo -NoProfile -ExecutionPolicy Bypass -File "%~dp0loscar_tools.ps1" -CodeVersion "%CODE_VERSION%"
set "EXIT_CODE=%errorlevel%"
echo.
if not "%EXIT_CODE%"=="0" echo LOSCAR workflow failed. See the message above.
pause
exit /b %EXIT_CODE%
