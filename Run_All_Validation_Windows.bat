@echo off
setlocal
cd /d "%~dp0"
set "PYTHONUTF8=1"
python scripts\run_validation.py --out Windows_Validation_Results.zip
set "RESULT=%ERRORLEVEL%"
echo.
echo Report: %CD%\Windows_Validation_Results.zip
echo Exit code: %RESULT%
if not "%RESULT%"=="0" echo Validation not fully passed. Please send the ZIP if present.
pause
exit /b %RESULT%
