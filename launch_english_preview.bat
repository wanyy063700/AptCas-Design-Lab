@echo off
setlocal
cd /d "%~dp0"
set "PYTHONUTF8=1"
python desktop.py --english-labels
if errorlevel 1 pause
