@echo off
setlocal
cd /d "%~dp0"
set "PYTHONUTF8=1"
python legacy_desktop.py
if errorlevel 1 pause
