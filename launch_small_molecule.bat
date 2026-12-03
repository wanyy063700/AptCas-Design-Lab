@echo off
setlocal
cd /d "%~dp0"
set "PYTHONUTF8=1"
python small_molecule_lab.py
if errorlevel 1 pause
