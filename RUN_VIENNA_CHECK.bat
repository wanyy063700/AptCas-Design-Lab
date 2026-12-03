@echo off
setlocal
cd /d "%~dp0"
set "PYTHONUTF8=1"
python backend_selftest.py --engine vienna
pause
