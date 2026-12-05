@echo off
set PY="C:\Program Files\Altair\2026.1\common\python\python3.10\win64\python.exe"
cd /d "%~dp0"
%PY% fesafe_only.py > frf_fine_log.txt 2>&1
