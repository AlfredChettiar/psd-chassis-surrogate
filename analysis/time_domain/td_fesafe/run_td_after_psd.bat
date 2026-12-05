@echo off
rem Waits for the fine-grid PSD runs to finish (fe-safe allows one session at a time), then runs all time-domain cases.
set PY="C:\Program Files\Altair\2026.1\common\python\python3.10\win64\python.exe"
cd /d "%~dp0"
:wait
if exist "..\frf_fine\frf_fine_results.csv" goto go
ping -n 31 127.0.0.1 >nul
goto wait
:go
%PY% td_fesafe.py > td_log.txt 2>&1
