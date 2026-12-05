@echo off
rem Modal transient with the PSD deck damping (GE 0.2 tubes / 0.04 weld via PARAM,W4), raw signal
set OS="C:\Program Files\Altair\2026.1\hwsolvers\scripts\optistruct.bat"
cd /d "%~dp0"
call %OS% baseline_tranGE.fem -nt 4
call %OS% optimum_tranGE.fem -nt 4
