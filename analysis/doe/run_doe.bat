@echo off
rem DOE driver launcher: uses the Python bundled with HyperWorks 2026.1
set PY="C:\Program Files\Altair\2026.1\common\python\python3.10\win64\python.exe"
cd /d "%~dp0"
%PY% doe_tool.py %*
