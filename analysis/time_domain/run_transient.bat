@echo off
rem Time-domain validation: OptiStruct modal transient (4 g channels, 90 s = 1 repeat) for baseline and optimum.
rem Each run writes <name>_tran.pch (modal coordinates + check-element stress) and <name>_tran.op2 (modal stresses).
set OS="C:\Program Files\Altair\2026.1\hwsolvers\scripts\optistruct.bat"
cd /d "%~dp0"
call %OS% baseline_tran.fem -nt 4
call %OS% optimum_tran.fem -nt 4
echo.
echo Transient runs finished. Check baseline_tran.out and optimum_tran.out for "ANALYSIS COMPLETED".
pause
