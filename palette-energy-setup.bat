@echo off
cd /d "%~dp0"
powershell -NoProfile -ExecutionPolicy Bypass -File "app\energy\setup.ps1"
if errorlevel 1 goto done
echo.
julia --startup-file=no app\energy-check.jl
:done
echo.
pause
