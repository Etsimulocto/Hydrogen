@echo off
cd /d "%~dp0"
julia --startup-file=no app\check.jl
pause
