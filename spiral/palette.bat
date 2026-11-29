@echo off
cd /d "%~dp0"
julia --project=. -e "using Pkg; Pkg.instantiate()"
if errorlevel 1 goto done
julia --project=. palette.jl %*
:done
pause
