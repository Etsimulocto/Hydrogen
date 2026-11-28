@echo off
cd /d "%~dp0"
julia hydrogen.jl
if errorlevel 1 goto done
julia runtests.jl
:done
pause
