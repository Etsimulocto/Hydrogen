@echo off
setlocal
cd /d "%~dp0"
if not defined JULIA_EXE (
  for /d %%D in ("%USERPROFILE%\.julia\juliaup\julia-*") do (
    if exist "%%~fD\bin\julia.exe" set "JULIA_EXE=%%~fD\bin\julia.exe"
  )
)
if not defined JULIA_EXE set "JULIA_EXE=julia"
"%JULIA_EXE%" --startup-file=no --project=. -e "if any(d -> isnothing(Base.find_package(d)), [\"GLMakie\", \"JSON\"]); import Pkg; Pkg.instantiate(); end"
if errorlevel 1 goto failed
if "%~1"=="--check" (
  "%JULIA_EXE%" --startup-file=no --project=. check.jl %*
) else (
  "%JULIA_EXE%" --startup-file=no --project=. app.jl %*
)
if errorlevel 1 goto failed
exit /b 0
:failed
echo The Spiral Field Map could not start. See the error above.
pause
exit /b 1
