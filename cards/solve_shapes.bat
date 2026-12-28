@echo off
rem Double-click me. Add --quick for the fast pass only.
cd /d "%~dp0"
set PY=%USERPROFILE%\.spiralfieldmap\qchem-venv\Scripts\python.exe
if not exist "%PY%" (
  echo The chemistry setup from November was not found.
  echo Expected it at %PY%
  pause
  exit /b 1
)
"%PY%" solve_shapes.py %*
pause
