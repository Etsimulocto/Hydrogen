@echo off
cd /d "%~dp0"
python import_nist.py %*
if errorlevel 1 echo Import failed. Check the error above.
pause
