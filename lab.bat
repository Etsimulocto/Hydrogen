@echo off
cd /d "%~dp0"
where julia >nul 2>&1
if errorlevel 1 (
 echo Julia not found on PATH.
 pause
 exit /b 1
)
py -3 lab_server.py
pause
