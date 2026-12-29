@echo off
cd /d "%~dp0"
powershell -NoProfile -ExecutionPolicy Bypass -File "app\make-icon.ps1"
pause
