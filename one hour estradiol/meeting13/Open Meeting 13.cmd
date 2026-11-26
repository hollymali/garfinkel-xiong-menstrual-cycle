@echo off
setlocal
set "MEETING13_PYTHON=%USERPROFILE%\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe"
if exist "%MEETING13_PYTHON%" goto launch
set "MEETING13_PYTHON=python"
:launch
"%MEETING13_PYTHON%" -B "%~dp0code\launch_meeting13.py"
if errorlevel 1 pause
endlocal
