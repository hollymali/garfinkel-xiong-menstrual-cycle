@echo off
set "MEETING13_PYTHON=%USERPROFILE%\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe"
if exist "%MEETING13_PYTHON%" goto run
set "MEETING13_PYTHON=python"
:run
"%MEETING13_PYTHON%" -B "%~dp0code\make_plots.py" %*
if errorlevel 1 pause
