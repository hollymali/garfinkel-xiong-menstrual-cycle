@echo off
set "MEETING14_PYTHON=%USERPROFILE%\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe"
if not exist "%MEETING14_PYTHON%" set "MEETING14_PYTHON=python"
set "PYTHONPATH=%~dp0..\.analysis_deps;%PYTHONPATH%"
"%MEETING14_PYTHON%" -B "%~dp0steepness_individual_heatmaps.py"
if errorlevel 1 goto failed
"%MEETING14_PYTHON%" -B "%~dp0..\meeting15\steepness_2d_heatmaps.py"
if errorlevel 1 goto failed
exit /b 0
:failed
pause
exit /b 1
