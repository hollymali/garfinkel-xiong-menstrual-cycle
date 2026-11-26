@echo off
set "MEETING14_PYTHON=%USERPROFILE%\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe"
if not exist "%MEETING14_PYTHON%" set "MEETING14_PYTHON=python"
set "PYTHONPATH=%~dp0..\.analysis_deps;%PYTHONPATH%"
"%MEETING14_PYTHON%" -B "%~dp0compare_scn_removed.py"
if errorlevel 1 pause
