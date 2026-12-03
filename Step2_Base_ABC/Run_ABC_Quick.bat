@echo off
setlocal
cd /d "%~dp0"
title ABC - Quick Demo
set "PY_CMD=python"
where py >nul 2>nul && set "PY_CMD=py -3"
%PY_CMD% --version >nul 2>&1
if errorlevel 1 goto no_python
%PY_CMD% -m pip install -r requirements.txt
if errorlevel 1 goto failed
%PY_CMD% -m unittest discover -s tests -v
if errorlevel 1 goto failed
%PY_CMD% src\run_experiments.py --runs 3 --cycles 100 --output quick_demo
if errorlevel 1 goto failed
echo.
echo Finished. Results are in quick_demo\results and quick_demo\figures.
explorer "%CD%\quick_demo"
goto end
:no_python
echo Python 3.10 or newer is needed. Install it from https://www.python.org/downloads/
goto end
:failed
echo Execution failed. See the error message above.
:end
echo.
pause
