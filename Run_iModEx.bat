@echo off
setlocal
cd /d "%~dp0"
if not exist ".venv\Scripts\python.exe" (
    echo Creating a local Python environment...
    py -3 --version >nul 2>&1
    if errorlevel 1 (
        python -m venv .venv
    ) else (
        py -3 -m venv .venv
    )
    if errorlevel 1 goto failed
)
".venv\Scripts\python.exe" -c "import tkinter, numpy, scipy, matplotlib, numba, threadpoolctl" >nul 2>&1
if errorlevel 1 (
    echo Installing dependencies. Internet access is required for first-time setup.
    ".venv\Scripts\python.exe" -m pip install -r requirements.txt
    if errorlevel 1 goto failed
)
".venv\Scripts\python.exe" app.py
if errorlevel 1 goto failed
exit /b 0
:failed
echo.
echo Launch failed. Install 64-bit Python 3.11 or 3.12 with Tcl/Tk and pip.
echo Check the error above, then run this file again.
pause
exit /b 1
