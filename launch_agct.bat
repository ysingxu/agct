@echo off
setlocal enabledelayedexpansion
chcp 65001 >nul 2>&1
title AGCT - DNA Base Vector Visualization

echo ============================================
echo   AGCT - DNA Base Vector Visualization
echo ============================================
echo.

cd /d "%~dp0"

:: ---------- Check Python ----------
set PYTHON=
where python3 >nul 2>&1
if %errorlevel%==0 (
    set PYTHON=python3
    goto :found_python
)
where python >nul 2>&1
if %errorlevel%==0 (
    set PYTHON=python
    goto :found_python
)
where py >nul 2>&1
if %errorlevel%==0 (
    set PYTHON=py -3
    goto :found_python
)

echo [ERROR] Python 3.8+ not found.
echo.
echo Please install Python:
echo   - Download from https://www.python.org/downloads/
echo   - Make sure to check "Add Python to PATH" during installation.
echo.
pause
exit /b 1

:found_python
for /f "tokens=*" %%V in ('%PYTHON% --version 2^>^&1') do echo [OK] Found %%V

:: ---------- Create venv if needed ----------
if not exist ".venv" (
    echo [..] Creating virtual environment...
    %PYTHON% -m venv .venv
    echo [OK] Virtual environment created.
)

:: Activate venv
call .venv\Scripts\activate.bat

:: ---------- Install dependencies ----------
if not exist ".venv\.deps_installed" (
    echo [..] Installing dependencies (first run only, please wait)...
    pip install --quiet --upgrade pip
    pip install --quiet -r requirements.txt
    pip install --quiet scipy
    echo. > .venv\.deps_installed
    echo [OK] Dependencies installed.
) else (
    echo [OK] Dependencies already installed.
)

:: ---------- Launch ----------
set PORT=8501
echo.
echo [^>^>] Starting AGCT on port %PORT% ...
echo      Close this window to stop the server.
echo.

:: Start Streamlit in background
start /b streamlit run app.py --server.headless true --server.port %PORT% --browser.gatherUsageStats false

:: Wait until port is ready (up to 30s)
set READY=0
for /L %%i in (1,1,30) do (
    if !READY!==0 (
        powershell -Command "try { (Invoke-WebRequest -Uri http://localhost:%PORT%/ -UseBasicParsing -TimeoutSec 1).StatusCode } catch { 0 }" 2>nul | findstr "200" >nul 2>&1
        if !errorlevel!==0 (
            set READY=1
            echo [OK] Server ready — opening browser...
            start http://localhost:%PORT%
        ) else (
            ping -n 2 127.0.0.1 >nul 2>&1
        )
    )
)

:: Keep window alive
echo.
echo Press Ctrl+C or close this window to stop AGCT.
pause >nul
