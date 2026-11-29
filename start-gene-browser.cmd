@echo off
rem Double-click launcher for Gene Browser (Windows).
rem Sets up a local Python environment on first run, then starts the app and opens your browser.
rem Everything stays on this computer: nothing is uploaded.

setlocal
cd /d "%~dp0"
title Gene Browser

if not exist ".venv\Scripts\python.exe" (
    echo First run: setting up a local Python environment. This takes a minute.
    echo.
    py -3 -m venv .venv 2>nul || python -m venv .venv
    if not exist ".venv\Scripts\python.exe" (
        echo.
        echo Could not create the environment. Install Python 3.11 or newer from
        echo https://www.python.org/downloads/ ^(tick "Add python.exe to PATH"^), then run this again.
        echo.
        pause
        exit /b 1
    )
    ".venv\Scripts\python.exe" -m pip install --quiet --upgrade pip
    ".venv\Scripts\python.exe" -m pip install --quiet -e .
    if errorlevel 1 (
        echo.
        echo Install failed. See the messages above.
        pause
        exit /b 1
    )
    echo Done.
    echo.
)

echo Starting Gene Browser. Your browser will open in a moment.
echo Close this window to stop it.
echo.
".venv\Scripts\genebrowser.exe" serve --port 8766 %*

if errorlevel 1 (
    echo.
    echo Gene Browser stopped with an error. If the port is busy, close the other
    echo copy and try again, or run:  .venv\Scripts\genebrowser serve --port 0
    echo.
    pause
)
