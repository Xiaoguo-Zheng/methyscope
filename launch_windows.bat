@echo off
setlocal
title MethyScope Launcher
cd /d "%~dp0"

echo ===========================================================
echo   MethyScope - MethylSeekR and IGV-Style Methylation Browser
echo ===========================================================
echo.

if exist ".venv\Scripts\activate.bat" call ".venv\Scripts\activate.bat"
where python >nul 2>nul
if %errorlevel% neq 0 (
    echo [INFO] Python not found in PATH. Opening standalone web edition...
    if not "%~1"=="" exit /b 1
    start "" "%~dp0docs\index.html"
    exit /b 0
)

set "PYTHONPATH=%~dp0src;%PYTHONPATH%"
if "%~1"=="" (
    python -c "import json,urllib.request as u;assert json.load(u.urlopen('http://127.0.0.1:8050/api/manifest',timeout=1)).get('mode')=='demo'" >nul 2>&1
    if not errorlevel 1 (
        start "" "http://127.0.0.1:8050/"
        exit /b 0
    )
    echo [INFO] Starting MethyScope Demo at http://127.0.0.1:8050
    echo        Tip: Drag a project.yaml onto launch_windows.bat to open a full project!
    python -m methyscope.cli demo --port 8050
) else (
    echo [INFO] Starting MethyScope Server for project: "%~f1"
    python -m methyscope.cli serve -c "%~f1" --port 8052
)
if errorlevel 1 pause
