@echo off
setlocal
cd /d "%~dp0.."

echo [MethyScope] Building standalone Windows executable (MethyScope.exe)...
if exist ".venv\Scripts\activate.bat" call ".venv\Scripts\activate.bat"
python -m pip install "pyinstaller>=6" pyyaml || exit /b 1
python -m PyInstaller --noconfirm --onefile --name MethyScope ^
  --add-data "src\methyscope\static;methyscope\static" ^
  --paths src ^
  scripts\windows_entry.py || exit /b 1

echo.
echo [DONE] Standalone executable created at: dist\MethyScope.exe
echo        Usage: MethyScope.exe demo   OR   MethyScope.exe serve -c project.yaml
pause
