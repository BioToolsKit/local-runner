@echo off
setlocal
cd /d "%~dp0"

echo ===============================================
echo BioToolsKit Dock - optional structure tools
echo ===============================================
where py >nul 2>&1
if errorlevel 1 (
    echo ERROR: The Windows Python Launcher was not found.
    echo Install 64-bit CPython 3.11 and retry.
    exit /b 1
)

set "TOOLS_ENV=%LOCALAPPDATA%\BioToolsKit\Dock\structure-tools"
if not exist "%TOOLS_ENV%\Scripts\python.exe" (
    echo Creating an isolated structure-tools environment...
    py -3.11 -m venv "%TOOLS_ENV%"
    if errorlevel 1 exit /b 1
)

echo Installing pinned PDBFixer, OpenMM and MolScrub dependencies...
"%TOOLS_ENV%\Scripts\python.exe" -m pip install --upgrade pip
if errorlevel 1 exit /b 1
"%TOOLS_ENV%\Scripts\python.exe" -m pip install -e "%~dp0[chemistry,structure-preparation]"
if errorlevel 1 exit /b 1

echo Registering the isolated worker interpreter...
"%TOOLS_ENV%\Scripts\python.exe" -c "import json,os,pathlib,sys; p=pathlib.Path(os.environ['LOCALAPPDATA'])/'BioToolsKit'/'Dock'/'structure-tools.json'; p.parent.mkdir(parents=True,exist_ok=True); p.write_text(json.dumps({'python_executable':str(pathlib.Path(sys.executable).resolve())},indent=2),encoding='utf-8')"
if errorlevel 1 exit /b 1

echo.
echo Structure-preparation tools installed in:
echo   %TOOLS_ENV%
echo.
echo Restart BioToolsKit Dock so it discovers the new worker environment.
echo Your existing Dock .venv was not modified.
endlocal
