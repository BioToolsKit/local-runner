@echo off
setlocal
cd /d "%~dp0"

echo ==========================================
echo BioToolsKit Local Runner - Windows setup
echo ==========================================

where py >nul 2>&1
if errorlevel 1 (
    echo ERROR: The Windows Python Launcher was not found.
    echo Install 64-bit CPython 3.11 and the Python Launcher, then retry.
    exit /b 1
)

if not exist ".venv\Scripts\python.exe" (
    echo Creating Python 3.11 virtual environment...
    py -3.11 -m venv .venv
    if errorlevel 1 (
        echo ERROR: Could not create the Python 3.11 environment.
        exit /b 1
    )
)

call ".venv\Scripts\activate.bat"
if errorlevel 1 (
    echo ERROR: Could not activate the virtual environment.
    exit /b 1
)

echo Installing BioToolsKit and chemistry dependencies...
python -m pip install --upgrade pip
if errorlevel 1 exit /b 1

python -m pip install -e ".[chemistry]"
if errorlevel 1 exit /b 1

rem Clear any stale path override from an earlier manual setup.
set "BIOTOOLSKIT_VINA_BIN="

echo Installing the official AutoDock Vina Windows executable...
biotoolskit-runner install-vina
if errorlevel 1 exit /b 1

echo Verifying BioToolsKit, RDKit, Meeko and Vina...
biotoolskit-runner check --chemistry
if errorlevel 1 exit /b 1

echo.
echo BioToolsKit Local Runner setup completed successfully.
echo Start a new Command Prompt and activate the environment with:
echo   cd /d "%~dp0"
echo   call .venv\Scripts\activate.bat
echo.
