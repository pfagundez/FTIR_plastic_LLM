@echo off
REM Creates a local virtual environment (.venv) and installs the dependencies.
REM Usage (from this folder):  setup_env.bat

setlocal
where py >nul 2>nul
if %errorlevel%==0 (
    set "PY=py -3"
) else (
    set "PY=python"
)

%PY% --version >nul 2>nul
if errorlevel 1 (
    echo [ERROR] Python 3.8+ was not found. Install it from https://www.python.org/downloads/
    echo         and tick "Add python.exe to PATH" during installation.
    exit /b 1
)

echo Creating virtual environment in .venv ...
%PY% -m venv .venv || exit /b 1

echo Installing dependencies ...
".venv\Scripts\python.exe" -m pip install --upgrade pip || exit /b 1
".venv\Scripts\python.exe" -m pip install -r requirements.txt || exit /b 1

echo.
echo Done. Activate the environment with:
echo     .venv\Scripts\activate
endlocal
