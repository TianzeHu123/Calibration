@echo off
setlocal
set "PYTHONPATH="
set "PYTHONHOME="
set "PYTHONNOUSERSITE=1"
chcp 65001 >nul
cd /d "%~dp0"
if errorlevel 1 exit /b 1

set "STM_VENV=%~dp0._stm_calib_env"
set "STM_PY=%STM_VENV%\Scripts\python.exe"
set "STM_ENTRY=%~dp0STM_PICOLITH_Calibration_Exe_GUI.py"
set "STM_OUTPUT=%~dp0dist\STM_Calib_PicoLITH_2D_Auto.exe"

echo STM_Calib_PicoLITH_2D_Auto Build ^(PyInstaller^)
echo [INFO] Entry: "%STM_ENTRY%"
echo [INFO] Output: "%STM_OUTPUT%"

if not exist "%STM_ENTRY%" (
  echo [ERROR] GUI entry file is missing.
  exit /b 1
)
if exist "%STM_PY%" goto validate_environment

where py >nul 2>nul
if errorlevel 1 (
  echo [ERROR] Install a standalone Python 3.10+ with the Python launcher.
  exit /b 1
)
set "STM_BASE_PY="
for /f "delims=" %%P in ('py -3 -c "import sys; print(sys.executable)"') do set "STM_BASE_PY=%%P"
if not defined STM_BASE_PY (
  echo [ERROR] Cannot resolve the standalone Python executable.
  exit /b 1
)
call :check_python "%STM_BASE_PY%"
if errorlevel 1 exit /b 1

echo [STEP] Create project virtual environment: "%STM_VENV%"
"%STM_BASE_PY%" -m venv "%STM_VENV%"
if errorlevel 1 (
  echo [ERROR] Failed to create the project virtual environment.
  exit /b 1
)

:validate_environment
call :check_python "%STM_PY%"
if errorlevel 1 exit /b 1
"%STM_PY%" -c "import sys; sys.exit(0 if sys.prefix != sys.base_prefix else 1)"
if errorlevel 1 (
  echo [ERROR] The project Python must be an isolated virtual environment.
  exit /b 1
)
"%STM_PY%" -c "import tkinter" >nul 2>nul
if errorlevel 1 (
  echo [ERROR] This Python lacks Tkinter. Use a standalone Python with Tcl/Tk support.
  exit /b 1
)

echo [STEP] Check installed dependencies
call :check_dependencies
if not errorlevel 1 goto build

"%STM_PY%" -m pip --version >nul 2>nul
if errorlevel 1 (
  echo [ERROR] pip is missing from the project virtual environment.
  exit /b 1
)
echo [STEP] Install missing dependencies into: "%STM_VENV%"
"%STM_PY%" -m pip install pyinstaller numpy scipy scikit-image matplotlib pillow
if errorlevel 1 (
  echo [ERROR] Dependency installation failed. Check network access and retry.
  exit /b 1
)
call :check_dependencies
if errorlevel 1 (
  echo [ERROR] Dependencies still cannot be imported after installation.
  exit /b 1
)

:build
echo [INFO] Required dependencies are available; no package upgrade is requested.
echo [STEP] Build executable
"%STM_PY%" -m PyInstaller --noconfirm --onefile --windowed ^
  --name STM_Calib_PicoLITH_2D_Auto ^
  --runtime-tmpdir . ^
  --hidden-import PIL.TiffImagePlugin ^
  "%STM_ENTRY%"
if errorlevel 1 (
  echo [ERROR] Build failed.
  exit /b 1
)
if not exist "%STM_OUTPUT%" (
  echo [ERROR] PyInstaller finished without the expected executable.
  exit /b 1
)
echo [OK] Build complete: "%STM_OUTPUT%"
echo [INFO] Verify image import and PicoLITH XML export before instrument use.
exit /b 0

:check_python
echo [INFO] Checking Python: "%~1"
"%~1" -c "import sys; paths=(sys.executable, getattr(sys, 'base_prefix', sys.prefix), getattr(sys, '_base_executable', '')); print('Python:', sys.version.split()[0]); print('Base prefix:', paths[1]); print('Base executable:', paths[2]); sys.exit(0 if sys.version_info >= (3, 10) and not any('blender' in str(p).lower() for p in paths) else 1)"
if errorlevel 1 (
  echo [ERROR] Python must be version 3.10+ and must not originate from Blender.
  exit /b 1
)
exit /b 0

:check_dependencies
"%STM_PY%" -c "import PyInstaller, numpy, scipy, skimage, matplotlib, PIL; from PIL import TiffImagePlugin" >nul 2>nul
exit /b %errorlevel%
