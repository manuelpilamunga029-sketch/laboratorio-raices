@echo off
chcp 65001 >nul
set PYTHONUTF8=1
cd /d "%~dp0"
if not exist demo.py cd codigo_y_datos
echo ===== Verificando Python =====
python --version
if errorlevel 1 (
  echo Python no esta instalado o no se encuentra.
  pause
  exit /b 1
)
echo.
echo ===== Instalando librerias (solo tarda la primera vez) =====
python -m pip install --user --disable-pip-version-check -q numpy scipy matplotlib mpmath
echo.
echo ===== Ejecutando demo.py =====
python demo.py
echo.
pause
