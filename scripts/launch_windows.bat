@echo off
setlocal
chcp 65001 >nul 2>&1
cd /d "%~dp0.."

set "PYTHONUTF8=1"
set "PYTHONIOENCODING=utf-8"

set "PY="
if exist ".venv\Scripts\python.exe" set "PY=.venv\Scripts\python.exe"
if not defined PY (where py >nul 2>nul && set "PY=py -3")
if not defined PY (where python >nul 2>nul && set "PY=python")

if not defined PY (
  echo 未找到 Python。请先安装 Python 3.9 或更高版本（勾选 Add Python to PATH）。
  echo https://www.python.org/downloads/
  pause
  exit /b 1
)

%PY% webui.py
if errorlevel 1 pause
