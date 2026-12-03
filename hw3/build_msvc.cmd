@echo off
setlocal
cd /d "%~dp0"
where cl >nul 2>nul
if errorlevel 1 (
  echo Run this file from an x64 Native Tools Command Prompt for Visual Studio.
  exit /b 1
)
cl /nologo /std:c11 /O2 /W4 /D_CRT_SECURE_NO_WARNINGS hw3.c /Fe:hw3.exe
exit /b %errorlevel%
