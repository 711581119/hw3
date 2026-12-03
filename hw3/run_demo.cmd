@echo off
setlocal
cd /d "%~dp0"
if not exist results mkdir results
if not exist hw3.exe (
  echo Compile hw3.c first; see README.md.
  exit /b 1
)
if not exist input.wav (
  hw3.exe demo input.wav
  if errorlevel 1 exit /b 1
)
hw3.exe selftest results > results\selftest.txt
if errorlevel 1 (
  type results\selftest.txt
  exit /b 1
)
hw3.exe convert input.wav output.wav > results\conversion.txt
if errorlevel 1 exit /b 1
hw3.exe analyze input.wav output.wav results
if errorlevel 1 exit /b 1
python plot_results.py
if errorlevel 1 exit /b 1
type results\conversion.txt
echo Completed. See README.md, figures, and output.wav.
