@echo off
rem GenoAstra installer: runs install-windows.ps1 (WSL2, compilation, shortcuts)
powershell.exe -NoProfile -ExecutionPolicy Bypass -File "%~dp0install-windows.ps1" %*
