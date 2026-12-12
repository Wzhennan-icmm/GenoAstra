@echo off
rem GenoAstra graphical interface (Windows): starts mumsyn-gui inside WSL; it opens in the browser of Windows.
rem Keep this window open while you use GenoAstra; close it to quit. The installer fills in the WSL system and
rem the installation folder below (the shortcuts start GenoAstra.exe; this file is the other way to start).
rem Plain ASCII on purpose: cmd.exe reads a batch file in the code page of the console, and other characters can
rem stop it. The messages of GenoAstra (Chinese) come from Linux.
title GenoAstra
"%SystemRoot%\System32\wsl.exe" -d @DISTRO@ -e "@PREFIX@/bin/mumsyn-gui" --login-env || goto failed
exit /b 0
:failed
echo.
echo GenoAstra did not start: see the messages above.
echo If WSL reports an error, open "@DISTRO@" once from the Start menu, then start GenoAstra again.
echo Otherwise run the GenoAstra installer again.
pause
exit /b 1
