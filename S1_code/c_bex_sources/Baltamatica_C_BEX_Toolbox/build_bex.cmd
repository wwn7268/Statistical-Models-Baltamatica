@echo off
setlocal

if not defined BALTAMATICA_HOME (
    echo ERROR: Set BALTAMATICA_HOME to the Baltamatica installation directory.
    exit /b 2
)
set "BEX=%BALTAMATICA_HOME%\lib\bex.exe"
set "VSWHERE=%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe"

if "%~1"=="" (
    echo Usage: build_bex.cmd source1.c [source2.c ...]
    exit /b 2
)
if not exist "%BEX%" (
    echo ERROR: bex.exe was not found under BALTAMATICA_HOME.
    exit /b 1
)
if not exist "%VSWHERE%" (
    echo ERROR: vswhere.exe was not found.
    exit /b 1
)

set "VSROOT="
for /f "usebackq tokens=*" %%I in (`"%VSWHERE%" -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath`) do (
    set "VSROOT=%%I"
)
if not defined VSROOT (
    echo ERROR: Visual Studio C/C++ Build Tools were not found.
    exit /b 1
)

call "%VSROOT%\VC\Auxiliary\Build\vcvars64.bat"
if errorlevel 1 exit /b %errorlevel%

:build_next
if "%~1"=="" goto build_done
echo.
echo === Building %~1 ===
"%BEX%" -v "CFLAGS=/O2 /std:c11" "%~1"
if errorlevel 1 exit /b %errorlevel%
shift
goto build_next

:build_done
exit /b 0
