@echo off
setlocal

if not defined BALTAMATICA_HOME (
    echo ERROR: Set BALTAMATICA_HOME to the Baltamatica installation directory.
    exit /b 2
)
set "BEX=%BALTAMATICA_HOME%\lib\bex.exe"
set "VSWHERE=%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe"
if not exist "%BEX%" exit /b 1
if not exist "%VSWHERE%" exit /b 1

set "VSROOT="
for /f "usebackq tokens=*" %%I in (`"%VSWHERE%" -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath`) do set "VSROOT=%%I"
if not defined VSROOT exit /b 1
call "%VSROOT%\VC\Auxiliary\Build\vcvars64.bat"
if errorlevel 1 exit /b %errorlevel%

pushd "%~dp0"
"%BEX%" -v "CXXFLAGS=/O2 /EHsc" "kmeans_bex.cpp"
set "STATUS=%errorlevel%"
popd
exit /b %STATUS%
