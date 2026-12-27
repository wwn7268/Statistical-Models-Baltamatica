@echo off
setlocal

rem Build in a separate copy of the scripts directory. The original development
rem command explicitly requested /EHsc. The archived binary's flags are unknown.
set "KMEANS_FLAGS=/EHsc"
if /I "%~1"=="/O2" set "KMEANS_FLAGS=/O2 /EHsc"
if not "%~1"=="" if /I not "%~1"=="/O2" (
    echo Usage: build_kmeans_cpp_bex.cmd [/O2]
    exit /b 2
)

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
echo CXXFLAGS=%KMEANS_FLAGS%
"%BEX%" -v "CXXFLAGS=%KMEANS_FLAGS%" "kmeans_bex.cpp"
set "STATUS=%errorlevel%"
popd
exit /b %STATUS%
