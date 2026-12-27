@echo off
setlocal
if not defined PYTHON_EXE set "PYTHON_EXE=python"
"%PYTHON_EXE%" "%~dp0windows\run_case.py" public %*
exit /b %errorlevel%
