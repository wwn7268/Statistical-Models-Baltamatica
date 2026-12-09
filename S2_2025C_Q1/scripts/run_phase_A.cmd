@echo off
setlocal
chcp 65001 >nul

set "ROOT=%~dp0"
if not defined BALTAMATICA_CLI set "BALTAMATICA_CLI=<BALTAMATICA_HOME>\lib\baltamaticaCLI.exe"
if not defined PYTHON_EXE set "PYTHON_EXE=<USERPROFILE>\miniconda3\envs\research\python.exe"
if not defined RSCRIPT_EXE set "RSCRIPT_EXE=C:\Program Files\R\R-4.5.1\bin\Rscript.exe"

if not exist "%BALTAMATICA_CLI%" (
  echo ERROR: Baltamatica CLI not found: %BALTAMATICA_CLI%
  exit /b 1
)
if not exist "%PYTHON_EXE%" (
  echo ERROR: Python not found: %PYTHON_EXE%
  exit /b 1
)
if not exist "%RSCRIPT_EXE%" (
  echo ERROR: Rscript not found: %RSCRIPT_EXE%
  exit /b 1
)

call :run_bm "03_baltamatica\preprocessing" "prepare_q1_data.m" "preprocessing.log" "PREPROCESSING_PASS"
if errorlevel 1 exit /b 1
call :run_bm "03_baltamatica\EDA" "run_eda.m" "eda.log" "EDA_PASS"
if errorlevel 1 exit /b 1
call :run_bm "03_baltamatica\regression" "run_ols_models.m" "ols_models.log" "OLS_MODELS_PASS"
if errorlevel 1 exit /b 1
call :run_bm "03_baltamatica\mixed_effects" "run_mixed_models.m" "mixed_models.log" "MIXED_MODELS_PASS"
if errorlevel 1 exit /b 1
call :run_bm "03_baltamatica\validation" "run_cross_validation.m" "cross_validation.log" "CROSS_VALIDATION_PASS"
if errorlevel 1 exit /b 1
call :run_bm "03_baltamatica\validation" "run_sensitivity.m" "sensitivity.log" "SENSITIVITY_PASS"
if errorlevel 1 exit /b 1

pushd "%ROOT%04_crosscheck\Python"
"%PYTHON_EXE%" crosscheck_mixedlm.py > "%ROOT%06_logs\python_crosscheck.log" 2>&1
popd
findstr /C:"PYTHON_CROSSCHECK_PASS" "%ROOT%06_logs\python_crosscheck.log" >nul
if errorlevel 1 exit /b 1

pushd "%ROOT%04_crosscheck\R"
"%RSCRIPT_EXE%" crosscheck_lme.R > "%ROOT%06_logs\r_crosscheck.log" 2>&1
popd
findstr /C:"R_CROSSCHECK_PASS" "%ROOT%06_logs\r_crosscheck.log" >nul
if errorlevel 1 exit /b 1

pushd "%ROOT%04_crosscheck\Python"
"%PYTHON_EXE%" compare_crosschecks.py > "%ROOT%06_logs\crosscheck_comparison.log" 2>&1
popd
findstr /C:"CROSSCHECK_COMPARISON_PASS" "%ROOT%06_logs\crosscheck_comparison.log" >nul
if errorlevel 1 exit /b 1

pushd "%ROOT%05_results"
"%PYTHON_EXE%" assemble_model_comparison.py > "%ROOT%06_logs\model_comparison.log" 2>&1
popd
findstr /C:"MODEL_COMPARISON_PASS" "%ROOT%06_logs\model_comparison.log" >nul
if errorlevel 1 exit /b 1

pushd "%ROOT%03_baltamatica\figures"
"%PYTHON_EXE%" render_figures.py > "%ROOT%06_logs\figure_render.log" 2>&1
popd
findstr /C:"FIGURE_RENDER_PASS" "%ROOT%06_logs\figure_render.log" >nul
if errorlevel 1 exit /b 1

if exist "%ROOT%06_logs\validate_phase_a.py" (
  pushd "%ROOT%06_logs"
  "%PYTHON_EXE%" validate_phase_a.py
  if errorlevel 1 (
    popd
    exit /b 1
  )
  popd
)

echo PHASE_A_RUN_ALL_PASS
exit /b 0

:run_bm
pushd "%ROOT%%~1"
"%BALTAMATICA_CLI%" -m "%~2" > "%ROOT%06_logs\%~3" 2>&1
popd
findstr /C:"%~4" "%ROOT%06_logs\%~3" >nul
if errorlevel 1 (
  echo ERROR: %~2 did not emit %~4. See 06_logs\%~3
  exit /b 1
)
exit /b 0
