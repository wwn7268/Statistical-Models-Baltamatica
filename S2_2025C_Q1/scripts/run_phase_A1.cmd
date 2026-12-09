@echo off
setlocal
chcp 65001 >nul

set "ROOT=%~dp0"
if not defined BALTAMATICA_CLI set "BALTAMATICA_CLI=<BALTAMATICA_HOME>\lib\baltamaticaCLI.exe"
if not defined PYTHON_EXE set "PYTHON_EXE=<USERPROFILE>\miniconda3\envs\research\python.exe"
if not defined RSCRIPT_EXE set "RSCRIPT_EXE=C:\Program Files\R\R-4.5.1\bin\Rscript.exe"

if not exist "%BALTAMATICA_CLI%" exit /b 1
if not exist "%PYTHON_EXE%" exit /b 1
if not exist "%RSCRIPT_EXE%" exit /b 1

call :run_bm "prepare_within_between.m" "prepare_within_between.log" "PREPARE_WITHIN_BETWEEN_PASS"
if errorlevel 1 exit /b 1
call :run_bm "fit_wb_models_ml.m" "fit_wb_models_ml.log" "WB_MODELS_ML_PASS"
if errorlevel 1 exit /b 1
call :run_bm "fit_final_ml_reml.m" "fit_final_ml_reml.log" "FINAL_ML_REML_PASS"
if errorlevel 1 exit /b 1
call :run_bm "fit_logit_sensitivity.m" "fit_logit_sensitivity.log" "LOGIT_SENSITIVITY_PASS"
if errorlevel 1 exit /b 1
call :run_bm "run_refined_group_cv.m" "run_refined_group_cv.log" "REFINED_GROUP_CV_PASS"
if errorlevel 1 exit /b 1

pushd "%ROOT%scripts\R"
"%RSCRIPT_EXE%" fit_heteroscedasticity.R > "%ROOT%logs\fit_heteroscedasticity.log" 2>&1
if errorlevel 1 (
  popd
  exit /b 1
)
"%RSCRIPT_EXE%" crosscheck_wb_lme.R > "%ROOT%logs\r_wb_crosscheck.log" 2>&1
if errorlevel 1 (
  popd
  exit /b 1
)
popd

pushd "%ROOT%scripts\Python"
"%PYTHON_EXE%" crosscheck_wb_mixedlm.py > "%ROOT%logs\python_wb_crosscheck.log" 2>&1
if errorlevel 1 (
  popd
  exit /b 1
)
"%PYTHON_EXE%" assemble_A1_outputs.py > "%ROOT%logs\assemble_A1_outputs.log" 2>&1
if errorlevel 1 (
  popd
  exit /b 1
)
"%PYTHON_EXE%" render_A1_figures.py > "%ROOT%logs\render_A1_figures.log" 2>&1
if errorlevel 1 (
  popd
  exit /b 1
)
popd

echo A1_RUN_ALL_PASS
exit /b 0

:run_bm
pushd "%ROOT%scripts\baltamatica"
"%BALTAMATICA_CLI%" -m "%~1" > "%ROOT%logs\%~2" 2>&1
popd
findstr /C:"%~3" "%ROOT%logs\%~2" >nul
if errorlevel 1 exit /b 1
exit /b 0
