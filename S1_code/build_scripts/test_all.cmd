@echo off
setlocal

if not defined BALTAMATICA_HOME (
    echo ERROR: Set BALTAMATICA_HOME to the Baltamatica installation directory.
    exit /b 2
)
set "CLI=%BALTAMATICA_HOME%\lib\baltamaticaCLI.exe"
if not exist "%CLI%" (
    echo ERROR: baltamaticaCLI.exe was not found under BALTAMATICA_HOME.
    exit /b 1
)

pushd "%~dp0"
for %%D in (
    01_centroid_clustering
    02_density_message_clustering
    03_gmm_em
    04_correlation
    05_nmf
    06_knn
    07_lasso
    08_isomap_graph
    09_spectral_similarity
    10_resampling
) do (
    echo.
    echo ===== %%D =====
    pushd "%%D"
    "%CLI%" -nodesktop -m smoke_test.m
    if errorlevel 1 (
        popd
        popd
        exit /b 1
    )
    popd
)
popd

echo.
echo All Baltamatica smoke tests passed.
exit /b 0
