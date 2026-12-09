@echo off
setlocal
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
    echo ########################################
    echo Building %%D
    echo ########################################
    pushd "%%D"
    call build.cmd
    if errorlevel 1 (
        popd
        popd
        exit /b 1
    )
    popd
)

popd
echo.
echo All BEX modules built successfully.
exit /b 0
