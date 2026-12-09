@echo off
call "..\build_bex.cmd" ^
    "kfold_indices_bex_c.c" ^
    "bootstrap_indices_bex_c.c" ^
    "permutation_indices_bex_c.c" ^
    "pearson_resampling_bex_c.c"
exit /b %errorlevel%
