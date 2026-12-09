@echo off
call "..\build_bex.cmd" ^
    "pearson_corr_bex_c.c" ^
    "distance_correlation_bex_c.c" ^
    "kendall_tau_bex_c.c"
exit /b %errorlevel%
