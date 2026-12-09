@echo off
call "..\build_bex.cmd" ^
    "dbscan_bex_c.c" ^
    "affinity_propagation_bex_c.c"
exit /b %errorlevel%
