@echo off
call "..\build_bex.cmd" ^
    "kmeans_bex_c.c" ^
    "kmedoids_bex_c.c" ^
    "fuzzy_cmeans_bex_c.c"
exit /b %errorlevel%
