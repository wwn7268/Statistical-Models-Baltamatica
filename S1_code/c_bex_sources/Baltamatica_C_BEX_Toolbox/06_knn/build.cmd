@echo off
call "..\build_bex.cmd" "knn_predict_bex_c.c"
exit /b %errorlevel%
