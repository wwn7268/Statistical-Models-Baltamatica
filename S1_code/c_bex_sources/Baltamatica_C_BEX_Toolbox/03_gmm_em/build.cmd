@echo off
call "..\build_bex.cmd" "gmm_em_bex_c.c"
exit /b %errorlevel%
