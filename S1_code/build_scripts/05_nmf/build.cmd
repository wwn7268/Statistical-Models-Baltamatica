@echo off
call "..\build_bex.cmd" "nmf_bex_c.c"
exit /b %errorlevel%
