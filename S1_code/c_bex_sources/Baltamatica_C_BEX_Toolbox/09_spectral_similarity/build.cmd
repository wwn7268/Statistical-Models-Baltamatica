@echo off
call "..\build_bex.cmd" "spectral_similarity_bex_c.c"
exit /b %errorlevel%
