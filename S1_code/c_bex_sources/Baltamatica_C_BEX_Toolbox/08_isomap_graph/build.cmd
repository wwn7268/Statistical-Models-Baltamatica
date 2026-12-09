@echo off
call "..\build_bex.cmd" "isomap_graph_bex_c.c"
exit /b %errorlevel%
