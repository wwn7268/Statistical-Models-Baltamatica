# Testing protocol

## Build and load checks

Follow the [Windows instructions](README.md) to prepare a working copy. The [build driver](c_bex_sources/Baltamatica_C_BEX_Toolbox/build_all.cmd) runs the per-group scripts in their own directories. The [test driver](c_bex_sources/Baltamatica_C_BEX_Toolbox/test_all.cmd) calls `%BALTAMATICA_HOME%\lib\baltamaticaCLI.exe -nodesktop -m smoke_test.m` in each directory. Check both the exit code and the ten distinct `SMOKE_PASS` markers, numbered 01 through 10.

## Representative numerical checks

Each [task directory](c_bex_sources/Baltamatica_C_BEX_Toolbox/) contains the executable assertions in its own `smoke_test.m`. Examples include the K-means objective, DBSCAN cluster count, GMM mixture weights, correlation on identical vectors, NMF reconstruction error, KNN predictions, Lasso coefficient bounds, an Isomap geodesic distance, Laplacian symmetry and resampling index bounds. These small cases test selected numerical behavior. The [performance experiments](../S3_benchmarks/README.md) have separate inputs and comparison criteria.

The [archived log](test_logs/toolbox_smoke_test.log) records ten successful groups in the original Windows environment. The runtime also reported that it could not open an AppData log there. That warning was retained for traceability. New checks must inspect their own process status and output.

See [known limitations](known_limitations.md) for checks outside this protocol.
