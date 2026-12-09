# Testing protocol

## Build and load check

1. Use the documented SDK API 3.9 include/library paths and MSVC 19.44 settings.
2. Run the aggregate or per-group build scripts.
3. Load the resulting `.bexw64` file in Baltamatica 2025.0.0 before running the corresponding numerical test.

## Representative numerical checks

The distributed test scripts cover ten task groups: centroid clustering, density/message clustering, GMM, correlation, NMF, KNN, Lasso, Isomap graph construction, spectral similarity, and resampling. Fixed small inputs are used to assert principal outputs such as labels, coefficients, objective values, dimensions, index ranges, and deterministic repeatability where applicable.

The retained aggregate log records ten `SMOKE_PASS` markers. It also records that the restricted execution context could not create a user AppData log; BEX loading and the numerical assertions still completed. This environment message is preserved for traceability and is not interpreted as an algorithm result.

## Interface checks

Each production-facing wrapper should validate input/output count, type, dimensions, non-emptiness where required, finite values, and parameter ranges before dereferencing data. Allocation failures and every early-exit cleanup path require separate review. The minimal manuscript example demonstrates only input/output count, real-double type and non-empty input by using the official `bxGetNumberOfElements` API.
