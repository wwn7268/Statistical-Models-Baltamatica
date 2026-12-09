# S1 C-BEX code package

S1 contains the 18 C source implementations used by the article, their per-group and aggregate build scripts, representative numerical tests, and the Windows x64 `.bexw64` binaries built for Baltamatica 2025.0.0 / SDK API 3.9.

## Layout

- `c_bex_sources/Baltamatica_C_BEX_Toolbox/`: authoritative C source tree and local documentation.
- `build_scripts/`: collected build entry points.
- `smoke_tests/`: representative small-data numerical tests.
- `test_logs/`: retained execution log for the aggregate representative test run.
- `windows_x64_binaries/`: binaries produced in the documented environment; rebuild when SDK, compiler or platform changes.

The manuscript reports only the interface principle, function count and validation boundary. Operational details belong here so that a reader can reproduce or audit them without treating a test log as scientific evidence.
