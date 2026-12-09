# Benchmark protocol

The values in manuscript v2.4.1 are the frozen v2.2.x benchmark results. This protocol documents the timed regions and repetition rules; it does not represent a new benchmark run.

## Common timing boundary

Input generation/reading, imports, BEX loading, compilation or first JIT compilation, plotting, and result writing are outside the timed region. Each formal observation times the model computation that produces the reported result. Means are arithmetic means and the reported standard deviations are sample standard deviations (`ddof=1`) over formal observations.

## K-means

- Seed `20260725`; four overlapping clusters in two dimensions; scales 3,000, 30,000, and 120,000.
- Every implementation receives the same five explicit initial-center sets, `K=4`, and a maximum of 100 iterations. No implementation may draw a more favorable initialization.
- Each method is warmed once at the 3,000-row scale. Formal trial counts at the three scales are 10, 7, and 5.
- The custom script/C/C++ paths stop when labels no longer change. Python uses `tol=0.0`; the Baltamatica native function and R retain their implementation-specific convergence rules. Initialization and maximum iterations are fully aligned, while tolerance is only aligned as closely as the interfaces permit.
- Correctness is checked by aligned labels, recomputed SSE, centers, iteration output where available, and ARI. At 120,000 rows all labels agree after label alignment and SSE is `267519.485642`.
- R batch timing: one timed batch sequentially calls `stats::kmeans(..., nstart=1, algorithm="Lloyd")` for all five fixed center sets and retains the minimum-SSE fit. The batch is repeated 20, 5, and 2 times at the three scales to improve timer stability; elapsed time is divided by the batch count. Thus one reported R observation represents the complete five-start procedure, not one single-start call.

## Distance correlation

- Seed `20260725`; nonlinear paired data at 500, 1,000, and 2,500 observations.
- Every method receives five warmups. Formal counts are stored by script and raw-result row. At 2,500 observations the C-BEX endpoint uses 100 formal observations and Python `dcor` uses 150.
- Correctness is checked against the common distance-correlation value `0.465203207172` and absolute differences.
- The streaming C-BEX implementation retains quadratic time but linear auxiliary space; Python `dcor` uses its specialized one-dimensional algorithm.

## Lasso and DBSCAN

- Seed `20260726`; five warmups and 20 formal trials for each implementation.
- Lasso uses 25,000 observations, 80 predictors and `lambda=0.05`; objective and coefficient differences are checked.
- DBSCAN uses 6,000 two-dimensional observations; labels, cluster/noise counts and ARI are checked. Incremental peak RSS is sampled every 2 ms for the launcher and recursive child processes.

## Interpretation

The results apply only to the documented machine, software versions, data and parameter combinations. They compare complete matched statistical tasks, not language names in isolation.
