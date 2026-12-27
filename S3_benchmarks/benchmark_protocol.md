# Benchmark protocol for Table 7 and Figures 3–4

See the [reproduction instructions](README.md) for commands. Paper timings are archived observations. Repeating the computation on a different machine tests numerical agreement and produces new timings.

## Timing and trial counts

Input generation and reading, imports, BEX loading, compilation or first JIT compilation, plotting, and output writing were outside the timed region. Means are arithmetic means. Standard deviations are sample standard deviations across formal observations (denominator `trials - 1`).

The six K-means implementations each have 10, 7 and 5 observations at 3,000, 30,000 and 120,000 rows. Both implementations of Lasso and DBSCAN have 20 observations each. The [distance-correlation records](raw_results/distance_correlation_multiscale_all_raw.csv) contain 3–500 observations per configuration. In particular, the 5–150 range in the introductory paragraph of Section 6 does not cover every scale and implementation.

| Distance correlation | n = 500 | n = 1,000 | n = 2,500 |
|---|---:|---:|---:|
| C-BEX | 500 | 250 | 100 |
| Python dcor, AVL + Numba | 500 | 300 | 150 |
| Python NumPy/SciPy | 100 | 40 | 15 |
| Pure Python | 10 | 5 | 3 |
| R energy | 30 | 15 | 8 |
| R matrix operations | 30 | 15 | 8 |
| Pure R byte-code loops | 10 | 5 | 3 |

## K-means

The archived input contains four overlapping clusters in two dimensions (generation seed 20260725). Each implementation uses the same five fixed initial-center sets, K = 4 and at most 100 iterations. The driver takes the smallest SSE across the five results. The Baltamatica script loops over the starts and invokes the selected implementation once per start. The seed argument to that driver is 2026. The initial centers are supplied explicitly.

Each method is warmed once at 3,000 rows. The custom script, C and C++ paths stop when labels no longer change. Python uses `tol=0.0`. The native Baltamatica and R functions retain their implementation-specific convergence rules. One R timed observation batches the full five-start Lloyd procedure 20, 5 or 2 times at each successive scale, then divides elapsed time by the batch count. For the 120,000-row input, all six partitions agree up to a permutation of labels (ARI = 1) and the recomputed SSE is 267519.485642. The [build notes](README.md) explain why the historical C++ optimization flags are uncertain.

## Distance correlation

Each implementation uses the same nonlinear input (generation seed 20260725) and five warmups. R batches 50/20/5 calls for energy, 30/10/2 for the native matrix method and 2/1/1 for byte-code loops at the three scales. The streaming C-BEX implementation uses quadratic time and linear auxiliary space. Python dcor uses the one-dimensional AVL algorithm.

At 2,500 rows, all seven implementations yield 0.465203207172 to 12 decimals. Relative to the mean coefficient produced by Python dcor, the C-BEX absolute difference is 3.55 × 10⁻¹⁵. The maximum absolute difference across all seven methods is 4.11 × 10⁻¹⁴ (R native matrix operations). The latter is the overall maximum reported in the paper. The [Table 7 source](summarized_results/table7_source_data_v2.3.csv) lists the C-BEX-specific difference.

## Lasso and DBSCAN

The generator uses seed 20260726. Each method receives five warmups. Lasso uses 25,000 observations, 80 predictors, lambda 0.05 and a single regularization value. The comparison checks the objective and coefficient differences. DBSCAN uses 6,000 two-dimensional observations, epsilon 0.08 and 10 minimum points. It checks clusters, noise counts and ARI.

Both memory samplers poll at a nominal 2 ms interval after data loading. The [BEX monitor](scripts/run_bex_with_peak_memory.py) sums the launcher and recursive child processes. The [Python monitor](scripts/benchmark_dbscan_python.py) measures the current process. Incremental peak RSS is the peak minus baseline in MiB. The archived DBSCAN values are 1.46 MiB and 9.30 MiB respectively. These measurements include runtime effects and should not be interpreted as isolated algorithm memory requirements.
