# Reproduction Notes

All timed implementations were limited to one thread using `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `VECLIB_MAXIMUM_THREADS=1`, and `NUMEXPR_NUM_THREADS=1`. Imports, file I/O, plotting, output writing, first BEX loading, and compilation were outside the timed region.

Set the local product path before compiling or invoking the command-line runtime:

```bat
set "BALTAMATICA_HOME=<installation directory>"
```

The R package library used for v2.1 was built locally from the official CRAN source packages with R 4.5.1. `energy 1.7-12`, `Rcpp 1.1.2`, and `gsl 2.1-9` all load under that R version; the retained logs contain no package-build-version warning.

The K-means and distance-correlation scripts in `S3_benchmarks/scripts` retain the original fixed data, initial centers, seeds, warmups, trial counts, and timing boundaries. The R v2.1 scripts accept explicit input and output paths. The Lasso and DBSCAN driver regenerates its data with seed `20260726` before benchmarking.
