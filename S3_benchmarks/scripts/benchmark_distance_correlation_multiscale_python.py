from __future__ import annotations

import csv
import gc
import math
import os
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
cache = ROOT / ".numba_cache_multiscale"
if os.name == "nt" and cache.drive.endswith(":"):
    # dcor's generated cache names can exceed Win32 MAX_PATH even in a temporary directory.
    os.environ.setdefault("NUMBA_CACHE_DIR", "\\\\?\\" + str(cache))
else:
    os.environ.setdefault("NUMBA_CACHE_DIR", str(cache))
os.environ.setdefault("NUMBA_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import dcor
import numpy as np
from scipy.spatial.distance import pdist, squareform
from threadpoolctl import threadpool_limits


SIZES = (500, 1000, 2500)
TRIALS = {
    "Python dcor AVL+Numba": (500, 300, 150),
    "Python NumPy/SciPy": (100, 40, 15),
    "Pure Python loops": (10, 5, 3),
}


def dcor_fast(x: np.ndarray, y: np.ndarray) -> float:
    return float(
        dcor.distance_correlation(
            x,
            y,
            exponent=1,
            method=dcor.DistanceCovarianceMethod.AVL,
            compile_mode=dcor.CompileMode.COMPILE_CPU,
        )
    )


def centered_distance(values: np.ndarray) -> np.ndarray:
    distances = squareform(
        pdist(values.reshape(-1, 1), metric="euclidean"),
        checks=False,
    )
    row_means = distances.mean(axis=1)
    distances -= row_means[:, None]
    distances -= row_means[None, :]
    distances += float(row_means.mean())
    return distances


def dcor_numpy(x: np.ndarray, y: np.ndarray) -> float:
    ax = centered_distance(x)
    ay = centered_distance(y)
    scale = float(x.size * x.size)
    dcov2 = float(np.vdot(ax, ay)) / scale
    dvarx2 = float(np.vdot(ax, ax)) / scale
    dvary2 = float(np.vdot(ay, ay)) / scale
    return float(math.sqrt(dcov2 / math.sqrt(dvarx2 * dvary2)))


def dcor_pure(x_array: np.ndarray, y_array: np.ndarray) -> float:
    x = x_array.tolist()
    y = y_array.tolist()
    n = len(x)
    mean_x = [0.0] * n
    mean_y = [0.0] * n

    for i in range(n - 1):
        xi = x[i]
        yi = y[i]
        sum_x = mean_x[i]
        sum_y = mean_y[i]
        for j in range(i + 1, n):
            dx = abs(xi - x[j])
            dy = abs(yi - y[j])
            sum_x += dx
            mean_x[j] += dx
            sum_y += dy
            mean_y[j] += dy
        mean_x[i] = sum_x
        mean_y[i] = sum_y

    n2 = float(n * n)
    grand_x = sum(mean_x) / n2
    grand_y = sum(mean_y) / n2
    mean_x = [value / n for value in mean_x]
    mean_y = [value / n for value in mean_y]

    sum_ab = 0.0
    sum_aa = 0.0
    sum_bb = 0.0
    for i in range(n):
        diagonal_a = -2.0 * mean_x[i] + grand_x
        diagonal_b = -2.0 * mean_y[i] + grand_y
        sum_ab += diagonal_a * diagonal_b
        sum_aa += diagonal_a * diagonal_a
        sum_bb += diagonal_b * diagonal_b
        for j in range(i + 1, n):
            a = abs(x[i] - x[j]) - mean_x[i] - mean_x[j] + grand_x
            b = abs(y[i] - y[j]) - mean_y[i] - mean_y[j] + grand_y
            sum_ab += 2.0 * a * b
            sum_aa += 2.0 * a * a
            sum_bb += 2.0 * b * b

    dcov2 = sum_ab / n2
    dvarx2 = sum_aa / n2
    dvary2 = sum_bb / n2
    return math.sqrt(dcov2 / math.sqrt(dvarx2 * dvary2))


def main() -> None:
    data = np.loadtxt(
        ROOT / "distance_correlation_nonlinear_2500.csv",
        delimiter=",",
        dtype=np.float64,
    )
    methods = {
        "Python dcor AVL+Numba": dcor_fast,
        "Python NumPy/SciPy": dcor_numpy,
        "Pure Python loops": dcor_pure,
    }
    rows: list[list[object]] = []

    with threadpool_limits(limits=1):
        for method_name, function in methods.items():
            for size_index, n in enumerate(SIZES):
                x = data[:n, 0]
                y = data[:n, 1]
                for _ in range(5):
                    function(x, y)
                gc.collect()
                gc.disable()
                try:
                    for trial in range(1, TRIALS[method_name][size_index] + 1):
                        started = time.perf_counter()
                        value = function(x, y)
                        elapsed = time.perf_counter() - started
                        rows.append([method_name, n, trial, elapsed, value])
                finally:
                    gc.enable()

    with (ROOT / "distance_correlation_python_multiscale_raw.csv").open(
        "w", encoding="utf-8-sig", newline=""
    ) as handle:
        writer = csv.writer(handle)
        writer.writerow(
            ["implementation", "n", "trial", "seconds", "distance_correlation"]
        )
        writer.writerows(rows)
    print("Distance-correlation multiscale Python benchmark complete.")


if __name__ == "__main__":
    main()
