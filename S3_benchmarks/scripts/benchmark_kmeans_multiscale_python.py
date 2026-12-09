from __future__ import annotations

import csv
import gc
import os
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("LOKY_MAX_CPU_COUNT", "1")

import numpy as np
from sklearn.cluster import KMeans
from threadpoolctl import threadpool_limits


ROOT = Path(__file__).resolve().parent
SIZES = (3000, 30000, 120000)
TRIAL_COUNTS = (10, 7, 5)
K = 4
MAX_ITERATIONS = 100
RESTARTS = 5


def load_starts() -> list[np.ndarray]:
    stacked = np.loadtxt(
        ROOT / "kmeans_common_initial_centers.csv",
        delimiter=",",
        dtype=np.float64,
    )
    return [
        stacked[i * K : (i + 1) * K].copy()
        for i in range(RESTARTS)
    ]


def fit_all_starts(
    data: np.ndarray, starts: list[np.ndarray]
) -> tuple[KMeans, list[int]]:
    best: KMeans | None = None
    iterations: list[int] = []
    for initial_centers in starts:
        model = KMeans(
            n_clusters=K,
            init=initial_centers,
            n_init=1,
            max_iter=MAX_ITERATIONS,
            tol=0.0,
            algorithm="lloyd",
        )
        model.fit(data)
        iterations.append(int(model.n_iter_))
        if best is None or model.inertia_ < best.inertia_:
            best = model
    assert best is not None
    return best, iterations


def main() -> None:
    data_all = np.loadtxt(
        ROOT / "kmeans_overlap_120k.csv",
        delimiter=",",
        dtype=np.float64,
    )
    starts = load_starts()
    rows: list[list[object]] = []
    full_model: KMeans | None = None

    with threadpool_limits(limits=1):
        fit_all_starts(data_all[:3000], starts)
        for n, trials in zip(SIZES, TRIAL_COUNTS, strict=True):
            data = data_all[:n]
            for trial in range(1, trials + 1):
                gc.collect()
                started = time.perf_counter()
                model, iterations = fit_all_starts(data, starts)
                elapsed = time.perf_counter() - started
                rows.append(
                    [
                        "Python scikit-learn",
                        n,
                        trial,
                        elapsed,
                        float(model.inertia_),
                        int(model.n_iter_),
                        int(sum(iterations)),
                    ]
                )
                if n == SIZES[-1]:
                    full_model = model

    with (ROOT / "kmeans_python_multiscale_raw.csv").open(
        "w", encoding="utf-8-sig", newline=""
    ) as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "implementation",
                "n",
                "trial",
                "seconds",
                "sse",
                "best_iterations",
                "total_iterations",
            ]
        )
        writer.writerows(rows)

    assert full_model is not None
    np.savetxt(
        ROOT / "kmeans_python_full_labels.csv",
        full_model.labels_.astype(np.int64) + 1,
        delimiter=",",
        fmt="%d",
    )
    np.savetxt(
        ROOT / "kmeans_python_full_centers.csv",
        full_model.cluster_centers_,
        delimiter=",",
        fmt="%.17g",
    )
    print("K-means multiscale Python benchmark complete.")


if __name__ == "__main__":
    main()
