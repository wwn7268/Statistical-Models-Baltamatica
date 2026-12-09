import os

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"

import json
import threading
import time
from pathlib import Path

import numpy as np
import psutil
from sklearn.linear_model import Lasso
from threadpoolctl import threadpool_limits


ROOT = Path(__file__).resolve().parent


class PeakSampler:
    def __init__(self):
        self.process = psutil.Process()
        self.baseline = self.process.memory_info().rss
        self.peak = self.baseline
        self.stop_event = threading.Event()
        self.thread = threading.Thread(target=self._sample, daemon=True)

    def _sample(self):
        while not self.stop_event.is_set():
            self.peak = max(self.peak, self.process.memory_info().rss)
            time.sleep(0.002)

    def start(self):
        self.thread.start()

    def stop(self):
        self.stop_event.set()
        self.thread.join()
        return {
            "baseline_rss_mb": self.baseline / (1024**2),
            "peak_rss_mb": self.peak / (1024**2),
            "incremental_peak_mb": (self.peak - self.baseline) / (1024**2),
            "sampling_interval_ms": 2,
        }


def new_model():
    return Lasso(
        alpha=0.05,
        fit_intercept=True,
        max_iter=5000,
        tol=1e-8,
        selection="cyclic",
        precompute=False,
        copy_X=True,
    )


data = np.loadtxt(ROOT / "lasso_data.csv", delimiter=",")
x = np.asfortranarray(data[:, :80])
y = data[:, 80]
del data

sampler = PeakSampler()
sampler.start()
with threadpool_limits(limits=1):
    for _ in range(5):
        model = new_model()
        model.fit(x, y)

    times = []
    for _ in range(20):
        model = new_model()
        start = time.perf_counter()
        model.fit(x, y)
        times.append(time.perf_counter() - start)
memory = sampler.stop()

times = np.asarray(times)
prediction = model.predict(x)
objective = (
    np.mean((y - prediction) ** 2) / 2.0
    + 0.05 * np.abs(model.coef_).sum()
)

bex_result = np.loadtxt(ROOT / "lasso_bex_result.csv", delimiter=",")
bex_beta = bex_result[:80]
bex_intercept = bex_result[80]
true_beta = np.loadtxt(ROOT / "lasso_true_beta.csv", delimiter=",")

result = {
    "implementation": "Python scikit-learn Lasso",
    "mean_seconds": float(times.mean()),
    "median_seconds": float(np.median(times)),
    "std_seconds": float(times.std(ddof=1)),
    "cv_percent": float(times.std(ddof=1) / times.mean() * 100.0),
    "min_seconds": float(times.min()),
    "max_seconds": float(times.max()),
    "trials": int(times.size),
    "warmups": 5,
    "objective": float(objective),
    "iterations": int(model.n_iter_),
    "max_abs_beta_difference_vs_bex": float(
        np.max(np.abs(model.coef_ - bex_beta))
    ),
    "abs_intercept_difference_vs_bex": float(
        abs(model.intercept_ - bex_intercept)
    ),
    "beta_rmse_vs_truth": float(
        np.sqrt(np.mean((model.coef_ - true_beta) ** 2))
    ),
    **memory,
}
(ROOT / "lasso_python_result.json").write_text(
    json.dumps(result, indent=2),
    encoding="utf-8",
)
np.savetxt(ROOT / "lasso_python_times.csv", times, delimiter=",")
print(json.dumps(result, indent=2))
