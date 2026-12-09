import json
from pathlib import Path

import numpy as np
from sklearn.datasets import make_moons


ROOT = Path(__file__).resolve().parent
SEED = 20260726


def generate_lasso():
    rng = np.random.default_rng(SEED)
    n = 25_000
    p = 80
    rho = 0.35
    covariance = rho ** np.abs(
        np.subtract.outer(np.arange(p), np.arange(p))
    )
    cholesky = np.linalg.cholesky(covariance)
    x = rng.standard_normal((n, p)) @ cholesky.T
    x -= x.mean(axis=0)
    x /= x.std(axis=0, ddof=0)

    beta = np.zeros(p)
    indices = np.array([0, 3, 7, 12, 20, 31, 45, 60])
    beta[indices] = np.array([2.5, -2.0, 1.6, -1.3, 1.0, -0.8, 0.65, -0.5])
    intercept = 1.25
    y = intercept + x @ beta + rng.normal(0.0, 0.8, size=n)

    np.savetxt(
        ROOT / "lasso_data.csv",
        np.column_stack((x, y)),
        delimiter=",",
        fmt="%.12g",
    )
    np.savetxt(ROOT / "lasso_true_beta.csv", beta, delimiter=",")
    metadata = {
        "seed": SEED,
        "n": n,
        "p": p,
        "rho": rho,
        "noise_sd": 0.8,
        "true_intercept": intercept,
        "lambda": 0.05,
        "max_iter": 5000,
        "tol": 1e-8,
        "warmups": 5,
        "trials": 20,
    }
    (ROOT / "lasso_metadata.json").write_text(
        json.dumps(metadata, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )


def generate_dbscan():
    x_core, _ = make_moons(
        n_samples=5_600,
        noise=0.045,
        random_state=SEED,
    )
    rng = np.random.default_rng(SEED + 1)
    noise = np.column_stack(
        (
            rng.uniform(-1.5, 2.5, 400),
            rng.uniform(-1.0, 1.5, 400),
        )
    )
    x = np.vstack((x_core, noise))
    np.savetxt(
        ROOT / "dbscan_data.csv",
        x,
        delimiter=",",
        fmt="%.12g",
    )
    metadata = {
        "seed": SEED,
        "n": int(x.shape[0]),
        "p": int(x.shape[1]),
        "eps": 0.08,
        "min_samples": 10,
        "warmups": 5,
        "trials": 20,
        "python_algorithm": "kd_tree",
        "python_n_jobs": 1,
    }
    (ROOT / "dbscan_metadata.json").write_text(
        json.dumps(metadata, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )


if __name__ == "__main__":
    generate_lasso()
    generate_dbscan()
    print("Generated Lasso and DBSCAN benchmark data.")
