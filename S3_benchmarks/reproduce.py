"""Rebuild Table 7 from archived trials. Optional fresh runs use isolated copies."""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
RAW = ROOT / "raw_results"
SUMMARY = ROOT / "summarized_results"
SCRIPTS = ROOT / "scripts"
TIMES = ["mean_seconds", "std_seconds"]
KMEANS = {
    "Baltamatica .m": "北太天元 .m 基线",
    "Baltamatica native kmeans": "北太天元原生 kmeans",
    "C++ BEX": "C++ BEX",
    "C-BEX": "纯 C-BEX",
    "Python scikit-learn": "Python scikit-learn",
    "R stats::kmeans": "R stats::kmeans",
}
DCOR = {"Python dcor": "Python dcor（AVL+Numba）", "C-BEX": "纯 C-BEX"}


def require(ok, what):
    if not ok:
        raise ValueError(f"Check failed: {what}")


def read(path):
    # Round-trip parsing is the default in pandas 3.1 and later.
    options = {"float_precision": "round_trip"} if np.lib.NumpyVersion(pd.__version__) < "3.1.0" else {}
    return pd.read_csv(path, encoding="utf-8-sig", **options)


def load(path):
    return np.loadtxt(path, delimiter=",")


def record(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def multiscale(task):
    data = read(RAW / f"{task}_multiscale_all_raw.csv")
    ref = read(SUMMARY / f"{task}_multiscale_summary.csv").set_index(["implementation", "n"])
    require(data.seconds.ge(0).all() and len(data) == ref.trials.sum(), task + " raw records")
    groups = data.groupby(["implementation", "n"])
    for key, trials in groups:
        require(sorted(trials.trial) == list(range(1, int(ref.at[key, "trials"]) + 1)),
                f"{key} trial numbers")
    table = groups.seconds.agg(trials="size", mean_seconds="mean", std_seconds="std")
    np.testing.assert_allclose(table.loc[ref.index, TIMES], ref[TIMES], rtol=0, atol=1e-12)
    return data, table


def check_partition(x, labels, reference):
    """ARI is 1 iff the two nontrivial partitions coincide up to a label permutation."""
    require(labels.shape == reference.shape == (120000,), "K-means label count")
    pairs = np.unique(np.column_stack([labels, reference]), axis=0)
    require(len(pairs) == len(np.unique(labels)) == len(np.unique(reference)) == 4,
            "K-means partitions differ")
    sse = sum(np.square(group - group.mean(axis=0)).sum()
              for group in (x[labels == k] for k in np.unique(labels)))
    require(round(sse, 6) == 267519.485642, f"K-means SSE {sse}")
    return float(sse)


def check_two_tasks(folder):
    lasso = record(folder / "lasso_python_result.json")
    db = record(folder / "dbscan_python_result.json")
    objective = load(folder / "lasso_bex_result.csv")[81]
    require(abs(objective - 0.829088114953) < 1e-10 and
            abs(objective - lasso["objective"]) < 1e-10 and
            lasso["max_abs_beta_difference_vs_bex"] < 1e-8, "Lasso agreement")
    labels = load(folder / "dbscan_bex_labels.csv")
    require(len(labels) == 6000 and (labels == 0).sum() == db["noise_count"] == 304 and
            len(np.unique(labels[labels > 0])) == db["cluster_count"] == 2 and
            db["adjusted_rand_vs_bex"] == 1, "DBSCAN agreement")
    return lasso, db


def archived(out):
    km_raw, km = multiscale("kmeans")
    dc_raw, dc = multiscale("distance_correlation")
    x = load(SCRIPTS / "kmeans_overlap_120k.csv")
    labels = np.column_stack([load(RAW / f) for f in (
        "kmeans_baltamatica_full_labels.csv", "kmeans_python_full_labels.csv",
        "r_kmeans_full_labels_v2.1.csv")])
    require(labels.shape == (120000, 6), "six K-means implementations")
    ref = labels[:, 3]
    errors = [check_partition(x, a, ref) for a in labels.T]

    values = dc_raw.loc[dc_raw.n == 2500].groupby("implementation").distance_correlation.mean()
    delta = (values - values[DCOR["Python dcor"]]).abs()
    require(len(values) == 7 and (values.round(12) == 0.465203207172).all(), "distance correlation")
    lasso, db = check_two_tasks(RAW)
    rss = record(RAW / "dbscan_bex_memory.json")["incremental_peak_mb"]
    require(round(rss, 2) == 1.46 and round(db["incremental_peak_mb"], 2) == 9.30,
            "DBSCAN RSS (MiB)")

    rows = []
    for task, names, n, table in (("K-means", KMEANS, 120000, km),
                                  ("Distance correlation", DCOR, 2500, dc)):
        for name, key in names.items():
            r = table.loc[(key, n)]
            rows.append((task, name, int(r.trials), r.mean_seconds, r.std_seconds))

    extra = read(SUMMARY / "lasso_dbscan_summary_v2.1.csv")
    require(len(extra) == 4, "supplementary tasks")
    for r in extra.itertuples():
        method = "bex" if r.implementation == "Baltamatica C-BEX" else "python"
        t = load(RAW / f"{r.task.lower()}_{method}_times.csv")
        require(len(t) == r.trials == 20 and (t >= 0).all(), r.task + " trials")
        actual = [t.mean(), t.std(ddof=1)]
        np.testing.assert_allclose(actual, [r.mean_seconds, r.std_seconds], rtol=0, atol=1e-12)
        rows.append((r.task, r.implementation, len(t), *actual))

    keys = ["experiment", "implementation"]
    table = pd.DataFrame(rows, columns=[*keys, "trials", *TIMES]).set_index(keys)
    published = read(SUMMARY / "table7_source_data_v2.3.csv").set_index(keys)
    require(len(table) == 12 and table.index.equals(published.index), "Table 7 row labels")
    table.insert(0, "scale", published.scale)
    for i, key in enumerate(table.index):
        digits = 4 if key[0] == "K-means" else 6
        actual = table.iloc[i][TIMES].to_numpy(dtype=float)
        expected = published.iloc[i][TIMES].to_numpy(dtype=float)
        np.testing.assert_array_equal(actual.round(digits), expected, err_msg=str(key))
    checks = {
        "formal_trials": int(len(km_raw) + len(dc_raw) + extra.trials.sum()),
        "kmeans_sse": errors[0], "kmeans_all_partitions_equal": True,
        "kmeans_script_over_c": km.at[(KMEANS["Baltamatica .m"], 120000), "mean_seconds"]
                                 / km.at[("纯 C-BEX", 120000), "mean_seconds"],
        "dcor_c_over_python": dc.at[("纯 C-BEX", 2500), "mean_seconds"]
                                / dc.at[(DCOR["Python dcor"], 2500), "mean_seconds"],
        "dcor_max_abs_diff_vs_dcor": float(delta.max()), "dcor_largest_diff_method": delta.idxmax(),
        "dcor_c_abs_diff_vs_dcor": float(delta["纯 C-BEX"]),
        "lasso_objective": lasso["objective"],
        "lasso_max_beta_difference": lasso["max_abs_beta_difference_vs_bex"],
        "dbscan_clusters": db["cluster_count"], "dbscan_noise": db["noise_count"],
        "dbscan_ari": db["adjusted_rand_vs_bex"],
        "dbscan_bex_process_tree_mib": rss, "dbscan_python_process_mib": db["incremental_peak_mb"],
    }
    require(checks["formal_trials"] == 2309, "number of trials")
    v5 = record(SUMMARY / "key_results_v5.json")
    frozen = pd.DataFrame(v5["table7"]).set_index(keys)
    require(frozen.index.equals(table.index) and frozen.scale.equals(table.scale), "V5 summary labels")
    np.testing.assert_allclose(frozen[["trials", *TIMES]], table[["trials", *TIMES]],
                               rtol=0, atol=1e-12)
    for name, row in v5["dcor_at_n2500"].items():
        require(row["trials"] == dc.at[(name, 2500), "trials"], f"{name} trials")
        np.testing.assert_allclose([row["mean_seconds"], row["coefficient"]],
                                   [dc.at[(name, 2500), "mean_seconds"], values[name]],
                                   rtol=0, atol=1e-12)
    out.mkdir(parents=True, exist_ok=True)
    table.to_csv(out / "table7_recomputed.csv", encoding="utf-8-sig")
    (out / "archive_checks.json").write_text(json.dumps(checks, indent=2, ensure_ascii=False)
                                              + "\n", encoding="utf-8")
    print("PASS: 2,309 archived trials, 12 Table 7 rows, 24 time statistics and numerical checks.",
          flush=True)
    return x, ref


def trial_directory(engine):
    # On Windows the parent must also use long paths when it removes JIT cache files.
    root = Path(tempfile.gettempdir())
    if engine == "python" and os.name == "nt" and root.drive.endswith(":"):
        root = Path("\\\\?\\" + str(root.resolve()))
    return tempfile.TemporaryDirectory(dir=root)


def rerun(engine, target, x, ref):
    """Run archived drivers on copies. Leave both frozen inputs and paper results untouched."""
    env = os.environ.copy()
    for cap in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "NUMBA_NUM_THREADS",
                "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
        env[cap] = "1"
    with trial_directory(engine) as tmp:
        work = Path(tmp.removeprefix("\\\\?\\") if os.name == "nt" else tmp)
        for path in SCRIPTS.iterdir():
            if path.suffix in {".py", ".R"} or path.name in {
                "kmeans_overlap_120k.csv", "kmeans_common_initial_centers.csv",
                "distance_correlation_nonlinear_2500.csv",
            }:
                shutil.copyfile(path, work / path.name)

        def run(*args):
            subprocess.run(args, cwd=work, env=env, check=True)

        if engine == "python":
            # These two scripts compare scikit-learn estimates with the frozen C-BEX outputs.
            for f in ("lasso_bex_result.csv", "dbscan_bex_labels.csv"):
                shutil.copyfile(RAW / f, work / f)
            for stem in ("generate_benchmark_data", "benchmark_lasso_python", "benchmark_dbscan_python",
                         "benchmark_kmeans_multiscale_python", "benchmark_distance_correlation_multiscale_python"):
                run(sys.executable, stem + ".py")
            check_two_tasks(work)
            files = [p.name for p in work.glob("*_python_*") if p.suffix in {".csv", ".json"}]
            labels = "kmeans_python_full_labels.csv"
            corr = "distance_correlation_python_multiscale_raw.csv"
        else:
            labels = "r_labels.csv"
            corr = "r_dcor_trials.csv"
            files = ["r_kmeans_trials.csv", labels, "r_centers.csv", "r_kmeans_summary.csv",
                     corr, "r_dcor_summary.csv"]
            run("Rscript", "--vanilla", "r_kmeans_v2.1.R", "kmeans_overlap_120k.csv",
                "kmeans_common_initial_centers.csv", *files[:4])
            run("Rscript", "--vanilla", "r_distance_correlation_v2.1.R",
                "distance_correlation_nonlinear_2500.csv", *files[4:])

        check_partition(x, load(work / labels), ref)
        fresh = read(work / corr)
        values = fresh.loc[fresh.n == 2500].groupby("implementation").distance_correlation.mean()
        require(len(values) == 3 and np.allclose(values, 0.465203207172, atol=1e-11, rtol=0),
                f"{engine} distance correlation")
        target.mkdir(parents=True, exist_ok=True)
        for f in files:
            shutil.copyfile(work / f, target / f)
    print(f"PASS: {engine} numerical checks. New observations in {target}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT.parent / "reproduction_output" / "benchmarks")
    parser.add_argument("--python", action="store_true", help="rerun Python drivers, including dcor")
    parser.add_argument("--r", action="store_true", help="rerun R drivers with Rscript and energy")
    args = parser.parse_args()
    output = args.output_dir.resolve()
    if output.is_relative_to(ROOT):
        parser.error("Choose an output directory outside the S3 archive and scripts.")
    x, ref = archived(output)
    for engine in ("python", "r"):
        if getattr(args, engine):
            rerun(engine, output / engine, x, ref)


if __name__ == "__main__":
    main()
