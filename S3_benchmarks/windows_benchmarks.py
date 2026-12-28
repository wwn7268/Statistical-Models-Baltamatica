"""Rebuild the Windows benchmarks, or check fresh outputs without re-timing anything."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd

from reproduce import (DCOR, KMEANS, RAW, ROOT, SCRIPTS, SUMMARY, TIMES, check_partition,
                       check_two_tasks, load, read, record, require)


def verify_simulations(work):
    """Verify generated data after CSV round-trip, outside all timed regions."""
    import random
    from sklearn.cluster import kmeans_plusplus

    x = load(work / "kmeans_regenerated.csv")
    np.testing.assert_array_equal(x, load(SCRIPTS / "kmeans_overlap_120k.csv"))
    starts = np.vstack([kmeans_plusplus(x, n_clusters=4, random_state=2026+i)[0]
                        for i in range(5)])
    np.testing.assert_array_equal(starts, load(SCRIPTS / "kmeans_common_initial_centers.csv"))

    rng = random.Random(20260725)
    pairs = []
    for _ in range(1250):
        u = rng.uniform(0.02, 2.0)
        y = u * u + rng.gauss(0.0, 0.35)
        pairs.extend([(u, y), (-u, y)])
    rng.shuffle(pairs)
    np.testing.assert_array_equal(pairs, load(SCRIPTS / "distance_correlation_nonlinear_2500.csv"))
    print("PASS: regenerated K-means data (120,000), five starts and 2,500 dCor pairs.", flush=True)


def measure(work):
    """No archived BEX executable or archived outcome is copied into this work tree."""
    if os.name != "nt" or not os.environ.get("BALTAMATICA_HOME"):
        raise RuntimeError("Set BALTAMATICA_HOME on Windows. Also provide Rscript on PATH.")
    cli = Path(os.environ["BALTAMATICA_HOME"]).resolve() / "lib/baltamaticaCLI.exe"
    r = shutil.which("Rscript")
    if not cli.is_file() or not r:
        raise FileNotFoundError("Check BALTAMATICA_HOME and Rscript.")
    env = os.environ.copy()
    for key in ("OMP", "OPENBLAS", "MKL", "NUMEXPR", "NUMBA", "BLIS"):
        env[key + "_NUM_THREADS"] = "1"
    env.update(VECLIB_MAXIMUM_THREADS="1", PYTHONUTF8="1")
    src = ROOT.parent / "S1_code/c_bex_sources/Baltamatica_C_BEX_Toolbox"
    shutil.copytree(SCRIPTS, work, ignore=shutil.ignore_patterns("*.bexw64", "__pycache__", ".numba*"))
    build = work / "toolbox"
    shutil.copytree(src, build, ignore=shutil.ignore_patterns("*.bexw64", "*.obj", "*.lib", "*.exp"))

    def run(name, *args, cwd=work, marker=None):
        log = work / (name + ".log")
        print(name, flush=True)
        with log.open("wb") as stream:
            proc = subprocess.run(args, cwd=cwd, env=env, stdout=stream, stderr=subprocess.STDOUT)
        if proc.returncode or (marker and marker.encode() not in log.read_bytes()):
            raise RuntimeError(f"{name} failed: see {log}")
        return log

    run("build_c", "cmd.exe", "/d", "/c", "build_all.cmd", cwd=build)
    run("build_cpp", "cmd.exe", "/d", "/c", "build_kmeans_cpp_bex.cmd")
    log = run("tests", "cmd.exe", "/d", "/c", "test_all.cmd", cwd=build).read_bytes()
    require(all(f"SMOKE_PASS {i:02d} ".encode() in log for i in range(1, 11)), "native smoke tests")
    require(len(list(build.glob("*/*.bexw64"))) == 18, "native C module count")
    for name in ("kmeans", "distance_correlation", "dbscan", "lasso_cd"):
        binary, = build.glob(f"*/{name}_bex_c.bexw64")
        shutil.copy2(binary, work / binary.name)

    py = sys.executable
    run("kmeans_inputs", cli, "-nodesktop", "-m", "rebuild_kmeans.m", marker="Wrote 120000 rows")
    verify_simulations(work)
    run("data", py, "generate_benchmark_data.py")
    for task in ("lasso", "dbscan"):
        run(task + "_bex", py, "run_bex_with_peak_memory.py", f"benchmark_{task}_bex.m",
            f"{task}_ready.marker", f"{task}_bex_memory.json", marker=task.upper()+"_BEX_DONE")
        run(task + "_python", py, f"benchmark_{task}_python.py")
    for task in ("distance_correlation", "kmeans"):
        run(task + "_baltamatica", cli, "-nodesktop", "-m", f"benchmark_{task}_multiscale.m",
            marker="benchmark complete.")
        run(task + "_python", py, f"benchmark_{task}_multiscale_python.py")
    run("kmeans_r", r, "--vanilla", "r_kmeans_v2.1.R", "kmeans_overlap_120k.csv",
        "kmeans_common_initial_centers.csv", "kmeans_r_multiscale_raw.csv",
        "kmeans_r_full_labels.csv", "kmeans_r_full_centers.csv", "r_kmeans_summary.csv")
    run("dcor_r", r, "--vanilla", "r_distance_correlation_v2.1.R",
        "distance_correlation_nonlinear_2500.csv", "distance_correlation_r_multiscale_raw.csv",
        "r_dcor_summary.csv")


def observations(work, task):
    km = task == "kmeans"
    eng = "baltamatica" if km else "bex"
    file = task + "_{}_multiscale_raw.csv"
    columns = ["n", "method", "trial", "seconds", "sse", "best", "total"] if km else [
        "n", "trial", "seconds", "distance_correlation", "dcov2", "vx", "vy", "status"]
    native = pd.DataFrame(load(work / file.format(eng)), columns=columns)
    py = read(work / file.format("python"))
    r = read(work / file.format("r"))
    if km:
        native["implementation"] = native.method.map(dict(enumerate(list(KMEANS.values())[:4], 1)))
    else:
        require((native.status == 1).all(), "C-BEX distance correlation status")
        native["implementation"] = DCOR["C-BEX"]
    data = pd.concat([native, py, r], ignore_index=True)
    data["implementation"] = data.implementation.replace({
        "Python dcor AVL+Numba": DCOR["Python dcor"], "Pure Python loops": "纯 Python 循环",
        "R native matrix": "R 原生矩阵", "Pure R byte-code loops": "纯 R 字节码循环"})
    keys = ["implementation", "n"]
    expected = read(SUMMARY / f"{task}_multiscale_summary.csv").set_index(keys)
    require(data.implementation.notna().all() and np.isfinite(data.seconds).all()
            and data.seconds.ge(0).all(), task + " measurements")
    groups = data.groupby(keys)
    require(set(groups.groups) == set(expected.index), task + " methods and sizes")
    for key, trials in groups:
        target = expected.loc[key]
        require(sorted(trials.trial) == list(range(1, int(target.trials) + 1)), f"{key}: trial IDs")
        if km:
            # Native writematrix uses six significant digits, not six decimal places.
            np.testing.assert_allclose(trials.sse, target.sse_mean, rtol=5e-6, atol=0)
        else:
            np.testing.assert_allclose(trials.distance_correlation, target.distance_correlation_mean,
                                       rtol=0, atol=1e-11)
    summary = groups.seconds.agg(trials="size", mean_seconds="mean", std_seconds="std")
    summary.to_csv(work / (task + "_local_summary.csv"), encoding="utf-8-sig")
    return data, summary


def summarize(work):
    for name in ("kmeans_overlap_120k.csv", "kmeans_common_initial_centers.csv",
                 "distance_correlation_nonlinear_2500.csv"):
        np.testing.assert_array_equal(load(work / name), load(SCRIPTS / name))
    x = load(work / "kmeans_overlap_120k.csv")
    reference = load(RAW / "kmeans_baltamatica_full_labels.csv")[:, 3]
    labels = np.column_stack([load(work / f"kmeans_{name}_full_labels.csv")
                              for name in ("baltamatica", "python", "r")])
    require(labels.shape == (120000, 6), "six K-means partitions")
    sses = [check_partition(x, a, reference) for a in labels.T]
    km_raw, km = observations(work, "kmeans")
    dc_raw, dc = observations(work, "distance_correlation")
    values = dc_raw[dc_raw.n == 2500].groupby("implementation").distance_correlation.mean()
    require(len(values) == 7 and (values.round(12) == 0.465203207172).all(), "distance correlation")
    delta = (values - values[DCOR["Python dcor"]]).abs()
    lasso, db = check_two_tasks(work)
    rss = record(work / "dbscan_bex_memory.json")["incremental_peak_mb"]
    published = read(SUMMARY / "table7_source_data_v2.3.csv")
    rows = []
    for r in published.itertuples():
        if r.experiment == "K-means":
            v = km.loc[(KMEANS[r.implementation], 120000)]
        elif r.experiment == "Distance correlation":
            v = dc.loc[(DCOR[r.implementation], 2500)]
        else:
            method = "bex" if r.implementation == "Baltamatica C-BEX" else "python"
            t = load(work / f"{r.experiment.lower()}_{method}_times.csv")
            require(t.shape == (20,) and np.isfinite(t).all() and (t >= 0).all(), r.experiment + " trials")
            v = pd.Series([t.size, t.mean(), t.std(ddof=1)], index=["trials", *TIMES])
        rows.append([r.experiment, r.implementation, r.scale, int(v.trials), r.mean_seconds,
                     r.std_seconds, v.mean_seconds, v.std_seconds])
    total = len(km_raw) + len(dc_raw) + sum(row[3] for row in rows if row[0] in ("Lasso", "DBSCAN"))
    require(total == 2309 and len(rows) == 12, "all trials and Table 7")
    table = pd.DataFrame(rows, columns=["experiment", "implementation", "scale", "trials",
                                       "paper_mean_s", "paper_sd_s", "local_mean_s", "local_sd_s"])
    table.to_csv(work / "table7_local_vs_archive.csv", index=False, encoding="utf-8-sig")
    checks = {
        "formal_trials": total,
        "kmeans_sse": sses[0], "kmeans_all_partitions_equal": True,
        "kmeans_script_over_c": km.at[(KMEANS["Baltamatica .m"], 120000), "mean_seconds"]
                                 / km.at[(KMEANS["C-BEX"], 120000), "mean_seconds"],
        "dcor_c_over_python": dc.at[(DCOR["C-BEX"], 2500), "mean_seconds"]
                                / dc.at[(DCOR["Python dcor"], 2500), "mean_seconds"],
        "dcor_values_by_method": values.to_dict(),
        "dcor_max_abs_diff_vs_dcor": float(delta.max()), "dcor_largest_diff_method": delta.idxmax(),
        "dcor_c_abs_diff_vs_dcor": float(delta[DCOR["C-BEX"]]),
        "lasso_objective": lasso["objective"],
        "lasso_max_beta_difference": lasso["max_abs_beta_difference_vs_bex"],
        "dbscan_clusters": db["cluster_count"], "dbscan_noise": db["noise_count"],
        "dbscan_ari": db["adjusted_rand_vs_bex"],
        "dbscan_bex_process_tree_mib": rss, "dbscan_python_process_mib": db["incremental_peak_mb"],
    }
    (work / "local_checks.json").write_text(json.dumps(checks, ensure_ascii=False, indent=2)
                                             + "\n", encoding="utf-8")
    print("PASS: 2,309 fresh trials, six K-means partitions, seven dCor methods, Lasso and DBSCAN.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True, help="New work directory outside S3")
    parser.add_argument("--summarize-only", action="store_true", help="Check an existing fresh run")
    args = parser.parse_args()
    work = args.output_dir.resolve()
    if work.is_relative_to(ROOT):
        parser.error("Do not use the original archive as a work directory.")
    if not args.summarize_only:
        if work.exists():
            parser.error("Choose a new directory or use --summarize-only to avoid re-timing.")
        measure(work)
    summarize(work)


if __name__ == "__main__":
    main()
