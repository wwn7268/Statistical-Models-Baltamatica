"""Reproduce the case study and rebuild Table 7. Additional runs are opt-in."""
from pathlib import Path
from importlib import metadata, util
import argparse
import csv
import json
import os
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
S2 = ROOT / "S2_2025C_Q1"
S3 = ROOT / "S3_benchmarks"
S4 = ROOT / "S4_figures"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def figures_complete(folder):
    for number in range(1, 5):
        for ext in ("pdf", "svg", "png"):
            files = list(folder.glob(f"图{number}_*.{ext}"))
            require(len(files) == 1 and files[0].stat().st_size > 0,
                    f"Missing or ambiguous Figure {number} ({ext}) in {folder}")


def check_sources():
    import pandas as pd
    s1 = ROOT / "S1_code"
    with (ROOT / "S6_documentation/function_manifest.tsv").open(encoding="utf-8-sig") as stream:
        entries = list(csv.DictReader(stream, delimiter="\t"))
    require(len({r["function"] for r in entries}) == len(entries) == 18, "S6 manifest")
    for row in entries:
        source = ROOT / row["source_path"]
        binary = s1 / "windows_x64_binaries" / source.parent.name / (row["function"] + ".bexw64")
        require(source.is_file() and binary.is_file(), f"Missing files for {row['function']}")
    log = (s1 / "test_logs/toolbox_smoke_test.log").read_bytes()
    require(all(f"SMOKE_PASS {i:02d} ".encode() in log for i in range(1, 11)), "S1 log")
    print("S1/S6 PASS: 18 source/binary pairs, 10 archived test groups (no BEX executed).")

    figures_complete(S4 / "exported_figures")
    data = S4 / "source_data"
    draws = pd.read_csv(S2 / "deidentified_data/analysis_draw_level_deidentified.tsv", sep="\t")
    for kind, frame in [("within", draws), ("between", draws.drop_duplicates("patient_id"))]:
        points = pd.read_csv(data / f"figure_case_CQ1_v1.1_{kind}_points.tsv", sep="\t")
        pd.testing.assert_frame_equal(points, frame[points.columns].reset_index(drop=True),
                                      check_dtype=False, rtol=0, atol=1e-6)
    name = "final_WB_M4_REML_fixed_effects.tsv"
    pd.testing.assert_frame_equal(pd.read_csv(data / name, sep="\t"),
                                  pd.read_csv(S2 / "results" / name, sep="\t"))
    for task, engine in [("kmeans", "baltamatica"), ("distance_correlation", "bex")]:
        for method in (engine, "python", "r"):
            fname = f"{task}_{method}_multiscale_raw.csv"
            archive = f"r_{task}_v2.1.csv" if method == "r" else fname
            pd.testing.assert_frame_equal(pd.read_csv(data / fname),
                                          pd.read_csv(S3 / "raw_results" / archive), check_exact=True)
    print("S4 PASS: archived figures, both sets of points, coefficients and six timing files.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "reproduction_output")
    parser.add_argument("--xlsx", type=Path, help="Original Problem C workbook for the S2 fit")
    parser.add_argument("--python", action="store_true", help="Also run MixedLM and four Python benchmarks")
    parser.add_argument("--r", action="store_true", help="Also run nlme and two R benchmarks")
    parser.add_argument("--figures", action="store_true", help="Regenerate Figures 1-4 from archived data")
    parser.add_argument("--font", type=Path, help="Chinese font file for --figures")
    args = parser.parse_args()
    out = args.output_dir.expanduser().resolve()
    if any(out.is_relative_to(p.resolve()) for p in ROOT.glob("S[1-6]_*")) or out == ROOT:
        parser.error("Use a separate output directory outside the six archives.")
    if args.font and (not args.figures or not args.font.is_file()):
        parser.error("--font requires --figures and a path to a local font.")
    if args.xlsx and not args.xlsx.is_file():
        parser.error("Cannot find the local competition workbook.")
    packages = ["numpy", "pandas", "scipy"]
    if args.xlsx:
        packages.append("openpyxl")
    if args.figures:
        packages.append("matplotlib")
    if args.python:
        packages += ["sklearn", "numba", "statsmodels", "dcor", "threadpoolctl", "psutil"]
    missing = [name for name in packages if util.find_spec(name) is None]
    if missing:
        req = "requirements-full.txt" if len(packages) > 3 else "requirements.txt"
        parser.error(f"Missing {', '.join(missing)}. Run python -m pip install -r {req}")
    if args.r and not shutil.which("Rscript"):
        parser.error("Install R, nlme and energy, then add Rscript to PATH.")
    out.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, V5_CHECK_DIR=str(out / "crosschecks"), PYTHONUTF8="1",
               PYTHONDONTWRITEBYTECODE="1")
    for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "NUMBA_NUM_THREADS",
                 "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
        env[name] = "1"

    def run(*command):
        print("Running", Path(command[1]).name if command[0] == sys.executable else command[0], flush=True)
        subprocess.run(command, env=env, check=True)

    if args.r:
        run("Rscript", "--vanilla", "-e", 'stopifnot(requireNamespace("nlme"),requireNamespace("energy"))')
    check_sources()
    py = sys.executable
    scripts = S2 / "scripts"
    raw = ["--xlsx", args.xlsx.resolve()] if args.xlsx else []
    run(py, S2 / "reproduce.py", "--output-dir", out / "case", *raw)
    engines = []
    if args.python:
        run(py, scripts / "Python/crosscheck_wb_mixedlm.py")
        engines.append("--python")
    if args.r:
        run("Rscript", "--vanilla", scripts / "R/crosscheck_wb_lme.R")
        run("Rscript", "--vanilla", scripts / "R/fit_heteroscedasticity.R")
        run(py, scripts / "case_R2/compute_mixed_model_R2.py")
        engines.append("--r")
    run(py, S3 / "reproduce.py", "--output-dir", out / "benchmarks", *engines)
    if args.figures:
        font = ["--font", args.font.resolve()] if args.font else []
        run(py, S4 / "plotting_scripts/generate_revised_figures.py", "--output-dir", out / "figures", *font)
        figures_complete(out / "figures")
    versions = {"python": sys.version.split()[0]}
    for name in packages:
        dist = "scikit-learn" if name == "sklearn" else name
        versions[dist] = metadata.version(dist)
    summary = dict(case_input="workbook" if args.xlsx else "released table",
                   refit=["M1", "M2", "WB-M3", "WB-M4"], group_cv_folds=5,
                   record_cv="archived metrics", table7="archived timings",
                   native_bex_rerun=False, python_rerun=args.python, r_rerun=args.r,
                   figures_regenerated=args.figures, versions=versions)
    (out / "run_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print("PASS: all requested checks completed.", out)


if __name__ == "__main__":
    main()
