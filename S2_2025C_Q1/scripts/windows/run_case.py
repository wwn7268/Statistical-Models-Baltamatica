"""Run the paper's Baltamatica scripts in an isolated working tree (standard library)."""
import argparse
import csv
import math
import os
from pathlib import Path
import shutil
from statistics import stdev
import subprocess
import sys
import tempfile

CASE = Path(__file__).resolve().parents[2]
DATA = CASE / "deidentified_data"
SCRIPTS = CASE / "scripts" / "baltamatica"
ANALYSIS = Path("A1_refinement/scripts/baltamatica")
REGRESSION = Path("03_baltamatica/regression")
PREPROCESSING = Path("03_baltamatica/preprocessing")
EDA = Path("03_baltamatica/EDA")
RAW_STEPS = (
    (PREPROCESSING, "prepare_q1_data.m", "PREPROCESSING_PASS"),
    (EDA, "run_eda.m", "EDA_PASS"),
    (ANALYSIS, "prepare_within_between.m", "PREPARE_WITHIN_BETWEEN_PASS"),
)
MODEL_STEPS = (
    (REGRESSION, "run_ols_models.m", "OLS_MODELS_PASS"),
    (ANALYSIS, "check_interaction.m", "INTERACTION_TEST_PASS"),
    (ANALYSIS, "fit_wb_models_ml.m", "WB_MODELS_ML_PASS"),
    (ANALYSIS, "fit_final_ml_reml.m", "FINAL_ML_REML_PASS"),
    (ANALYSIS, "fit_logit_sensitivity.m", "LOGIT_SENSITIVITY_PASS"),
    (ANALYSIS, "run_refined_group_cv.m", "REFINED_GROUP_CV_PASS"),
)


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t" if path.suffix == ".tsv" else ","))


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def stage(work, raw):
    """Match relative paths in the upstream .m files without rewriting them."""
    a1 = work / "A1_refinement"
    for folder in ("01_raw_data", "02_clean_data", "05_results",
                   "A1_refinement/data", "A1_refinement/results"):
        (work / folder).mkdir(parents=True)
    paths = [(REGRESSION, "regression"), (ANALYSIS, "A1_refinement")]
    if raw:
        paths.extend([(PREPROCESSING, "preprocessing"), (EDA, "EDA")])
    for path, src in paths:
        shutil.copytree(SCRIPTS / src, work / path)
    for folder, script, _ in (RAW_STEPS if raw else ()) + MODEL_STEPS:
        if not (work / folder / script).is_file():
            raise FileNotFoundError(script)
    rows = read(DATA / "analysis_draw_level_deidentified.tsv")
    folds = read(DATA / "group_cv_folds.csv")
    subjects = {float(r["patient_id"]) for r in rows}
    if (len(rows) != 1020 or len(subjects) != 267 or len(folds) != len(subjects)
            or subjects != {float(r["woman_id"]) for r in folds}
            or {float(r["group_cv_fold"]) for r in folds} != {1, 2, 3, 4, 5}):
        raise ValueError("Expected 1,020 records, 267 unique subjects and five matched folds.")
    write_csv(a1 / "data/group_cv_folds.csv", folds)
    if not raw:
        write_csv(a1 / "data/within_between_variables.csv", rows)
        columns = {"draw_id": "draw_id", "woman_id": "patient_id",
                   "week": "Week", "bmi": "BMI", "y_pct": "Y"}
        write_csv(work / "02_clean_data/q1_main_draw_level.csv",
                  [{dst: row[src] for dst, src in columns.items()} for row in rows])
    return rows


def get_cli():
    command = os.environ.get("BALTAMATICA_CLI")
    if not command and os.environ.get("BALTAMATICA_HOME"):
        command = str(Path(os.environ["BALTAMATICA_HOME"]) / "lib/baltamaticaCLI.exe")
    executable = shutil.which(command or "baltamaticaCLI.exe")
    if not executable:
        raise FileNotFoundError("Set BALTAMATICA_CLI to the full path to baltamaticaCLI.exe.")
    return str(Path(executable).resolve())


def run_steps(cli, work, log_dir, steps):
    for folder, script, marker in steps:
        print(f"Running {script}", flush=True)
        log = log_dir / (Path(script).stem + ".log")
        with log.open("wb") as stream:
            proc = subprocess.run([cli, "-m", script], cwd=work / folder,
                                  stdout=stream, stderr=subprocess.STDOUT)
        if proc.returncode or marker.encode() not in log.read_bytes():
            raise RuntimeError(f"{script} did not complete ({proc.returncode}). See {log}")


def verify_raw(work, expected):
    eda = read(work / "05_results/m0_correlations.tsv")
    if not any(r["analysis_level"] == "draw_level" and r["method"] == "Pearson"
               and r["predictor"] == "gestational_week"
               and math.isclose(float(r["estimate"]), 0.1376, abs_tol=5e-5) for r in eda):
        raise ValueError("Unexpected draw-level Pearson correlation.")
    # A different patient ordering would pair the published folds with the wrong subjects.
    rows = read(work / "A1_refinement/data/within_between_variables.csv")
    if len(rows) != len(expected) or any(
        not math.isclose(float(a[key]), float(b[key]), abs_tol=1e-5, rel_tol=0)
        for a, b in zip(rows, expected)
        for key in ("patient_id", "draw_id", "Week", "BMI", "Y")
    ):
        raise ValueError("Cleaned records differ from the published sample. Check the workbook.")


def compare(results, filename, keys, fields, tolerance):
    def indexed(path):
        rows = read(path)
        data = {tuple(float(row[k]) if k == "fold" else row[k] for k in keys): row
                for row in rows}
        if not rows or len(data) != len(rows):
            raise ValueError(f"Missing or duplicate model rows in {path.name}")
        return data

    actual = indexed(results / filename)
    frozen = indexed(CASE / "results" / filename)
    if actual.keys() != frozen.keys():
        raise ValueError(f"Unexpected model rows in {filename}")
    for key, values in actual.items():
        for field in fields:
            if not math.isclose(float(values[field]), float(frozen[key][field]),
                                rel_tol=0, abs_tol=tolerance):
                raise ValueError(f"{filename} {key} {field}: got {values[field]}, "
                                 f"expected {frozen[key][field]} +/- {tolerance}")


def verify_results(output):
    # Some .m scripts catch fit failures internally, so a PASS marker alone is insufficient.
    ols = read(output / "ols_model_statistics.tsv")
    if not any(r["model"] == "M1_OLS_linear" and
               math.isclose(float(r["R2"]), 0.0465, abs_tol=5e-5) for r in ols):
        raise ValueError("Unexpected M1 R-squared.")
    interactions = {r["model"]: float(r["p_value"])
                    for r in read(output / "interaction_sensitivity.tsv")}
    for model, target in (("M2_plus_random_intercept", 0.037951),
                          ("historical_M3_plus_interaction", 0.150963)):
        if not math.isclose(interactions[model], target, abs_tol=0.0001):
            raise ValueError(f"Check interaction sensitivity: {model}")
    for filename, count in [("within_between_model_comparison.tsv", 6),
                            ("ML_REML_comparison.tsv", 4), ("logit_model_statistics.tsv", 3)]:
        fits = read(output / filename)
        if len(fits) != count or any(r["fit_status"] != "fit_completed_finite_parameters" for r in fits):
            raise ValueError(f"Check model convergence in {filename}")
    compare(output, "ML_REML_comparison.tsv", ["model", "fit_method"], ["AIC", "BIC"], 0.05)
    compare(output, "ML_REML_fixed_effects.tsv", ["model", "fit_method", "term"],
            ["estimate", "SE", "DF", "CI95_lower", "CI95_upper"], 0.0001)
    final = [r for r in read(output / "ML_REML_fixed_effects.tsv")
             if r["model"] == "WB_M4_RS_WB2" and r["fit_method"] == "REML"]
    if len(final) != 5 or not all(float(r["DF"]) == 1015 and
                                  0 <= float(r["p_value"]) < .001 for r in final):
        raise ValueError("Check Table 6 residual degrees of freedom and two-sided tests.")
    compare(output, "group_cv_refined_fold_metrics.tsv", ["model", "fold"],
            ["test_records", "test_patients", "RMSE", "MAE"], 0.0005)
    compare(output, "group_cv_refined.tsv", ["model", "validation_scheme"],
            ["successful_folds", "pooled_RMSE", "pooled_MAE", "fold_RMSE_SD", "leakage_fraction"],
            0.0005)
    compare(output, "record_random_cv_refined_fold_metrics.tsv", ["fold"],
            ["test_records", "test_records_with_same_patient_in_training", "RMSE", "MAE"], 0.0005)
    grouped = read(output / "group_cv_refined_fold_metrics.tsv")
    rowwise = read(output / "record_random_cv_refined_fold_metrics.tsv")
    summary = read(output / "group_cv_refined.tsv")
    for r in summary:
        folds = (rowwise if r["validation_scheme"] == "record_5fold_same_patient_BLUP" else
                 [m for m in grouped if m["model"] == r["model"]])
        if len(folds) != 5 or sum(float(m["test_records"]) for m in folds) != 1020:
            raise ValueError("Incomplete out-of-fold results.")
        # Pooled estimates come from the native predictions. SD is across folds, not records.
        r["fold_MAE_SD"] = stdev(float(m["MAE"]) for m in folds)
    write_csv(output / "cv_summary_v5.csv", summary)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("public", "raw"))
    parser.add_argument("--xlsx", type=Path, help="Official workbook (raw mode only)")
    parser.add_argument("--output-dir", type=Path,
                        default=CASE.parent / "reproduction_output/windows")
    parser.add_argument("--prepare-only", action="store_true",
                        help="Check data, folds and script paths without running the CLI")
    args = parser.parse_args()
    raw = args.mode == "raw"
    if raw and not (args.xlsx and args.xlsx.is_file() and args.xlsx.suffix.lower() == ".xlsx"):
        parser.error("raw mode requires --xlsx with a path to the official workbook")
    if not raw and args.xlsx:
        parser.error("Use raw mode to provide the official workbook")
    with tempfile.TemporaryDirectory(prefix="bm-") as temp:
        work = Path(temp)
        rows = stage(work, raw)
        if args.prepare_only:
            print("Inputs and script layout checked. No workbook read or models fitted.")
            return
        cli = get_cli()
        args.output_dir.mkdir(parents=True, exist_ok=True)
        output = Path(tempfile.mkdtemp(dir=args.output_dir, prefix=args.mode + "-")).resolve()
        print("Run directory:", output, flush=True)
        if raw:
            shutil.copyfile(args.xlsx, work / "01_raw_data/附件.xlsx")
            run_steps(cli, work, output, RAW_STEPS)
            verify_raw(work, rows)
        run_steps(cli, work, output, MODEL_STEPS)
        # Only carry forward model outputs. No original workbook or patient lookup table.
        summary_files = ["ols_model_statistics.tsv", "ols_coefficients.tsv"]
        if raw:
            summary_files.extend(["data_audit.tsv", "m0_correlations.tsv"])
        for name in summary_files:
            shutil.copyfile(work / "05_results" / name, output / name)
        for path in (work / "A1_refinement/results").glob("*"):
            if path.name == "bmi_level_structure.tsv" or "predictions" in path.name:
                continue
            if path.suffix in {".tsv", ".csv"}:
                shutil.copyfile(path, output / path.name)
        verify_results(output)
        print("BALTAMATICA_CASE_PASS")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, RuntimeError) as err:
        sys.exit(f"Baltamatica case failed: {err}")
