"""Compute Nakagawa-Johnson R-squared from archived or fresh A.1 REML outputs.

No model is selected or refitted here. The primary values use the Baltamatica
fixed effects and variance components saved by Stage A.1. An independently
refitted R/nlme result is read only for numerical cross-checking.
"""

from __future__ import annotations

import argparse
import os
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd


SCRIPT_DIR = Path(__file__).resolve().parent
A1_DIR = SCRIPT_DIR.parents[1]
OUT_DIR = Path(os.environ.get("V5_CHECK_DIR", A1_DIR.parent / "reproduction_output" / "crosschecks"))
SOURCE_DIR = OUT_DIR
DATA_PATH = A1_DIR / "deidentified_data" / "analysis_draw_level_deidentified.tsv"
R_CHECK_PATH = SOURCE_DIR / "mixed_model_R2_r_crosscheck.tsv"
OUTPUT_PATH = OUT_DIR / "mixed_model_R2_comparison.tsv"

MODEL_LABELS = {
    "WB_M3_RI_WB2": "WB-M3 random intercept",
    "WB_M4_RS_WB2": "WB-M4 random intercept + within slope",
}
FIXED_TERMS = ["Intercept", "Week_within", "Week_within2", "Week_between", "BMI_c"]


def mean_random_variance(z: np.ndarray, covariance: np.ndarray) -> float:
    """Johnson (2014) observation-average random-effect variance."""
    return float(np.mean(np.einsum("ij,jk,ik->i", z, covariance, z)))


def load_fixed_effects(table: pd.DataFrame, model: str) -> np.ndarray:
    selected = table.loc[
        (table["model"] == model) & (table["fit_method"] == "REML"),
        ["term", "estimate"],
    ].copy()
    selected["term"] = selected["term"].str.replace('"', "", regex=False)
    beta = selected.set_index("term").reindex(FIXED_TERMS)["estimate"]
    if beta.isna().any():
        raise ValueError(f"Incomplete A.1 REML fixed effects for {model}.")
    return beta.to_numpy(dtype=float)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native-results", type=Path, default=A1_DIR / "results",
                        help="Result directory printed by run_case.py; defaults to the archive")
    parser.add_argument("--r-check", type=Path,
                        help="Reuse an independent R check on the same V5 data instead of refitting")
    args = parser.parse_args()
    if OUT_DIR.resolve().is_relative_to(A1_DIR):
        raise ValueError("Choose an output directory outside S2_2025C_Q1.")
    if args.r_check is None:
        subprocess.run(["Rscript", "--vanilla", str(SCRIPT_DIR / "crosscheck_mixed_model_R2.R")], check=True)
    SOURCE_DIR.mkdir(parents=True, exist_ok=True)
    d = pd.read_csv(DATA_PATH, sep="\t")
    fixed = pd.read_csv(args.native_results / "ML_REML_fixed_effects.tsv", sep="\t")
    variance = pd.read_csv(args.native_results / "ML_REML_comparison.tsv", sep="\t")
    r_check = pd.read_csv(args.r_check or R_CHECK_PATH, sep="\t")
    if len(d) != 1020 or d["patient_id"].nunique() != 267:
        raise ValueError("A.1 design data are not the frozen 1020 records from 267 women.")

    x = np.column_stack(
        [
            np.ones(len(d)),
            d["Week_within"].to_numpy(dtype=float),
            np.square(d["Week_within"].to_numpy(dtype=float)),
            d["Week_between"].to_numpy(dtype=float),
            d["BMI_c"].to_numpy(dtype=float),
        ]
    )
    baseline = np.column_stack([np.ones(len(d)), d.Week, d.BMI])
    y = d.Y.to_numpy()
    residuals = y - np.einsum('ij,j->i', baseline, np.linalg.lstsq(baseline, y, rcond=None)[0])
    ordinary_r2 = 1 - (residuals @ residuals) / np.sum((y - y.mean()) ** 2)
    results = []
    component_rows = []
    for model in MODEL_LABELS:
        beta = load_fixed_effects(fixed, model)
        fixed_prediction = np.einsum('ij,j->i', x, beta)
        fixed_variance = float(np.var(fixed_prediction, ddof=1))
        stats = variance.loc[
            (variance["model"] == model) & (variance["fit_method"] == "REML")
        ]
        if len(stats) != 1:
            raise ValueError(f"Expected one REML variance row for {model}.")
        stats = stats.iloc[0]
        residual_variance = float(stats["residual_variance"])
        if model == "WB_M3_RI_WB2":
            covariance = np.array([[float(stats["random_intercept_variance"])]])
            z = np.ones((len(d), 1))
        else:
            covariance = pd.read_csv(args.native_results / "final_REML_random_covariance.csv",
                                     header=None).to_numpy(dtype=float)
            z = np.column_stack([np.ones(len(d)), d["Week_within"].to_numpy(dtype=float)])
        random_variance = mean_random_variance(z, covariance)
        total_variance = fixed_variance + random_variance + residual_variance
        marginal_r2 = fixed_variance / total_variance
        conditional_r2 = (fixed_variance + random_variance) / total_variance

        r_row = r_check.loc[r_check["model"] == model]
        if len(r_row) != 1:
            raise ValueError(f"Expected one R/nlme cross-check row for {model}.")
        r_row = r_row.iloc[0]
        r_marginal = float(r_row["marginal_R2"])
        r_conditional = float(r_row["conditional_R2"])
        max_difference = max(abs(marginal_r2 - r_marginal), abs(conditional_r2 - r_conditional))
        if not np.isfinite(max_difference) or max_difference > 1e-4:
            raise ValueError(f"R/nlme R2 cross-check failed for {model}: {max_difference:.3g}")

        results.append(
            {
                "model": model,
                "model_label": MODEL_LABELS[model],
                "ordinary_R2": ordinary_r2,
                "marginal_R2": marginal_r2,
                "conditional_R2": conditional_r2,
                "fixed_effect_variance": fixed_variance,
                "random_effect_variance": random_variance,
                "residual_variance": residual_variance,
                "calculation_method": (
                    "Nakagawa-Johnson Gaussian: Var(X beta) + observation-average "
                    "diag(Z G Z') + residual variance; sample variance for fixed predictor"
                ),
                "crosscheck": (
                    f"R nlme {r_row['engine_version']} REML refit: "
                    f"marginal={r_marginal:.6f}, conditional={r_conditional:.6f}, "
                    f"max_abs_diff={max_difference:.2e}"
                ),
            }
        )
        component_rows.append(
            pd.DataFrame(
                {
                    "model": model,
                    "record_index": np.arange(1, len(d) + 1),
                    "patient_id": d["patient_id"],
                    "fixed_prediction": fixed_prediction,
                    "observation_random_effect_variance": np.einsum(
                        "ij,jk,ik->i", z, covariance, z
                    ),
                }
            )
        )

    output = pd.DataFrame(results)
    output.to_csv(OUTPUT_PATH, sep="\t", index=False, float_format="%.9f")
    pd.concat(component_rows, ignore_index=True).to_csv(
        SOURCE_DIR / "mixed_model_R2_observation_components.tsv",
        sep="\t",
        index=False,
        float_format="%.9f",
    )
    print(output.to_string(index=False))


if __name__ == "__main__":
    main()
