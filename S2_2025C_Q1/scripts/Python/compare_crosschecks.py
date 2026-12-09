from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
RESULT_DIR = ROOT / "05_results"
MODELS = ["M3_RI_week2", "M4_RS_week2"]


def value_from_frame(
    frame: pd.DataFrame, model: str, column: str, term: str | None = None
) -> float:
    selected = frame.loc[frame["model"] == model]
    if term is not None:
        selected = selected.loc[selected["term"] == term]
    return float(selected.iloc[0][column])


def balt_covariance_value(
    covariance: pd.DataFrame, model: str, first: str, second: str
) -> float:
    selected = covariance.loc[
        (covariance["model"] == model)
        & (covariance["component_1"] == first)
        & (covariance["component_2"] == second)
        & (covariance["quantity"] != "correlation")
    ]
    return float(selected.iloc[0]["value"])


def main() -> None:
    balt_stats = pd.read_csv(RESULT_DIR / "mixed_model_statistics.tsv", sep="\t")
    balt_fixed = pd.read_csv(RESULT_DIR / "mixed_model_fixed_effects.tsv", sep="\t")
    balt_cov = pd.read_csv(RESULT_DIR / "mixed_model_covariance.tsv", sep="\t")
    r_stats = pd.read_csv(RESULT_DIR / "r_mixed_model_statistics.tsv", sep="\t")
    r_fixed = pd.read_csv(RESULT_DIR / "r_mixed_model_fixed_effects.tsv", sep="\t")
    py_stats = pd.read_csv(RESULT_DIR / "python_mixed_model_statistics.tsv", sep="\t")
    py_fixed = pd.read_csv(
        RESULT_DIR / "python_mixed_model_fixed_effects.tsv", sep="\t"
    )

    rows: list[dict[str, object]] = []

    def append_row(
        model: str,
        quantity: str,
        balt_value: float,
        r_value: float,
        py_value: float,
        tolerance: float,
    ) -> None:
        values = np.asarray([balt_value, r_value, py_value], dtype=float)
        finite_values = values[np.isfinite(values)]
        max_difference = float(finite_values.max() - finite_values.min())
        rows.append(
            {
                "model": model,
                "quantity": quantity,
                "Baltamatica_2025.0.0": balt_value,
                "R_nlme_3.1.168": r_value,
                "Python_statsmodels_0.14.6": py_value,
                "max_pairwise_absolute_difference": max_difference,
                "tolerance": tolerance,
                "within_tolerance": max_difference <= tolerance,
            }
        )

    for model in MODELS:
        for term in ["Intercept", "Week_c", "BMI_c", "Week_c2"]:
            append_row(
                model,
                f"fixed_estimate:{term}",
                value_from_frame(balt_fixed, model, "estimate", term),
                value_from_frame(r_fixed, model, "estimate", term),
                value_from_frame(py_fixed, model, "estimate", term),
                1e-4,
            )
            append_row(
                model,
                f"fixed_SE:{term}",
                value_from_frame(balt_fixed, model, "SE", term),
                value_from_frame(r_fixed, model, "SE", term),
                value_from_frame(py_fixed, model, "SE", term),
                2e-3,
            )

        for quantity, tolerance in [
            ("logLik", 5e-3),
            ("AIC", 5e-3),
            ("BIC", 5e-3),
        ]:
            append_row(
                model,
                quantity,
                value_from_frame(balt_stats, model, quantity),
                value_from_frame(r_stats, model, quantity),
                value_from_frame(py_stats, model, quantity),
                tolerance,
            )

        append_row(
            model,
            "residual_variance",
            balt_covariance_value(balt_cov, model, "Residual", "Residual"),
            value_from_frame(r_stats, model, "residual_variance"),
            value_from_frame(py_stats, model, "residual_variance"),
            2e-3,
        )
        append_row(
            model,
            "random_intercept_variance",
            balt_covariance_value(balt_cov, model, "Intercept", "Intercept"),
            value_from_frame(r_stats, model, "random_intercept_variance"),
            value_from_frame(py_stats, model, "random_intercept_variance"),
            2e-3,
        )
        if model == "M4_RS_week2":
            append_row(
                model,
                "random_intercept_week_covariance",
                balt_covariance_value(balt_cov, model, "Intercept", "Week_c"),
                value_from_frame(
                    r_stats, model, "random_intercept_week_covariance"
                ),
                value_from_frame(
                    py_stats, model, "random_intercept_week_covariance"
                ),
                2e-3,
            )
            append_row(
                model,
                "random_week_slope_variance",
                balt_covariance_value(balt_cov, model, "Week_c", "Week_c"),
                value_from_frame(r_stats, model, "random_week_slope_variance"),
                value_from_frame(py_stats, model, "random_week_slope_variance"),
                2e-3,
            )

    comparison = pd.DataFrame(rows)
    comparison.to_csv(
        RESULT_DIR / "mixed_model_crosscheck.tsv", sep="\t", index=False
    )
    if not comparison["within_tolerance"].all():
        failed = comparison.loc[~comparison["within_tolerance"]]
        raise SystemExit(f"Cross-check tolerance failure:\n{failed.to_string(index=False)}")
    print(
        "CROSSCHECK_COMPARISON_PASS rows="
        f"{len(comparison)} max_scaled_checks_within_tolerance=True"
    )


if __name__ == "__main__":
    main()
