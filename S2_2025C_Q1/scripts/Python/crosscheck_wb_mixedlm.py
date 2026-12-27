from __future__ import annotations

import os
import platform
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels
import statsmodels.api as sm


ROOT = Path(__file__).resolve().parents[2]
DATA_FILE = ROOT / "deidentified_data" / "analysis_draw_level_deidentified.tsv"
RESULT_DIR = Path(os.environ.get("V5_CHECK_DIR", ROOT.parent / "reproduction_output" / "crosschecks"))


def fit_model(
    model_name: str,
    fit_method: str,
    y: pd.Series,
    fixed: pd.DataFrame,
    random: pd.DataFrame,
    groups: pd.Series,
    start_params: object | None = None,
) -> tuple[dict[str, object], list[dict[str, object]], object]:
    model = sm.MixedLM(y, fixed, groups=groups, exog_re=random)
    result = model.fit(
        reml=(fit_method == "REML"),
        method=["lbfgs", "bfgs", "cg", "powell"],
        maxiter=4000,
        disp=False,
        start_params=start_params,
    )
    cov_re = np.asarray(result.cov_re, dtype=float)
    statistics = {
        "model": model_name,
        "engine": "Python_statsmodels",
        "engine_version": statsmodels.__version__,
        "fit_method": fit_method,
        "converged": bool(result.converged),
        "n_records": int(result.nobs),
        "logLik": float(result.llf),
        "AIC": float(result.aic) if np.isfinite(result.aic) else np.nan,
        "BIC": float(result.bic) if np.isfinite(result.bic) else np.nan,
        "residual_variance": float(result.scale),
        "random_intercept_variance": float(cov_re[0, 0]),
        "random_intercept_Week_within_covariance": (
            float(cov_re[0, 1]) if cov_re.shape[0] > 1 else np.nan
        ),
        "random_Week_within_slope_variance": (
            float(cov_re[1, 1]) if cov_re.shape[0] > 1 else np.nan
        ),
    }
    coefficients = [
        {
            "model": model_name,
            "engine": "Python_statsmodels",
            "fit_method": fit_method,
            "term": term,
            "estimate": float(result.fe_params[term]),
            "SE": float(result.bse_fe[term]),
        }
        for term in fixed.columns
    ]
    return statistics, coefficients, result.params_object


def main() -> None:
    if RESULT_DIR.resolve().is_relative_to(ROOT):
        raise ValueError("Choose an output directory outside S2_2025C_Q1.")
    RESULT_DIR.mkdir(exist_ok=True, parents=True)
    data = pd.read_csv(DATA_FILE, sep="\t")
    fixed = pd.DataFrame(
        {
            "Intercept": np.ones(len(data)),
            "Week_within": data["Week_within"],
            "Week_within2": data["Week_within"] ** 2,
            "Week_between": data["Week_between"],
            "BMI_c": data["BMI_c"],
        }
    )
    specifications = [
        (
            "WB_M3_RI_WB2",
            pd.DataFrame({"Intercept": np.ones(len(data))}),
        ),
        (
            "WB_M4_RS_WB2",
            pd.DataFrame(
                {
                    "Intercept": np.ones(len(data)),
                    "Week_within": data["Week_within"],
                }
            ),
        ),
    ]

    statistic_rows: list[dict[str, object]] = []
    coefficient_rows: list[dict[str, object]] = []
    for model_name, random in specifications:
        ml_stats, ml_coefs, ml_params = fit_model(
            model_name,
            "ML",
            data["Y"],
            fixed,
            random,
            data["patient_id"],
        )
        statistic_rows.append(ml_stats)
        coefficient_rows.extend(ml_coefs)
        reml_stats, reml_coefs, _ = fit_model(
                model_name,
                "REML",
                data["Y"],
                fixed,
                random,
                data["patient_id"],
                start_params=ml_params,
            )
        statistic_rows.append(reml_stats)
        coefficient_rows.extend(reml_coefs)

    if not all(row["converged"] for row in statistic_rows):
        raise RuntimeError("MixedLM did not converge.")
    ref = pd.read_csv(ROOT / "results" / "final_WB_M4_REML_fixed_effects.tsv", sep="\t")
    current = pd.DataFrame(reml_coefs).set_index("term").loc[ref.term]
    np.testing.assert_allclose(current.estimate, ref.estimate, rtol=0, atol=1e-4)
    pd.DataFrame(statistic_rows).to_csv(
        RESULT_DIR / "python_wb_model_statistics.tsv", sep="\t", index=False
    )
    pd.DataFrame(coefficient_rows).to_csv(
        RESULT_DIR / "python_wb_fixed_effects.tsv", sep="\t", index=False
    )
    pd.DataFrame(
        {
            "item": ["python", "platform", "numpy", "pandas", "statsmodels", "data_file"],
            "value": [
                sys.version.replace("\n", " "),
                platform.platform(),
                np.__version__,
                pd.__version__,
                statsmodels.__version__,
                str(DATA_FILE),
            ],
        }
    ).to_csv(RESULT_DIR / "python_wb_environment.tsv", sep="\t", index=False)
    print("PYTHON_WB_CROSSCHECK_PASS")


if __name__ == "__main__":
    main()
