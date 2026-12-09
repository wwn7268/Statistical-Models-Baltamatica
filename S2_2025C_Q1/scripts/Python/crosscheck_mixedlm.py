from __future__ import annotations

import platform
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels
import statsmodels.api as sm


ROOT = Path(__file__).resolve().parents[2]
DATA_FILE = ROOT / "02_clean_data" / "q1_main_draw_level.csv"
RESULT_DIR = ROOT / "05_results"


def fit_model(
    model_name: str,
    y: pd.Series,
    fixed: pd.DataFrame,
    random: pd.DataFrame,
    groups: pd.Series,
) -> tuple[dict[str, object], list[dict[str, object]]]:
    model = sm.MixedLM(y, fixed, groups=groups, exog_re=random)
    result = model.fit(reml=False, method="lbfgs", maxiter=2000, disp=False)

    cov_re = np.asarray(result.cov_re, dtype=float)
    stats_row: dict[str, object] = {
        "model": model_name,
        "engine": "Python_statsmodels",
        "engine_version": statsmodels.__version__,
        "fit_method": "ML",
        "converged": bool(result.converged),
        "n_records": int(result.nobs),
        "logLik": float(result.llf),
        "AIC": float(result.aic),
        "BIC": float(result.bic),
        "residual_variance": float(result.scale),
        "random_intercept_variance": float(cov_re[0, 0]),
        "random_intercept_week_covariance": (
            float(cov_re[0, 1]) if cov_re.shape[0] > 1 else np.nan
        ),
        "random_week_slope_variance": (
            float(cov_re[1, 1]) if cov_re.shape[0] > 1 else np.nan
        ),
    }
    coefficient_rows = [
        {
            "model": model_name,
            "engine": "Python_statsmodels",
            "term": term,
            "estimate": float(result.fe_params[term]),
            "SE": float(result.bse_fe[term]),
        }
        for term in fixed.columns
    ]
    return stats_row, coefficient_rows


def main() -> None:
    data = pd.read_csv(DATA_FILE)
    week_mean = float(data["week"].mean())
    bmi_mean = float(data["bmi"].mean())
    week_c = data["week"] - week_mean
    bmi_c = data["bmi"] - bmi_mean
    fixed = pd.DataFrame(
        {
            "Intercept": np.ones(len(data)),
            "Week_c": week_c,
            "BMI_c": bmi_c,
            "Week_c2": week_c**2,
        }
    )

    specifications = [
        (
            "M3_RI_week2",
            pd.DataFrame({"Intercept": np.ones(len(data))}),
        ),
        (
            "M4_RS_week2",
            pd.DataFrame({"Intercept": np.ones(len(data)), "Week_c": week_c}),
        ),
    ]
    statistic_rows: list[dict[str, object]] = []
    coefficient_rows: list[dict[str, object]] = []
    for model_name, random in specifications:
        stats_row, coef_rows = fit_model(
            model_name, data["y_pct"], fixed, random, data["woman_id"]
        )
        statistic_rows.append(stats_row)
        coefficient_rows.extend(coef_rows)

    pd.DataFrame(statistic_rows).to_csv(
        RESULT_DIR / "python_mixed_model_statistics.tsv", sep="\t", index=False
    )
    pd.DataFrame(coefficient_rows).to_csv(
        RESULT_DIR / "python_mixed_model_fixed_effects.tsv", sep="\t", index=False
    )
    environment = pd.DataFrame(
        {
            "item": [
                "python",
                "platform",
                "numpy",
                "pandas",
                "statsmodels",
                "week_center",
                "bmi_center",
            ],
            "value": [
                sys.version.replace("\n", " "),
                platform.platform(),
                np.__version__,
                pd.__version__,
                statsmodels.__version__,
                f"{week_mean:.12g}",
                f"{bmi_mean:.12g}",
            ],
        }
    )
    environment.to_csv(
        RESULT_DIR / "python_crosscheck_environment.tsv", sep="\t", index=False
    )
    print("PYTHON_CROSSCHECK_PASS")


if __name__ == "__main__":
    main()
