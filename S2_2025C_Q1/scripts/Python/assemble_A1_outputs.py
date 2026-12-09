from __future__ import annotations

from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "results"


def read_tsv(name: str) -> pd.DataFrame:
    return pd.read_csv(RESULTS / name, sep="\t")


def build_response_transform_sensitivity() -> None:
    raw_stats = read_tsv("ML_REML_comparison.tsv")
    raw_fixed = read_tsv("ML_REML_fixed_effects.tsv")
    raw_lrt = read_tsv("random_slope_structure_comparison.tsv")
    raw_lrt = raw_lrt.loc[
        raw_lrt["fixed_structure"] == "WB2_within_quadratic_single_BMI"
    ].iloc[0]

    logit_stats = read_tsv("logit_model_statistics.tsv")
    logit_fixed = read_tsv("logit_fixed_effects.tsv")
    logit_lrt = read_tsv("logit_random_slope_structure_comparison.tsv").iloc[0]

    rows: list[dict[str, object]] = []
    specifications = [
        (
            "Y_percent_original",
            "WB_M4_RS_WB2",
            raw_stats,
            raw_fixed,
            raw_lrt,
            "conditional_RMSE",
            "conditional_MAE",
            "conditional_Jarque_Bera_stat",
            "conditional_Jarque_Bera_p",
            "conditional_Breusch_Pagan_stat",
            "conditional_Breusch_Pagan_p",
        ),
        (
            "logit_Y_proportion",
            "logit_WB_M4_RS_WB2",
            logit_stats,
            logit_fixed,
            logit_lrt,
            "conditional_RMSE_logit_scale",
            "conditional_MAE_logit_scale",
            "conditional_Jarque_Bera_stat",
            "conditional_Jarque_Bera_p",
            "conditional_Breusch_Pagan_stat",
            "conditional_Breusch_Pagan_p",
        ),
    ]
    for (
        scale,
        model,
        statistics,
        fixed,
        lrt,
        rmse_col,
        mae_col,
        jb_col,
        jb_p_col,
        bp_col,
        bp_p_col,
    ) in specifications:
        for method in ("ML", "REML"):
            model_stats = statistics.loc[
                (statistics["model"] == model)
                & (statistics["fit_method"] == method)
            ].iloc[0]
            model_fixed = fixed.loc[
                (fixed["model"] == model) & (fixed["fit_method"] == method)
            ]
            for _, coefficient in model_fixed.iterrows():
                estimate = float(coefficient["estimate"])
                rows.append(
                    {
                        "response_scale": scale,
                        "model": model,
                        "fit_method": method,
                        "term": coefficient["term"],
                        "estimate": estimate,
                        "SE": coefficient["SE"],
                        "p_value": coefficient["p_value"],
                        "CI95_lower": coefficient["CI95_lower"],
                        "CI95_upper": coefficient["CI95_upper"],
                        "standardized_effect": coefficient["standardized_effect"],
                        "direction": "positive" if estimate > 0 else "negative",
                        "significant_at_0_05": bool(coefficient["p_value"] < 0.05),
                        "logLik": model_stats["logLik"],
                        "AIC": model_stats["AIC"],
                        "BIC": model_stats["BIC"],
                        "random_Week_within_slope_variance": model_stats[
                            "random_Week_within_slope_variance"
                        ],
                        "random_cov_min_eigenvalue": model_stats[
                            "random_cov_min_eigenvalue"
                        ],
                        "is_singular": model_stats["is_singular"],
                        "conditional_RMSE_on_response_scale": model_stats[rmse_col],
                        "conditional_MAE_on_response_scale": model_stats[mae_col],
                        "conditional_JB_stat": model_stats[jb_col],
                        "conditional_JB_p": model_stats[jb_p_col],
                        "conditional_BP_stat": model_stats[bp_col],
                        "conditional_BP_p": model_stats[bp_p_col],
                        "random_slope_vs_RI_LRT": lrt["LRT_stat"] if method == "ML" else np.nan,
                        "random_slope_vs_RI_LRT_df": lrt["LRT_df"] if method == "ML" else np.nan,
                        "random_slope_vs_RI_p": lrt["LRT_p_value"] if method == "ML" else np.nan,
                        "interpretation": (
                            "Direction/significance sensitivity; AIC/BIC only comparable within this response scale"
                        ),
                    }
                )
    pd.DataFrame(rows).to_csv(
        RESULTS / "response_transform_sensitivity.tsv", sep="\t", index=False
    )


def max_pairwise_difference(values: list[float]) -> float:
    finite = [float(x) for x in values if pd.notna(x) and np.isfinite(float(x))]
    if len(finite) < 2:
        return np.nan
    return max(abs(a - b) for a, b in combinations(finite, 2))


def build_crosscheck() -> None:
    bm_stats = read_tsv("ML_REML_comparison.tsv")
    bm_fixed = read_tsv("ML_REML_fixed_effects.tsv")
    r_stats = read_tsv("r_wb_model_statistics.tsv")
    r_fixed = read_tsv("r_wb_fixed_effects.tsv")
    py_stats = read_tsv("python_wb_model_statistics.tsv")
    py_fixed = read_tsv("python_wb_fixed_effects.tsv")

    rows: list[dict[str, object]] = []
    engines = ["Baltamatica_2025.0.0", "R_nlme", "Python_statsmodels"]
    for model in ("WB_M3_RI_WB2", "WB_M4_RS_WB2"):
        for method in ("ML", "REML"):
            for term in ("Intercept", "Week_within", "Week_within2", "Week_between", "BMI_c"):
                bm_row = bm_fixed.loc[
                    (bm_fixed["model"] == model)
                    & (bm_fixed["fit_method"] == method)
                    & (bm_fixed["term"] == term)
                ].iloc[0]
                r_row = r_fixed.loc[
                    (r_fixed["model"] == model)
                    & (r_fixed["fit_method"] == method)
                    & (r_fixed["term"] == term)
                ].iloc[0]
                py_row = py_fixed.loc[
                    (py_fixed["model"] == model)
                    & (py_fixed["fit_method"] == method)
                    & (py_fixed["term"] == term)
                ].iloc[0]
                for quantity, tolerance in (("estimate", 2e-4), ("SE", 2e-3)):
                    values = [bm_row[quantity], r_row[quantity], py_row[quantity]]
                    difference = max_pairwise_difference(values)
                    rows.append(
                        {
                            "model": model,
                            "fit_method": method,
                            "quantity": f"fixed_{quantity}",
                            "term": term,
                            "Baltamatica": values[0],
                            "R_nlme": values[1],
                            "Python_statsmodels": values[2],
                            "max_pairwise_abs_difference": difference,
                            "tolerance": tolerance,
                            "status": "PASS" if difference <= tolerance else "FAIL",
                            "comparison_note": "same data, fixed structure and random structure",
                        }
                    )

            bm_row = bm_stats.loc[
                (bm_stats["model"] == model) & (bm_stats["fit_method"] == method)
            ].iloc[0]
            r_row = r_stats.loc[
                (r_stats["model"] == model) & (r_stats["fit_method"] == method)
            ].iloc[0]
            py_row = py_stats.loc[
                (py_stats["model"] == model) & (py_stats["fit_method"] == method)
            ].iloc[0]
            variance_quantities = ["residual_variance", "random_intercept_variance"]
            if model == "WB_M4_RS_WB2":
                variance_quantities.extend(
                    [
                        "random_intercept_Week_within_covariance",
                        "random_Week_within_slope_variance",
                    ]
                )
            for quantity in variance_quantities:
                values = [bm_row[quantity], r_row[quantity], py_row[quantity]]
                difference = max_pairwise_difference(values)
                rows.append(
                    {
                        "model": model,
                        "fit_method": method,
                        "quantity": quantity,
                        "term": "",
                        "Baltamatica": values[0],
                        "R_nlme": values[1],
                        "Python_statsmodels": values[2],
                        "max_pairwise_abs_difference": difference,
                        "tolerance": 2e-3,
                        "status": "PASS" if difference <= 2e-3 else "FAIL",
                        "comparison_note": "variance component on original Y-percent scale",
                    }
                )
            criteria = ["logLik"] if method == "REML" else ["logLik", "AIC", "BIC"]
            for quantity in criteria:
                values = [bm_row[quantity], r_row[quantity], py_row[quantity]]
                difference = max_pairwise_difference(values)
                rows.append(
                    {
                        "model": model,
                        "fit_method": method,
                        "quantity": quantity,
                        "term": "",
                        "Baltamatica": values[0],
                        "R_nlme": values[1],
                        "Python_statsmodels": values[2],
                        "max_pairwise_abs_difference": difference,
                        "tolerance": 5e-3,
                        "status": "PASS" if difference <= 5e-3 else "FAIL",
                        "comparison_note": (
                            "REML AIC/BIC intentionally not compared"
                            if method == "REML"
                            else "ML information criterion"
                        ),
                    }
                )

    output = pd.DataFrame(rows)
    output.insert(4, "engines", ";".join(engines))
    output.to_csv(RESULTS / "wb_model_crosscheck.tsv", sep="\t", index=False)
    if not (output["status"] == "PASS").all():
        failed = output.loc[output["status"] != "PASS"]
        raise RuntimeError(f"Cross-check failed:\n{failed.to_string(index=False)}")


def build_model_goal_matrix() -> None:
    cv = read_tsv("group_cv_refined.tsv")
    cv = cv.loc[cv["validation_scheme"] == "group_5fold_new_patients_fixed_effects"]
    rmse = dict(zip(cv["model"], cv["pooled_RMSE"]))
    rows = [
        {
            "model": "M1_OLS_linear",
            "inference": "Limited: ignores repeated-measure dependence and within-between separation",
            "existing_subject_trajectory": "Limited: population-average line only",
            "new_subject_prediction": f"Baseline; pooled Group-CV RMSE={rmse['M1_OLS_linear']:.4f}",
            "strength": "Simple, transparent and available for a single new draw",
            "limitation": "Conflates levels and has no nonlinear or patient-specific trajectory",
            "recommended_role": "Baseline only",
        },
        {
            "model": "M2_OLS_interaction",
            "inference": "Limited: repeated observations remain treated as independent",
            "existing_subject_trajectory": "Limited: no patient random effects",
            "new_subject_prediction": f"Practical for one unseen draw; pooled Group-CV RMSE={rmse['M2_OLS_interaction']:.4f}",
            "strength": "Does not require a patient-specific mean week",
            "limitation": "Does not represent within-between effects",
            "recommended_role": "Single-draw new-patient prediction comparator",
        },
        {
            "model": "WB_M3_RI_WB2",
            "inference": "Strong: separates within and between effects with clustered intercepts",
            "existing_subject_trajectory": "Good for level heterogeneity, common within slope",
            "new_subject_prediction": f"Best when the unseen patient's sampling schedule is observed; pooled Group-CV RMSE={rmse['WB_M3_RI_WB2']:.4f}",
            "strength": "Parsimonious fixed prediction and explicit level separation",
            "limitation": "No patient-specific within slope; WB covariates require repeated schedule context",
            "recommended_role": "New-patient trajectory prediction with known covariate schedule",
        },
        {
            "model": "WB_M4_RS_WB2",
            "inference": "Preferred: random within slope strongly supported by ML likelihood and BIC",
            "existing_subject_trajectory": "Preferred: patient-specific level and within-week slope",
            "new_subject_prediction": f"No material gain over WB-M3 with random effects set to zero; pooled Group-CV RMSE={rmse['WB_M4_RS_WB2']:.4f}",
            "strength": "Best inferential structure and conditional trajectory fit",
            "limitation": "Greater complexity; random effects unavailable for a wholly unseen patient",
            "recommended_role": "Final inference (REML) and observed-patient trajectory model",
        },
    ]
    pd.DataFrame(rows).to_csv(RESULTS / "model_goal_matrix.tsv", sep="\t", index=False)


def main() -> None:
    build_response_transform_sensitivity()
    build_crosscheck()
    build_model_goal_matrix()
    print("A1_OUTPUT_ASSEMBLY_PASS")


if __name__ == "__main__":
    main()
