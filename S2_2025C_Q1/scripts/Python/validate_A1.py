from __future__ import annotations

import hashlib
import re
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image


ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "results"
LOGS = ROOT / "logs"
BASELINE = ROOT / "baseline"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


checks: list[dict[str, object]] = []


def check(name: str, condition: bool, observed: object, expected: object) -> None:
    checks.append(
        {
            "check": name,
            "observed": observed,
            "expected": expected,
            "status": "PASS" if condition else "FAIL",
        }
    )


def validate_required_files() -> None:
    required = [
        "阶段A.1_纵向结构深化报告.md",
        "阶段A.1_最终推断模型建议.md",
        "data/within_between_variables.tsv",
        "results/within_between_model_comparison.tsv",
        "results/contextual_effect_test.tsv",
        "results/random_slope_structure_comparison.tsv",
        "results/ML_REML_comparison.tsv",
        "results/response_transform_sensitivity.tsv",
        "results/heteroscedasticity_sensitivity.tsv",
        "results/group_cv_refined.tsv",
        "results/model_goal_matrix.tsv",
        "results/wb_model_crosscheck.tsv",
        "figures/figure_A1_within_between.png",
        "figures/figure_A1_within_between.pdf",
        "figures/figure_A2_fixed_effects.png",
        "figures/figure_A2_fixed_effects.pdf",
        "figures/figure_A3_goal_specific_comparison.png",
        "figures/figure_A3_goal_specific_comparison.pdf",
    ]
    missing = [item for item in required if not (ROOT / item).is_file()]
    check("required_outputs", not missing, ";".join(missing) if missing else "all_present", "all_present")


def validate_frozen_inputs() -> None:
    before = pd.read_csv(BASELINE / "frozen_inputs_before.csv")
    after_rows = []
    all_equal = True
    for _, row in before.iterrows():
        path = Path(row["File"])
        current_hash = sha256(path)
        current_length = path.stat().st_size
        equal = current_hash == row["SHA256"] and current_length == int(row["Length"])
        all_equal = all_equal and equal
        after_rows.append(
            {
                "File": str(path),
                "Length": current_length,
                "SHA256": current_hash,
                "MatchesBefore": equal,
            }
        )
    pd.DataFrame(after_rows).to_csv(BASELINE / "frozen_inputs_after.csv", index=False)
    check("frozen_stage_A_and_v2_1_hashes", all_equal, all_equal, True)


def validate_data_and_models() -> None:
    data = pd.read_csv(ROOT / "data" / "within_between_variables.tsv", sep="\t")
    check("n_records", len(data) == 1020, len(data), 1020)
    check("n_patients", data["patient_id"].nunique() == 267, data["patient_id"].nunique(), 267)
    maximum = data.groupby("patient_id")["Week_within"].mean().abs().max()
    check("within_centering_after_six_decimal_export", maximum < 1e-6, f"{maximum:.3e}", "<1e-6")

    ml = pd.read_csv(RESULTS / "within_between_model_comparison.tsv", sep="\t")
    check("all_WB_ML_fits_completed", ml["fit_status"].str.startswith("fit_completed").all(), ml["fit_status"].value_counts().to_dict(), "all_completed")
    slope_models = ml.loc[ml["random_structure"].str.contains("random_intercept_Week_within_slope")]
    check("random_slope_models_nonsingular", (slope_models["is_singular"] == 0).all(), slope_models["is_singular"].tolist(), "all_0")
    check("random_slope_variances_positive", (slope_models["random_Week_within_slope_variance"] > 0).all(), slope_models["random_Week_within_slope_variance"].min(), ">0")

    context = pd.read_csv(RESULTS / "final_contextual_effect_test.tsv", sep="\t")
    final_context = context.loc[(context["model"] == "WB_M4_RS_WB2") & (context["fit_method"] == "REML")].iloc[0]
    check("final_contextual_effect_negative_significant", final_context["contextual_effect_beta_between_minus_beta_within"] < 0 and final_context["p_value"] < 0.05, f"estimate={final_context['contextual_effect_beta_between_minus_beta_within']};p={final_context['p_value']}", "negative_and_p<0.05")


def validate_cv_and_crosscheck() -> None:
    cv = pd.read_csv(RESULTS / "group_cv_refined.tsv", sep="\t")
    group = cv.loc[cv["validation_scheme"] == "group_5fold_new_patients_fixed_effects"]
    check("group_cv_four_models", len(group) == 4, len(group), 4)
    check("group_cv_all_five_folds", (group["successful_folds"] == 5).all(), group["successful_folds"].tolist(), "all_5")

    predictions = pd.read_csv(RESULTS / "group_cv_refined_predictions.csv")
    fold_counts = predictions.groupby(["model", "patient_id"])["fold"].nunique()
    check("group_cv_patient_fold_integrity", (fold_counts == 1).all(), int((fold_counts != 1).sum()), 0)

    educational = cv.loc[cv["validation_scheme"] == "record_5fold_same_patient_BLUP"].iloc[0]
    check("record_cv_labeled_as_leakage", educational["leakage_fraction"] > 0.98 and educational["same_patient_information_used"] == 1, f"leakage={educational['leakage_fraction']:.6f}", ">0.98_and_flagged")

    crosscheck = pd.read_csv(RESULTS / "wb_model_crosscheck.tsv", sep="\t")
    check("three_platform_crosscheck", (crosscheck["status"] == "PASS").all(), crosscheck["status"].value_counts().to_dict(), "all_PASS")


def validate_figures_and_links() -> None:
    for stem in (
        "figure_A1_within_between",
        "figure_A2_fixed_effects",
        "figure_A3_goal_specific_comparison",
    ):
        png = ROOT / "figures" / f"{stem}.png"
        pdf = ROOT / "figures" / f"{stem}.pdf"
        with Image.open(png) as image:
            width, height = image.size
        check(f"{stem}_dimensions", width >= 1000 and height >= 800, f"{width}x{height}", ">=1000x800")
        check(f"{stem}_pdf_nonempty", pdf.stat().st_size > 10_000, pdf.stat().st_size, ">10000_bytes")

    for name in ("阶段A.1_纵向结构深化报告.md", "阶段A.1_最终推断模型建议.md"):
        path = ROOT / name
        text = path.read_text(encoding="utf-8")
        local_links = re.findall(r"\[[^\]]+\]\((?!https?://)([^)#]+)(?:#[^)]+)?\)", text)
        missing = [link for link in local_links if not (path.parent / link).resolve().exists()]
        check(f"{name}_local_links", not missing, ";".join(missing) if missing else "all_resolve", "all_resolve")


def validate_logs() -> None:
    markers = {
        "prepare_within_between.log": "PREPARE_WITHIN_BETWEEN_PASS",
        "fit_wb_models_ml.log": "WB_MODELS_ML_PASS",
        "fit_final_ml_reml.log": "FINAL_ML_REML_PASS",
        "fit_logit_sensitivity.log": "LOGIT_SENSITIVITY_PASS",
        "run_refined_group_cv.log": "REFINED_GROUP_CV_PASS",
        "fit_heteroscedasticity.log": "HETEROSCEDASTICITY_SENSITIVITY_PASS",
        "r_wb_crosscheck.log": "R_WB_CROSSCHECK_PASS",
        "python_wb_crosscheck.log": "PYTHON_WB_CROSSCHECK_PASS",
        "assemble_A1_outputs.log": "A1_OUTPUT_ASSEMBLY_PASS",
        "render_A1_figures.log": "A1_FIGURE_RENDER_PASS",
    }
    for filename, marker in markers.items():
        content = (LOGS / filename).read_text(encoding="utf-8", errors="replace")
        check(f"log_marker_{filename}", marker in content, marker if marker in content else "missing", marker)


def main() -> None:
    validate_required_files()
    validate_frozen_inputs()
    validate_data_and_models()
    validate_cv_and_crosscheck()
    validate_figures_and_links()
    validate_logs()
    output = pd.DataFrame(checks)
    output.to_csv(LOGS / "A1_validation.tsv", sep="\t", index=False)
    failed = output.loc[output["status"] != "PASS"]
    if not failed.empty:
        raise RuntimeError(f"A1 validation failed:\n{failed.to_string(index=False)}")
    print(f"A1_VALIDATION_PASS checks={len(output)}")


if __name__ == "__main__":
    main()
