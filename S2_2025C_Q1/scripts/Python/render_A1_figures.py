from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"
FIGURES.mkdir(exist_ok=True)

COLORS = {
    "blue": "#0072B2",
    "orange": "#D55E00",
    "green": "#009E73",
    "purple": "#CC79A7",
    "gray": "#5B6573",
    "light": "#D8DEE6",
}


def set_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.titlesize": 11,
            "axes.labelsize": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "axes.axisbelow": True,
            "grid.color": "#E4E8ED",
            "grid.linewidth": 0.7,
            "legend.frameon": False,
            "savefig.bbox": "tight",
        }
    )


def save(fig: plt.Figure, stem: str) -> None:
    fig.savefig(FIGURES / f"{stem}.png", dpi=300, facecolor="white")
    fig.savefig(FIGURES / f"{stem}.pdf", facecolor="white")
    plt.close(fig)


def figure_a1() -> None:
    patient = pd.read_csv(DATA / "patient_level_means.tsv", sep="\t")
    draw = pd.read_csv(DATA / "within_between_variables.tsv", sep="\t")
    descriptive = pd.read_csv(RESULTS / "within_between_descriptive_slopes.tsv", sep="\t")
    between = descriptive.loc[descriptive["relation"] == "between_patient_means"].iloc[0]
    within = descriptive.loc[descriptive["relation"] == "within_patient_centered"].iloc[0]

    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.45), constrained_layout=True)
    ax = axes[0]
    ax.scatter(
        patient["mean_Week_patient"],
        patient["mean_Y_patient"],
        s=20,
        alpha=0.58,
        color=COLORS["blue"],
        edgecolor="none",
    )
    slope, intercept = np.polyfit(patient["mean_Week_patient"], patient["mean_Y_patient"], 1)
    grid = np.linspace(patient["mean_Week_patient"].min(), patient["mean_Week_patient"].max(), 200)
    ax.plot(grid, intercept + slope * grid, color=COLORS["orange"], linewidth=2.2)
    ax.set_title("(a) Between-patient association", loc="left", fontweight="bold")
    ax.set_xlabel("Patient mean gestational week")
    ax.set_ylabel("Patient mean Y (%)")
    ax.text(
        0.03,
        0.96,
        f"r = {between['correlation']:.3f}\nslope = {between['OLS_slope']:.3f}",
        transform=ax.transAxes,
        va="top",
        color=COLORS["gray"],
    )

    ax = axes[1]
    ax.scatter(
        draw["Week_within"],
        draw["Y_within"],
        s=13,
        alpha=0.34,
        color=COLORS["green"],
        edgecolor="none",
    )
    slope, intercept = np.polyfit(draw["Week_within"], draw["Y_within"], 1)
    grid = np.linspace(draw["Week_within"].min(), draw["Week_within"].max(), 200)
    ax.plot(grid, intercept + slope * grid, color=COLORS["purple"], linewidth=2.2)
    ax.axhline(0, color="#89929D", linewidth=0.8)
    ax.axvline(0, color="#89929D", linewidth=0.8)
    ax.set_title("(b) Within-patient association", loc="left", fontweight="bold")
    ax.set_xlabel("Week deviation from patient mean")
    ax.set_ylabel("Y deviation from patient mean (pp)")
    ax.text(
        0.03,
        0.96,
        f"r = {within['correlation']:.3f}\nslope = {within['OLS_slope']:.3f}",
        transform=ax.transAxes,
        va="top",
        color=COLORS["gray"],
    )
    fig.suptitle("Gestational-week association separates by longitudinal level", fontweight="bold")
    save(fig, "figure_A1_within_between")


def figure_a2() -> None:
    fixed = pd.read_csv(RESULTS / "ML_REML_fixed_effects.tsv", sep="\t")
    fixed = fixed.loc[
        (fixed["fit_method"] == "REML")
        & (fixed["term"].isin(["Week_within", "Week_within2", "Week_between", "BMI_c"]))
    ].copy()
    fixed["scale"] = fixed["standardized_effect"] / fixed["estimate"]
    fixed["std_lower"] = fixed["CI95_lower"] * fixed["scale"]
    fixed["std_upper"] = fixed["CI95_upper"] * fixed["scale"]
    labels = {
        "Week_within": "Within week",
        "Week_within2": "Within week squared",
        "Week_between": "Between-patient week",
        "BMI_c": "BMI",
    }
    model_labels = {"WB_M3_RI_WB2": "WB-M3 (random intercept)", "WB_M4_RS_WB2": "WB-M4 (random slope)"}
    model_colors = {"WB_M3_RI_WB2": COLORS["blue"], "WB_M4_RS_WB2": COLORS["orange"]}

    fig, ax = plt.subplots(figsize=(8.4, 4.9), constrained_layout=True)
    terms = ["Week_within", "Week_within2", "Week_between", "BMI_c"]
    y = np.arange(len(terms))[::-1]
    offsets = {"WB_M3_RI_WB2": 0.11, "WB_M4_RS_WB2": -0.11}
    for model in ("WB_M3_RI_WB2", "WB_M4_RS_WB2"):
        subset = fixed.loc[fixed["model"] == model].set_index("term").loc[terms]
        values = subset["standardized_effect"].to_numpy()
        lower = subset["std_lower"].to_numpy()
        upper = subset["std_upper"].to_numpy()
        ax.errorbar(
            values,
            y + offsets[model],
            xerr=np.vstack([values - lower, upper - values]),
            fmt="o",
            markersize=6,
            capsize=3,
            linewidth=1.6,
            color=model_colors[model],
            label=model_labels[model],
        )
    ax.axvline(0, color="#4D5661", linewidth=1)
    ax.set_yticks(y, [labels[t] for t in terms])
    ax.set_xlabel("Standardized fixed-effect estimate (95% CI)")
    ax.set_title("Within-between model fixed effects (REML)", loc="left", fontweight="bold")
    ax.legend(loc="lower right")
    save(fig, "figure_A2_fixed_effects")


def figure_a3() -> None:
    stats = pd.read_csv(RESULTS / "ML_REML_comparison.tsv", sep="\t")
    stats = stats.loc[stats["fit_method"] == "ML"].set_index("model")
    cv = pd.read_csv(RESULTS / "group_cv_refined.tsv", sep="\t")
    cv = cv.loc[cv["validation_scheme"] == "group_5fold_new_patients_fixed_effects"].set_index("model")

    fig, axes = plt.subplots(1, 3, figsize=(12.0, 4.45), constrained_layout=True)
    wb_models = ["WB_M3_RI_WB2", "WB_M4_RS_WB2"]
    wb_labels = ["WB-M3", "WB-M4"]
    colors = [COLORS["blue"], COLORS["orange"]]

    baseline_bic = stats.loc["WB_M3_RI_WB2", "BIC"]
    delta_bic = [stats.loc[m, "BIC"] - baseline_bic for m in wb_models]
    axes[0].bar(wb_labels, delta_bic, color=colors, width=0.62)
    axes[0].axhline(0, color="#4D5661", linewidth=0.9)
    axes[0].set_ylabel("Delta BIC vs WB-M3")
    axes[0].set_title("(a) Inference fit\n(lower is better)", loc="left", fontweight="bold")
    for i, value in enumerate(delta_bic):
        label_y = value + 3 if value < 0 else -3
        axes[0].text(i, label_y, f"{value:.1f}", ha="center", va="bottom" if value < 0 else "top")

    conditional_rmse = [stats.loc[m, "conditional_RMSE"] for m in wb_models]
    axes[1].bar(wb_labels, conditional_rmse, color=colors, width=0.62)
    axes[1].set_ylim(0, max(conditional_rmse) * 1.22)
    axes[1].set_ylabel("Conditional RMSE (pp)")
    axes[1].set_title("(b) Observed-patient trajectory\n(lower is better)", loc="left", fontweight="bold")
    for i, value in enumerate(conditional_rmse):
        axes[1].text(i, value + 0.035, f"{value:.3f}", ha="center", va="bottom")

    cv_models = ["M1_OLS_linear", "M2_OLS_interaction", "WB_M3_RI_WB2", "WB_M4_RS_WB2"]
    cv_labels = ["M1", "M2", "WB-M3", "WB-M4"]
    cv_values = [cv.loc[m, "pooled_RMSE"] for m in cv_models]
    cv_colors = [COLORS["gray"], COLORS["purple"], COLORS["blue"], COLORS["orange"]]
    axes[2].bar(cv_labels, cv_values, color=cv_colors, width=0.68)
    axes[2].set_ylim(0, max(cv_values) * 1.22)
    axes[2].set_ylabel("Group-CV RMSE (pp)")
    axes[2].set_title("(c) Unseen-patient prediction\n(lower is better)", loc="left", fontweight="bold")
    for i, value in enumerate(cv_values):
        axes[2].text(i, value + 0.065, f"{value:.3f}", ha="center", va="bottom", fontsize=9)

    fig.suptitle("Model choice depends on the statistical goal", fontweight="bold")
    save(fig, "figure_A3_goal_specific_comparison")


def main() -> None:
    set_style()
    figure_a1()
    figure_a2()
    figure_a3()
    print("A1_FIGURE_RENDER_PASS")


if __name__ == "__main__":
    main()
