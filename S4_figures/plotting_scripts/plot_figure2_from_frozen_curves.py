"""Recreate Figure 2 from the frozen v1.1 plotting tables without refitting a model."""

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import pandas as pd


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "source_data"
OUTPUT = HERE.parent.parent / "reproduction_output" / "legacy_figures"


def main() -> None:
    between = pd.read_csv(SOURCE / "figure_case_CQ1_v1.1_between_points.tsv", sep="\t")
    within = pd.read_csv(SOURCE / "figure_case_CQ1_v1.1_within_points.tsv", sep="\t")
    between_curve = pd.read_csv(SOURCE / "figure_case_CQ1_v1.1_between_curve.tsv", sep="\t")
    within_curve = pd.read_csv(SOURCE / "figure_case_CQ1_v1.1_within_curve.tsv", sep="\t")

    mpl.rcParams.update({
        "font.family": "Times New Roman", "font.size": 8.5, "axes.labelsize": 9.2,
        "xtick.labelsize": 8.0, "ytick.labelsize": 8.0, "axes.linewidth": 0.7,
        "axes.unicode_minus": False, "mathtext.fontset": "custom",
        "mathtext.rm": "Times New Roman", "mathtext.it": "Times New Roman:italic",
        "mathtext.bf": "Times New Roman:bold", "pdf.fonttype": 42, "ps.fonttype": 42,
    })
    fig, axes = plt.subplots(1, 2, figsize=(160 / 25.4, 70 / 25.4))
    fig.subplots_adjust(left=0.082, right=0.985, bottom=0.205, top=0.92, wspace=0.27)

    ax = axes[0]
    ax.scatter(between["mean_Week_patient"], between["mean_Y_patient"], s=12,
               color="#6F777D", alpha=0.48, linewidths=0)
    ax.fill_between(between_curve["mean_Week_patient"], between_curve["CI95_lower"],
                    between_curve["CI95_upper"], color="#D8B5AE", alpha=0.45, linewidth=0)
    ax.plot(between_curve["mean_Week_patient"],
            between_curve["WB_M4_adjusted_prediction_at_centered_BMI_0"],
            color="#93473D", linewidth=1.7)
    ax.set_xlabel("个体平均检测孕周 / 周", fontfamily="SimSun")
    ax.set_ylabel("个体平均Y染色体浓度 / %", fontfamily="SimSun")
    ax.text(0.02, 0.98, "(a)", transform=ax.transAxes, va="top", ha="left", fontweight="bold", fontsize=9)
    ax.text(0.13, 0.98, "个体间", transform=ax.transAxes, va="top", ha="left",
            fontfamily="SimSun", fontweight="bold", fontsize=9)
    ax.text(0.52, 0.94, "WB-M4调整后", transform=ax.transAxes, va="top", ha="center",
            color="#71372F", fontfamily="SimSun", fontsize=8.1)
    ax.text(0.52, 0.84, r"$\beta_{B}=-0.407$", transform=ax.transAxes, va="top", ha="center",
            color="#71372F", fontsize=8.3)

    ax = axes[1]
    ax.axhline(0, color="#A8ADB1", linewidth=0.7, linestyle=(0, (3, 3)), zorder=0)
    ax.scatter(within["Week_within"], within["Y_within"], s=8,
               color="#747C82", alpha=0.30, linewidths=0)
    ax.fill_between(within_curve["W_within"], within_curve["CI95_lower"],
                    within_curve["CI95_upper"], color="#A9CED0", alpha=0.42, linewidth=0)
    ax.plot(within_curve["W_within"], within_curve["WB_M4_centered_adjusted_prediction"],
            color="#236A70", linewidth=1.7)
    ax.set_xlabel("个体内孕周偏差 / 周", fontfamily="SimSun")
    ax.set_ylabel("Y浓度个体内偏差 / 百分点", fontfamily="SimSun")
    ax.text(0.02, 0.98, "(b)", transform=ax.transAxes, va="top", ha="left", fontweight="bold", fontsize=9)
    ax.text(0.13, 0.98, "个体内", transform=ax.transAxes, va="top", ha="left",
            fontfamily="SimSun", fontweight="bold", fontsize=9)
    ax.text(0.62, 0.94, "WB-M4中心斜率", transform=ax.transAxes, va="top", ha="center",
            color="#1D585D", fontfamily="SimSun", fontsize=8.1)
    ax.text(0.62, 0.84, r"$=+0.363$", transform=ax.transAxes, va="top", ha="center",
            color="#1D585D", fontsize=8.3)

    for axis in axes:
        axis.grid(axis="y", color="#D9DCDE", linewidth=0.45, alpha=0.75)
        axis.set_axisbelow(True)
        axis.spines["top"].set_visible(False)
        axis.spines["right"].set_visible(False)
        axis.tick_params(length=3, width=0.6, pad=2)

    OUTPUT.mkdir(parents=True, exist_ok=True)
    metadata = {"Title": "Figure 2 - Adjusted within- and between-woman gestational-week effects",
                "Subject": "Frozen WB-M4 REML fixed effects and covariance",
                "Creator": "plot_figure2_from_frozen_curves.py"}
    stem = OUTPUT / "图2_2025C题孕周效应个体内_个体间分解"
    fig.savefig(stem.with_suffix(".pdf"), metadata=metadata)
    fig.savefig(stem.with_suffix(".png"), dpi=600, metadata=metadata)
    plt.close(fig)


if __name__ == "__main__":
    main()
