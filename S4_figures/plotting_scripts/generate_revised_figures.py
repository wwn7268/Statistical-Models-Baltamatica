"""Generate revised publication-grade Figures 1-4 (vector PDF, SVG, and 600 dpi PNG).

All numeric figures read directly from the frozen source data in:
    ../source_data
without refitting models or altering benchmark numbers.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import warnings

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm, patheffects
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from matplotlib.ticker import NullFormatter
import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
S4_ROOT = HERE.parent
SOURCE = S4_ROOT / "source_data"
DEFAULT_OUTPUT = S4_ROOT.parent / "reproduction_output" / "figures"

# Unified journal style: Times New Roman for Latin/digits + SimSun for Chinese
JOURNAL_STYLE = {
    "font.family": ["Times New Roman", "SimSun"],
    "axes.unicode_minus": False,
    "font.size": 9.5,
    "axes.labelsize": 10.2,
    "xtick.labelsize": 8.8,
    "ytick.labelsize": 8.8,
    "legend.fontsize": 8.5,
    "axes.linewidth": 0.75,
    "mathtext.fontset": "stix",
    "mathtext.default": "regular",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "path",  # preserve glyphs even without local Chinese fonts
}


# Use a Chinese family for mixed MathText labels and a Latin family elsewhere.
CJK_FAMILIES = (
    "SimSun", "Songti SC", "STSong", "Noto Serif CJK SC", "Source Han Serif SC",
    "Noto Sans CJK SC", "Noto Sans SC", "Source Han Sans SC", "Microsoft YaHei",
    "SimHei", "PingFang SC", "Hiragino Sans GB", "WenQuanYi Zen Hei",
    "Arial Unicode MS", "Noto Sans CJK JP", "Noto Serif CJK JP",
)


def configure_fonts(font_path: Path | None) -> None:
    if font_path:
        path = font_path.expanduser().resolve(strict=True)
        fm.fontManager.addfont(path)
        families = [fm.FontProperties(fname=path).get_name()]
    else:
        families = CJK_FAMILIES
    installed = {entry.name for entry in fm.fontManager.ttflist}
    latin = "Times New Roman" if "Times New Roman" in installed else "STIXGeneral"
    for family in families:
        if family not in installed:
            continue
        try:
            path = fm.findfont(fm.FontProperties(family=[family]), fallback_to_default=False)
            face = fm.get_font(path)
        except (OSError, ValueError, RuntimeError):
            continue
        if all(face.get_char_index(ord(c)) for c in "孕周浓度统计模型组间维（），"):
            JOURNAL_STYLE["font.family"] = [latin, family]
            print(f"Fonts: {latin}, {family}")
            return
    raise ValueError(
        "未找到能显示图中文字的字体。请安装思源宋体或 Noto Sans CJK SC，"
        "或使用 --font 指定中文字体文件。"
    )


def save_figure(fig: plt.Figure, output: Path, stem: str, title: str) -> None:
    metadata = {
        "Title": title,
        "Creator": "generate_revised_figures.py",
        "Subject": "Revised manuscript figure exported from frozen source data",
    }
    fig.savefig(
        output / f"{stem}_矢量.pdf",
        bbox_inches="tight",
        pad_inches=0.06,
        facecolor="white",
        metadata=metadata,
    )
    fig.savefig(
        output / f"{stem}_矢量.svg",
        bbox_inches="tight",
        pad_inches=0.06,
        facecolor="white",
    )
    fig.savefig(
        output / f"{stem}_600dpi.png",
        dpi=600,
        bbox_inches="tight",
        pad_inches=0.06,
        facecolor="white",
        metadata=metadata,
    )
    plt.close(fig)


def draw_figure1(output: Path) -> None:
    """Figure 1: Model selection & Baltamatica implementation framework (large legible text)."""
    with mpl.rc_context(JOURNAL_STYLE):
        fig, ax = plt.subplots(figsize=(14.4, 9.8))
        fig.patch.set_facecolor("white")
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.axis("off")

        def flow_box(
            x: float,
            y: float,
            width: float,
            height: float,
            title: str,
            detail: str,
            face: str,
            edge: str,
            branch: bool = False,
        ) -> None:
            box = FancyBboxPatch(
                (x, y),
                width,
                height,
                boxstyle="round,pad=0,rounding_size=0.012",
                linewidth=1.8,
                edgecolor=edge,
                facecolor=face,
            )
            ax.add_patch(box)
            heading = ax.text(
                x + width / 2,
                y + height * (0.68 if detail else 0.50),
                title,
                ha="center",
                va="center",
                fontsize=20.0 if branch else 26.0,
                color="#111111",
            )
            heading.set_path_effects(
                [patheffects.withStroke(linewidth=0.40, foreground="#111111")]
            )
            if detail:
                ax.text(
                    x + width / 2,
                    y + height * 0.25,
                    detail,
                    ha="center",
                    va="center",
                    fontsize=17.2 if branch else 21.0,
                    color="#1A1A1A",
                )

        # Wide centered main column so subtitles inside boxes can be large & ultra-legible
        main_x = 0.12
        main_w = 0.76
        main_cx = main_x + main_w / 2  # 0.50

        stages = [
            (
                0.865,
                0.122,
                "研究问题与分析目标",
                "解释 / 预测 / 分类 / 分群 / 推断",
                "#DDEFFC",
                "#006BC4",
            ),
            (
                0.708,
                0.122,
                "数据结构与观测单位",
                "连续或分类 / 高维 / 重复测量 / 时空依赖 / 类别不平衡",
                "#E2F2DF",
                "#23833B",
            ),
            (
                0.551,
                0.122,
                "选择候选统计模型",
                "降维 / 聚类 / 分类 / 回归 / 统计推断",
                "#FFE7CF",
                "#F27915",
            ),
            (
                0.394,
                0.122,
                "模型诊断与评价",
                "模型假设 / 敏感性分析 / 交叉验证 / 稳定性 / 效应量",
                "#E8DDF7",
                "#7439C8",
            ),
            (0.280, 0.079, "确定统计模型", "", "#FBD9DA", "#E71D36"),
            (0.166, 0.079, "选择计算实现方式", "", "#DDEFFC", "#006BC4"),
        ]

        for index, (y, height, title, detail, face, edge) in enumerate(stages):
            flow_box(main_x, y, main_w, height, title, detail, face, edge)
            if index < len(stages) - 1:
                next_y, next_height = stages[index + 1][:2]
                ax.add_patch(
                    FancyArrowPatch(
                        (main_cx, y - 0.002),
                        (main_cx, next_y + next_height + 0.002),
                        arrowstyle="-|>",
                        mutation_scale=20,
                        linewidth=1.7,
                        color="#363A3C",
                        shrinkA=0,
                        shrinkB=1,
                    )
                )

        # Clean iterative feedback arrow without extra small text
        y_diag_mid = 0.394 + 0.122 / 2
        y_cand_mid = 0.551 + 0.122 / 2
        fb_x = main_x + main_w + 0.045  # 0.925
        ax.plot(
            [main_x + main_w + 0.002, fb_x, fb_x],
            [y_diag_mid, y_diag_mid, y_cand_mid],
            color="#6E5D8A",
            linewidth=1.6,
            linestyle="--",
        )
        ax.add_patch(
            FancyArrowPatch(
                (fb_x, y_cand_mid),
                (main_x + main_w + 0.002, y_cand_mid),
                arrowstyle="-|>",
                mutation_scale=18,
                linewidth=1.6,
                linestyle="--",
                color="#6E5D8A",
                shrinkA=0,
                shrinkB=1,
            )
        )

        # Four bottom implementation branches (tall & airy, no bottom small text/bracket)
        branches = [
            ("北太天元原生函数", "常用统计与计算函数"),
            ("矩阵运算", "基于矩阵的实现"),
            ("C-BEX 扩展", "面向复杂算法的定制实现"),
            ("外部成熟库", "对接已成熟的软件库"),
        ]
        branch_x = [0.008, 0.258, 0.508, 0.758]
        branch_width = 0.234
        centers = [x + branch_width / 2 for x in branch_x]

        ax.plot([main_cx, main_cx], [0.166, 0.140], color="#363A3C", linewidth=1.7)
        ax.plot([centers[0], centers[-1]], [0.140, 0.140], color="#363A3C", linewidth=1.7)
        for x, center, (title, detail) in zip(branch_x, centers, branches):
            flow_box(
                x,
                0.012,
                branch_width,
                0.104,
                title,
                detail,
                "#E2F1FC",
                "#006BC4",
                branch=True,
            )
            ax.add_patch(
                FancyArrowPatch(
                    (center, 0.140),
                    (center, 0.118),
                    arrowstyle="-|>",
                    mutation_scale=18,
                    linewidth=1.7,
                    color="#363A3C",
                    shrinkA=0,
                    shrinkB=1,
                )
            )

        fig.subplots_adjust(left=0.006, right=0.994, top=0.994, bottom=0.006)
        save_figure(
            fig,
            output,
            "图1_模型选择与北太天元实现框架",
            "统计模型选择与北太天元实现的框架",
        )


def figure2_sources():
    """Read and verify the observations, fixed effects and pointwise bands without drawing."""
    between = pd.read_csv(SOURCE / "figure_case_CQ1_v1.1_between_points.tsv", sep="\t")
    within = pd.read_csv(SOURCE / "figure_case_CQ1_v1.1_within_points.tsv", sep="\t")
    between_curve = pd.read_csv(
        SOURCE / "figure_case_CQ1_v1.1_between_curve.tsv", sep="\t"
    )
    within_curve = pd.read_csv(
        SOURCE / "figure_case_CQ1_v1.1_within_curve.tsv", sep="\t"
    )

    beta = pd.read_csv(
        SOURCE / "final_WB_M4_REML_fixed_effects.tsv", sep="\t", index_col="term"
    )["estimate"]
    # The displayed within slope is evaluated at zero deviation. Check that
    # the two frozen curves and these annotations use the same coefficients.
    between_fit = beta["Intercept"] + beta["Week_between"] * between_curve["W_between"]

    def within_fit(w: pd.Series) -> pd.Series:
        return beta["Week_within"] * w + beta["Week_within2"] * w**2

    centered = within_fit(within_curve["W_within"]) - within_fit(within["Week_within"]).mean()
    # Pointwise Wald bands for fixed-effect contrasts; Table 6 instead uses t(1015).
    covariance = pd.read_csv(SOURCE / "final_WB_M4_REML_fixed_covariance.csv", index_col=0)
    covariance = covariance.loc[beta.index, beta.index].to_numpy()
    for data, mean, variable in ((between_curve, between_fit, "W_between"),
                                 (within_curve, centered, "W_within")):
        x = data[variable].to_numpy()
        design = np.zeros((len(x), len(beta)))
        if variable == "W_between":
            design[:, 0], design[:, 3] = 1, x
        else:
            w = within["Week_within"]
            design[:, 1] = x - w.mean()
            design[:, 2] = x**2 - (w**2).mean()
        margin = 1.96 * np.sqrt(((design @ covariance) * design).sum(axis=1))
        np.testing.assert_allclose(data[["CI95_lower", "CI95_upper"]],
                                   np.column_stack([mean - margin, mean + margin]),
                                   rtol=0, atol=1e-6, err_msg=variable)
    if not (
        (between_fit - between_curve["WB_M4_adjusted_prediction_at_centered_BMI_0"]).abs().le(1e-6).all()
        and (centered - within_curve["WB_M4_centered_adjusted_prediction"]).abs().le(1e-6).all()
    ):
        raise ValueError("图 2 的固定效应与曲线不一致，请检查 source_data 中的配套数据。")
    return between, within, between_curve, within_curve, beta


def draw_figure2(output: Path) -> None:
    """Figure 2: Within- and between-individual gestational week decomposition."""
    between, within, between_curve, within_curve, beta = figure2_sources()

    style = {
        **JOURNAL_STYLE,
        "font.size": 8.5,
        "axes.labelsize": 9.2,
        "xtick.labelsize": 8.2,
        "ytick.labelsize": 8.2,
        "axes.linewidth": 0.7,
    }
    with mpl.rc_context(style):
        fig, axes = plt.subplots(1, 2, figsize=(160 / 25.4, 68 / 25.4))
        fig.subplots_adjust(left=0.082, right=0.985, bottom=0.19, top=0.95, wspace=0.27)

        # Panel (a): Between-individual
        ax = axes[0]
        ax.scatter(
            between["mean_Week_patient"],
            between["mean_Y_patient"],
            s=12,
            color="#6F777D",
            alpha=0.48,
            linewidths=0,
        )
        ax.fill_between(
            between_curve["mean_Week_patient"],
            between_curve["CI95_lower"],
            between_curve["CI95_upper"],
            color="#D8B5AE",
            alpha=0.45,
            linewidth=0,
        )
        ax.plot(
            between_curve["mean_Week_patient"],
            between_curve["WB_M4_adjusted_prediction_at_centered_BMI_0"],
            color="#93473D",
            linewidth=1.75,
        )
        ax.set_xlabel("个体平均检测孕周/周")
        ax.set_ylabel("个体平均Y染色体浓度/%")
        ax.set_yticks([2.5, 5.0, 7.5, 10.0, 12.5, 15.0, 17.5, 20.0])
        ax.text(
            0.025,
            0.975,
            "(a) 个体间",
            transform=ax.transAxes,
            va="top",
            ha="left",
            fontsize=9.0,
            color="#111111",
        )
        ax.text(
            0.52,
            0.94,
            "WB-M4 调整后",
            transform=ax.transAxes,
            va="top",
            ha="center",
            color="#71372F",
            fontsize=8.3,
        )
        ax.text(
            0.52,
            0.84,
            r"$\mathit{\beta}_{\mathit{B}} = \mathrm{%+.3f}$" % beta["Week_between"],
            transform=ax.transAxes,
            va="top",
            ha="center",
            color="#71372F",
            fontsize=8.6,
        )

        # Panel (b): Within-individual
        ax = axes[1]
        ax.axhline(0, color="#A8ADB1", linewidth=0.75, linestyle=(0, (3, 3)), zorder=0)
        ax.scatter(
            within["Week_within"],
            within["Y_within"],
            s=8,
            color="#747C82",
            alpha=0.30,
            linewidths=0,
        )
        ax.fill_between(
            within_curve["W_within"],
            within_curve["CI95_lower"],
            within_curve["CI95_upper"],
            color="#A9CED0",
            alpha=0.42,
            linewidth=0,
        )
        ax.plot(
            within_curve["W_within"],
            within_curve["WB_M4_centered_adjusted_prediction"],
            color="#236A70",
            linewidth=1.75,
        )
        ax.set_xlabel("个体内孕周偏差/周")
        ax.set_ylabel("Y浓度个体内偏差/百分点")
        ax.set_yticks([-7.5, -5.0, -2.5, 0.0, 2.5, 5.0, 7.5])
        ax.text(
            0.025,
            0.975,
            "(b) 个体内",
            transform=ax.transAxes,
            va="top",
            ha="left",
            fontsize=9.0,
            color="#111111",
        )
        ax.text(
            0.50,
            0.94,
            "WB-M4 中心斜率",
            transform=ax.transAxes,
            va="top",
            ha="center",
            color="#1D585D",
            fontsize=8.3,
        )
        ax.text(
            0.50,
            0.84,
            r"$\mathit{\beta}_{\mathit{W}} = \mathrm{%+.3f}$" % beta["Week_within"],
            transform=ax.transAxes,
            va="top",
            ha="center",
            color="#1D585D",
            fontsize=8.6,
        )

        for axis in axes:
            axis.grid(axis="y", color="#D9DCDE", linewidth=0.45, alpha=0.75)
            axis.set_axisbelow(True)
            axis.spines["top"].set_visible(False)
            axis.spines["right"].set_visible(False)
            axis.tick_params(length=3, width=0.65, pad=2.5)

        save_figure(
            fig,
            output,
            "图2_2025C题孕周效应个体内_个体间分解",
            "2025年C题第一问中孕周效应的个体内与个体间分解",
        )


def summarize_times(frame: pd.DataFrame) -> pd.DataFrame:
    return (
        frame.groupby(["implementation", "n"], sort=False)
        .agg(mean_seconds=("seconds", "mean"), std_seconds=("seconds", "std"))
        .reset_index()
    )


def load_kmeans_summary() -> tuple[pd.DataFrame, float]:
    columns = [
        "n",
        "method_id",
        "trial",
        "seconds",
        "sse",
        "best_iterations",
        "total_iterations",
    ]
    baltamatica = pd.read_csv(
        SOURCE / "kmeans_baltamatica_multiscale_raw.csv",
        header=None,
        names=columns,
    )
    method_names = {
        1: "北太天元 .m 基线",
        2: "北太天元原生 kmeans",
        3: "C++ BEX",
        4: "纯 C-BEX",
    }
    baltamatica["implementation"] = baltamatica["method_id"].map(method_names)
    python = pd.read_csv(SOURCE / "kmeans_python_multiscale_raw.csv")
    python["implementation"] = "Python scikit-learn"
    r_frame = pd.read_csv(SOURCE / "kmeans_r_multiscale_raw.csv")
    r_frame["implementation"] = "R stats::kmeans"
    raw = pd.concat(
        [
            baltamatica[["implementation", "n", "seconds"]],
            python[["implementation", "n", "seconds"]],
            r_frame[["implementation", "n", "seconds"]],
        ],
        ignore_index=True,
    )
    summary = summarize_times(raw)
    full = summary[summary["n"] == 120000].set_index("implementation")
    speedup = float(full.loc["北太天元 .m 基线", "mean_seconds"]) / float(
        full.loc["纯 C-BEX", "mean_seconds"]
    )
    return summary, speedup


def load_dcor_summary() -> tuple[pd.DataFrame, float]:
    columns = [
        "n",
        "trial",
        "seconds",
        "distance_correlation",
        "distance_covariance_squared",
        "distance_variance_x_squared",
        "distance_variance_y_squared",
        "status",
    ]
    bex = pd.read_csv(
        SOURCE / "distance_correlation_bex_multiscale_raw.csv",
        header=None,
        names=columns,
    )
    bex["implementation"] = "纯 C-BEX"
    python = pd.read_csv(SOURCE / "distance_correlation_python_multiscale_raw.csv")
    python["implementation"] = python["implementation"].replace(
        {
            "Python dcor AVL+Numba": "Python dcor (AVL+Numba)",
            "Pure Python loops": "纯 Python 循环",
        }
    )
    r_frame = pd.read_csv(SOURCE / "distance_correlation_r_multiscale_raw.csv")
    r_frame["implementation"] = r_frame["implementation"].replace(
        {
            "R native matrix": "R 原生矩阵",
            "Pure R byte-code loops": "纯 R 字节码循环",
        }
    )
    raw = pd.concat(
        [
            bex[["implementation", "n", "seconds"]],
            python[["implementation", "n", "seconds"]],
            r_frame[["implementation", "n", "seconds"]],
        ],
        ignore_index=True,
    )
    summary = summarize_times(raw)
    full = summary[summary["n"] == 2500].set_index("implementation")
    speedup = float(full.loc["纯 C-BEX", "mean_seconds"]) / float(
        full.loc["Python dcor (AVL+Numba)", "mean_seconds"]
    )
    return summary, speedup


def format_performance_axes(ax: plt.Axes) -> None:
    ax.grid(True, which="major", color="#D6DCE1", linewidth=0.65)
    ax.grid(True, which="minor", color="#EEF1F3", linewidth=0.40)
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(length=3.5, width=0.7, pad=3)
    ax.xaxis.set_minor_formatter(NullFormatter())


def draw_figure3(output: Path) -> None:
    """Figure 3: Multi-scale K-means runtime comparison (no redundant title)."""
    summary, speedup = load_kmeans_summary()
    order = [
        "北太天元 .m 基线",
        "北太天元原生 kmeans",
        "C++ BEX",
        "纯 C-BEX",
        "Python scikit-learn",
        "R stats::kmeans",
    ]
    colors = ["#4C78A8", "#72A0C1", "#E07B39", "#C23B22", "#3A7D44", "#8E5EA2"]
    markers = ["o", "s", "^", "D", "P", "X"]

    with mpl.rc_context(JOURNAL_STYLE):
        fig, ax = plt.subplots(figsize=(6.8, 4.4))
        for name, color, marker in zip(order, colors, markers):
            group = summary[summary["implementation"] == name].sort_values("n")
            ax.errorbar(
                group["n"],
                group["mean_seconds"],
                yerr=group["std_seconds"].fillna(0),
                color=color,
                marker=marker,
                linewidth=1.75,
                markersize=5.4,
                capsize=2.6,
                label=name,
            )

        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xticks([3000, 30000, 120000], ["3 000", "30 000", "120 000"])
        ax.set_xlabel(
            r"样本量 $\mathit{n}$（二维，$\mathit{K}\mathrm{=4}$，固定 $\mathrm{5}$ 组初始中心）",
            fontfamily=JOURNAL_STYLE["font.family"][1],
        )
        ax.set_ylabel("单次运行时间/s（双对数尺度）")
        ax.margins(x=0.065)
        ax.set_ylim(0.006, 80)
        format_performance_axes(ax)

        ax.legend(
            ncol=2,
            frameon=False,
            loc="upper left",
            bbox_to_anchor=(0.01, 0.99),
            borderaxespad=0,
            columnspacing=1.8,
            handlelength=2.4,
            handletextpad=0.65,
            labelspacing=0.55,
            fontsize=8.6,
        )

        c_bex_y = float(
            summary[
                (summary["implementation"] == "纯 C-BEX")
                & (summary["n"] == 120000)
            ]["mean_seconds"].iloc[0]
        )
        ax.annotate(
            f"$\\mathit{{n}}\\mathrm{{=120\\,000}}$ 时，纯 $\\mathrm{{C\\text{{-}}BEX}}$\n相对 $\\mathrm{{.m}}$ 基线加速 $\\mathrm{{{speedup:.1f}}}$ 倍",
            xy=(120000, c_bex_y),
            xycoords="data",
            xytext=(0.51, 0.64),
            textcoords="axes fraction",
            ha="left",
            va="center",
            fontsize=8.6,
            fontfamily=JOURNAL_STYLE["font.family"][1],
            color="#8C2D1B",
            linespacing=1.35,
            arrowprops={
                "arrowstyle": "->",
                "color": "#A43B28",
                "linewidth": 1.05,
                "shrinkA": 4,
                "shrinkB": 5,
                "connectionstyle": "arc3,rad=-0.06",
            },
            bbox={
                "boxstyle": "round,pad=0.35,rounding_size=0.04",
                "facecolor": "white",
                "edgecolor": "#D4D8DB",
                "linewidth": 0.8,
                "alpha": 0.96,
            },
        )

        fig.subplots_adjust(left=0.125, right=0.98, bottom=0.14, top=0.97)
        save_figure(
            fig,
            output,
            "图3_KMeans多尺度运行时间",
            "相同输入与初始化下的 K-means 多尺度重复计时",
        )


def draw_figure4(output: Path) -> None:
    """Figure 4: Multi-scale distance correlation runtime & complexity comparison."""
    summary, speedup = load_dcor_summary()
    order = [
        "Python dcor (AVL+Numba)",
        "纯 C-BEX",
        "Python NumPy/SciPy",
        "R energy::dcor",
        "R 原生矩阵",
        "纯 Python 循环",
        "纯 R 字节码循环",
    ]
    colors = [
        "#2B7A78",
        "#C23B22",
        "#4C78A8",
        "#8E5EA2",
        "#72A0C1",
        "#E07B39",
        "#7A6652",
    ]
    markers = ["o", "D", "s", "P", "^", "X", "v"]

    with mpl.rc_context(JOURNAL_STYLE):
        fig, ax = plt.subplots(figsize=(6.8, 4.4))
        for name, color, marker in zip(order, colors, markers):
            group = summary[summary["implementation"] == name].sort_values("n")
            ax.errorbar(
                group["n"],
                group["mean_seconds"],
                yerr=group["std_seconds"].fillna(0),
                color=color,
                marker=marker,
                linewidth=1.7,
                markersize=5.2,
                capsize=2.5,
                label=name,
            )

        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xticks([500, 1000, 2500], ["500", "1 000", "2 500"])
        ax.set_xlabel(
            r"样本量 $\mathit{n}$（同一非线性模拟数据）",
            fontfamily=JOURNAL_STYLE["font.family"][1],
        )
        ax.set_ylabel("单次运行时间/s（双对数尺度）")
        ax.margins(x=0.065)
        ax.set_ylim(0.000045, 28)
        format_performance_axes(ax)

        ax.legend(
            ncol=2,
            frameon=False,
            loc="upper left",
            bbox_to_anchor=(0.01, 0.99),
            borderaxespad=0,
            columnspacing=1.6,
            handlelength=2.4,
            handletextpad=0.6,
            labelspacing=0.50,
            fontsize=8.4,
        )

        fast_y = float(
            summary[
                (summary["implementation"] == "Python dcor (AVL+Numba)")
                & (summary["n"] == 2500)
            ]["mean_seconds"].iloc[0]
        )
        # Place callout in clean lower-right whitespace so arrow crosses zero curves
        ax.annotate(
            f"$\\mathit{{n}}\\mathrm{{=2\\,500}}$ 时，$\\mathrm{{AVL}}$ 专用算法\n比 $\\mathit{{O}}(\\mathit{{n}}^\\mathrm{{2}})$ $\\mathrm{{C\\text{{-}}BEX}}$ 快 $\\mathrm{{{speedup:.1f}}}$ 倍",
            xy=(2500, fast_y),
            xycoords="data",
            xytext=(0.45, 0.12),
            textcoords="axes fraction",
            ha="left",
            va="center",
            fontsize=8.6,
            fontfamily=JOURNAL_STYLE["font.family"][1],
            color="#1E605E",
            linespacing=1.35,
            arrowprops={
                "arrowstyle": "->",
                "color": "#287F7B",
                "linewidth": 1.05,
                "shrinkA": 5,
                "shrinkB": 6,
                "connectionstyle": "arc3,rad=0.10",
            },
            bbox={
                "boxstyle": "round,pad=0.35,rounding_size=0.04",
                "facecolor": "white",
                "edgecolor": "#D4D8DB",
                "linewidth": 0.8,
                "alpha": 0.96,
            },
        )

        fig.subplots_adjust(left=0.125, right=0.98, bottom=0.14, top=0.97)
        save_figure(
            fig,
            output,
            "图4_距离相关多尺度运行时间",
            "距离相关不同算法的多尺度运行时间与复杂度对照",
        )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT, help="重绘文件目录")
    parser.add_argument("--font", type=Path, help="本机中文字体路径，例如 SimSun 或思源宋体")
    args = parser.parse_args()
    output = args.output_dir.expanduser().resolve()
    for archive in (SOURCE, S4_ROOT / "exported_figures"):
        if output.is_relative_to(archive.resolve()):
            parser.error("不能写入归档图片或源数据目录，请指定其他 --output-dir。")
    try:
        configure_fonts(args.font)
        output.mkdir(parents=True, exist_ok=True)
        with warnings.catch_warnings():
            warnings.filterwarnings("error", message=r"Glyph .* missing from .*")
            for draw in (draw_figure1, draw_figure2, draw_figure3, draw_figure4):
                draw(output)
    except UserWarning as exc:
        parser.error(f"所选字体存在缺字，请使用 --font 更换字体。{exc}")
    except (OSError, RuntimeError, ValueError) as exc:
        parser.error(str(exc))
    print(f"Revised vector & 600 dpi figures exported to: {output}")


if __name__ == "__main__":
    main()
