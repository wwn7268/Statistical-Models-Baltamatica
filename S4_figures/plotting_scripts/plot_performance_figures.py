from __future__ import annotations

import json
import math
from itertools import combinations
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import adjusted_rand_score, silhouette_score


BASE = Path(__file__).resolve().parent.parent
ROOT = BASE / 'source_data'
EXPORT = BASE.parent / "reproduction_output" / "legacy_figures"
plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Microsoft YaHei", "SimHei", "Arial Unicode MS"],
        "axes.unicode_minus": False,
        "font.size": 9.5,
        "axes.titlesize": 11,
        "axes.labelsize": 9.5,
        "legend.fontsize": 8.2,
        "figure.dpi": 130,
        "savefig.dpi": 300,
    }
)


def save_table(frame: pd.DataFrame, filename: str) -> None:
    EXPORT.mkdir(parents=True, exist_ok=True)
    frame.to_csv(EXPORT / filename, index=False, encoding="utf-8-sig")


def summarize_times(frame: pd.DataFrame, value_column: str) -> pd.DataFrame:
    summary = (
        frame.groupby(["implementation", "n"], sort=False)
        .agg(
            trials=("seconds", "size"),
            mean_seconds=("seconds", "mean"),
            std_seconds=("seconds", "std"),
            median_seconds=("seconds", "median"),
            q1_seconds=("seconds", lambda values: values.quantile(0.25)),
            q3_seconds=("seconds", lambda values: values.quantile(0.75)),
            result_mean=(value_column, "mean"),
            result_min=(value_column, "min"),
            result_max=(value_column, "max"),
        )
        .reset_index()
    )
    return summary


def aligned_match_fraction(reference: np.ndarray, candidate: np.ndarray) -> float:
    reference = np.asarray(reference, dtype=int).ravel()
    candidate = np.asarray(candidate, dtype=int).ravel()
    ref_values = np.unique(reference)
    candidate_values = np.unique(candidate)
    counts = np.zeros((len(ref_values), len(candidate_values)), dtype=np.int64)
    for row, ref_value in enumerate(ref_values):
        ref_mask = reference == ref_value
        for column, candidate_value in enumerate(candidate_values):
            counts[row, column] = np.sum(ref_mask & (candidate == candidate_value))
    rows, columns = linear_sum_assignment(-counts)
    return float(counts[rows, columns].sum() / reference.size)


def recompute_sse(data: np.ndarray, labels: np.ndarray) -> float:
    labels = np.asarray(labels, dtype=int).ravel()
    total = 0.0
    for value in np.unique(labels):
        cluster = data[labels == value]
        center = cluster.mean(axis=0)
        total += float(np.sum((cluster - center) ** 2))
    return total


def load_kmeans_results() -> tuple[pd.DataFrame, pd.DataFrame, dict[str, float]]:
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
        ROOT / "kmeans_baltamatica_multiscale_raw.csv",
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
    python = pd.read_csv(ROOT / "kmeans_python_multiscale_raw.csv")
    python["implementation"] = "Python scikit-learn"
    r_frame = pd.read_csv(ROOT / "kmeans_r_multiscale_raw.csv")
    r_frame["implementation"] = "R stats::kmeans"
    raw = pd.concat(
        [
            baltamatica[
                [
                    "implementation",
                    "n",
                    "trial",
                    "seconds",
                    "sse",
                    "best_iterations",
                    "total_iterations",
                ]
            ],
            python,
            r_frame,
        ],
        ignore_index=True,
    )
    save_table(raw, "kmeans_multiscale_all_raw.csv")
    summary = summarize_times(raw, "sse")
    summary = summary.rename(
        columns={
            "result_mean": "sse_mean",
            "result_min": "sse_min",
            "result_max": "sse_max",
        }
    )
    save_table(summary, "kmeans_multiscale_summary.csv")

    data = np.loadtxt(ROOT / "kmeans_overlap_120k.csv", delimiter=",")
    balt_labels = np.loadtxt(
        ROOT / "kmeans_baltamatica_full_labels.csv", delimiter=",", dtype=int
    )
    label_sets: dict[str, np.ndarray] = {
        method_names[index + 1]: balt_labels[:, index]
        for index in range(balt_labels.shape[1])
    }
    label_sets["Python scikit-learn"] = np.loadtxt(
        ROOT / "kmeans_python_full_labels.csv", delimiter=",", dtype=int
    )
    label_sets["R stats::kmeans"] = np.loadtxt(
        ROOT / "kmeans_r_full_labels.csv", delimiter=",", dtype=int
    )
    reference = label_sets["纯 C-BEX"]
    reference_sse = recompute_sse(data, reference)
    accuracy_rows = []
    for name, labels in label_sets.items():
        sse = recompute_sse(data, labels)
        accuracy_rows.append(
            {
                "implementation": name,
                "n": data.shape[0],
                "adjusted_rand_index_vs_c_bex": adjusted_rand_score(
                    reference, labels
                ),
                "aligned_label_match_fraction": aligned_match_fraction(
                    reference, labels
                ),
                "recomputed_sse": sse,
                "relative_sse_difference_vs_c_bex": abs(sse - reference_sse)
                / reference_sse,
            }
        )
    accuracy = pd.DataFrame(accuracy_rows)
    save_table(accuracy, "kmeans_fullscale_correctness.csv")

    full = summary[summary["n"] == 120000].set_index("implementation")
    baseline = float(full.loc["北太天元 .m 基线", "mean_seconds"])
    key = {
        "baseline_mean_seconds": baseline,
        "native_mean_seconds": float(
            full.loc["北太天元原生 kmeans", "mean_seconds"]
        ),
        "cpp_bex_mean_seconds": float(full.loc["C++ BEX", "mean_seconds"]),
        "c_bex_mean_seconds": float(full.loc["纯 C-BEX", "mean_seconds"]),
        "python_mean_seconds": float(
            full.loc["Python scikit-learn", "mean_seconds"]
        ),
        "r_mean_seconds": float(full.loc["R stats::kmeans", "mean_seconds"]),
        "c_bex_speedup_vs_m": baseline
        / float(full.loc["纯 C-BEX", "mean_seconds"]),
        "max_relative_sse_difference": float(
            accuracy["relative_sse_difference_vs_c_bex"].max()
        ),
        "min_ari": float(accuracy["adjusted_rand_index_vs_c_bex"].min()),
    }
    return raw, summary, key


def load_dcor_results() -> tuple[pd.DataFrame, pd.DataFrame, dict[str, float]]:
    bex_columns = [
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
        ROOT / "distance_correlation_bex_multiscale_raw.csv",
        header=None,
        names=bex_columns,
    )
    bex["implementation"] = "纯 C-BEX"
    python = pd.read_csv(ROOT / "distance_correlation_python_multiscale_raw.csv")
    python["implementation"] = python["implementation"].replace(
        {
            "Python dcor AVL+Numba": "Python dcor（AVL+Numba）",
            "Python NumPy/SciPy": "Python NumPy/SciPy",
            "Pure Python loops": "纯 Python 循环",
        }
    )
    r_frame = pd.read_csv(ROOT / "distance_correlation_r_multiscale_raw.csv")
    r_frame["implementation"] = r_frame["implementation"].replace(
        {
            "R energy::dcor": "R energy::dcor",
            "R native matrix": "R 原生矩阵",
            "Pure R byte-code loops": "纯 R 字节码循环",
        }
    )
    common = [
        "implementation",
        "n",
        "trial",
        "seconds",
        "distance_correlation",
    ]
    raw = pd.concat(
        [bex[common], python[common], r_frame[common]], ignore_index=True
    )
    save_table(raw, "distance_correlation_multiscale_all_raw.csv")
    summary = summarize_times(raw, "distance_correlation")
    summary = summary.rename(
        columns={
            "result_mean": "distance_correlation_mean",
            "result_min": "distance_correlation_min",
            "result_max": "distance_correlation_max",
        }
    )
    reference_by_n = (
        summary[summary["implementation"] == "Python dcor（AVL+Numba）"]
        .set_index("n")["distance_correlation_mean"]
        .to_dict()
    )
    summary["absolute_difference_vs_dcor"] = summary.apply(
        lambda row: abs(
            row["distance_correlation_mean"] - reference_by_n[int(row["n"])]
        ),
        axis=1,
    )
    powers: dict[str, float] = {}
    for name, group in summary.groupby("implementation", sort=False):
        powers[name] = float(
            np.polyfit(
                np.log(group["n"].to_numpy(dtype=float)),
                np.log(group["mean_seconds"].to_numpy(dtype=float)),
                1,
            )[0]
        )
    summary["empirical_time_exponent"] = summary["implementation"].map(powers)
    save_table(summary, "distance_correlation_multiscale_summary.csv")

    full = summary[summary["n"] == 2500].set_index("implementation")
    c_bex = float(full.loc["纯 C-BEX", "mean_seconds"])
    fast = float(full.loc["Python dcor（AVL+Numba）", "mean_seconds"])
    pure_python = float(full.loc["纯 Python 循环", "mean_seconds"])
    key = {
        "distance_correlation_n2500": float(
            full.loc["Python dcor（AVL+Numba）", "distance_correlation_mean"]
        ),
        "c_bex_mean_seconds": c_bex,
        "python_dcor_mean_seconds": fast,
        "python_numpy_scipy_mean_seconds": float(
            full.loc["Python NumPy/SciPy", "mean_seconds"]
        ),
        "r_energy_mean_seconds": float(
            full.loc["R energy::dcor", "mean_seconds"]
        ),
        "pure_python_mean_seconds": pure_python,
        "specialized_speedup_vs_c_bex": c_bex / fast,
        "c_bex_speedup_vs_pure_python": pure_python / c_bex,
        "max_absolute_numerical_difference": float(
            summary["absolute_difference_vs_dcor"].max()
        ),
    }
    return raw, summary, key


def save_figure(fig: plt.Figure, stem: str) -> None:
    EXPORT.mkdir(parents=True, exist_ok=True)
    fig.savefig(EXPORT / f"{stem}.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(EXPORT / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def draw_architecture() -> None:
    fig, ax = plt.subplots(figsize=(7.2, 5.2))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.text(
        0.5,
        0.965,
        "统计模型在北太天元中的四层实现架构",
        ha="center",
        va="top",
        fontsize=13,
        fontweight="bold",
        color="#183B56",
    )
    layers = [
        (
            0.765,
            "层 1  原生统计函数",
            "建立可解释、可核验的正确基线    pca · kmeans · fitlm · lasso",
            "#D9EAF7",
            "#2878A5",
        ),
        (
            0.585,
            "层 2  矩阵与向量函数",
            "把循环改写为批量运算与线性代数    svd · eig · qr · gpuArray",
            "#DDEEDB",
            "#3C7A57",
        ),
        (
            0.405,
            "层 3  C-BEX 热点内核",
            "迁移已测得的循环密集步骤    距离计算 · 质心更新 · 重采样",
            "#F8E6BF",
            "#B46B18",
        ),
        (
            0.225,
            "层 4  外部成熟库封装",
            "复用经过验证的复杂算法与硬件后端    BLAS/LAPACK · 专用求解器",
            "#F3D8D5",
            "#A8463B",
        ),
    ]
    for y, title, subtitle, face, edge in layers:
        box = FancyBboxPatch(
            (0.08, y),
            0.84,
            0.125,
            boxstyle="round,pad=0.012,rounding_size=0.012",
            linewidth=1.2,
            edgecolor=edge,
            facecolor=face,
        )
        ax.add_patch(box)
        ax.text(0.115, y + 0.083, title, fontsize=10.5, fontweight="bold", color=edge)
        ax.text(0.115, y + 0.035, subtitle, fontsize=8.8, color="#2F3B45")
    for y in (0.745, 0.565, 0.385):
        ax.annotate(
            "",
            xy=(0.5, y - 0.015),
            xytext=(0.5, y + 0.015),
            arrowprops=dict(arrowstyle="-|>", lw=1.1, color="#5A6670"),
        )
    ax.text(
        0.5,
        0.115,
        "选择原则：先建立正确基线 → 测量热点 → 只迁移有证据的计算内核",
        ha="center",
        va="center",
        fontsize=9.2,
        color="#183B56",
        fontweight="bold",
    )
    ax.text(
        0.5,
        0.055,
        "统一验收：数值一致性、重复计时分布、峰值内存、版本与脚本留档",
        ha="center",
        va="center",
        fontsize=8.7,
        color="#4C5862",
    )
    save_figure(fig, "图1_四层实现架构")


def draw_kmeans(summary: pd.DataFrame, key: dict[str, float]) -> None:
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
    fig, ax = plt.subplots(figsize=(7.2, 4.7))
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
    ax.set_xticks([3000, 30000, 120000], ["3 000", "30 000", "120 000"])
    ax.set_xlabel("样本量 n（二维、K=4、固定 5 组初始中心）")
    ax.set_ylabel("单次运行时间 / s（对数尺度）")
    ax.set_title("相同输入与初始化下的 K-means 多尺度重复计时")
    ax.grid(True, which="major", color="#D6DCE1", linewidth=0.7)
    ax.grid(True, which="minor", color="#EEF1F3", linewidth=0.45)
    ax.legend(ncol=2, frameon=False, loc="upper left")
    ax.annotate(
        f"n=120 000 时，纯 C-BEX\n相对 .m 基线加速 {key['c_bex_speedup_vs_m']:.1f} 倍",
        xy=(120000, key["c_bex_mean_seconds"]),
        xytext=(27000, 0.12),
        arrowprops=dict(arrowstyle="->", color="#C23B22", lw=1),
        fontsize=8.6,
        color="#8C2D1B",
        bbox=dict(facecolor="white", edgecolor="#D9D9D9", pad=3),
    )
    fig.tight_layout()
    save_figure(fig, "图3_KMeans多尺度运行时间")


def draw_dcor(summary: pd.DataFrame, key: dict[str, float]) -> None:
    order = [
        "Python dcor（AVL+Numba）",
        "纯 C-BEX",
        "Python NumPy/SciPy",
        "R energy::dcor",
        "R 原生矩阵",
        "纯 Python 循环",
        "纯 R 字节码循环",
    ]
    colors = ["#2B7A78", "#C23B22", "#4C78A8", "#8E5EA2", "#72A0C1", "#E07B39", "#7A6652"]
    markers = ["o", "D", "s", "P", "^", "X", "v"]
    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    for name, color, marker in zip(order, colors, markers):
        group = summary[summary["implementation"] == name].sort_values("n")
        ax.errorbar(
            group["n"],
            group["mean_seconds"],
            yerr=group["std_seconds"].fillna(0),
            color=color,
            marker=marker,
            linewidth=1.6,
            markersize=5,
            capsize=2.3,
            label=name,
        )
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks([500, 1000, 2500], ["500", "1 000", "2 500"])
    ax.set_xlabel("样本量 n（同一非线性模拟数据）")
    ax.set_ylabel("单次运行时间 / s（双对数尺度）")
    ax.set_title("距离相关：语言、实现方式与算法复杂度的共同影响")
    ax.grid(True, which="major", color="#D6DCE1", linewidth=0.7)
    ax.grid(True, which="minor", color="#EEF1F3", linewidth=0.45)
    ax.legend(ncol=2, frameon=False, loc="upper left")
    ax.annotate(
        f"AVL 专用算法在 n=2 500 时\n比 O(n²) C-BEX 快 {key['specialized_speedup_vs_c_bex']:.1f} 倍",
        xy=(2500, key["python_dcor_mean_seconds"]),
        xytext=(620, 0.0012),
        arrowprops=dict(arrowstyle="->", color="#2B7A78", lw=1),
        fontsize=8.4,
        color="#1E605E",
        bbox=dict(facecolor="white", edgecolor="#D9D9D9", pad=3),
    )
    fig.tight_layout()
    save_figure(fig, "图4_距离相关多尺度运行时间")




def main() -> None:
    _, kmeans_summary, kmeans_key = load_kmeans_results()
    _, dcor_summary, dcor_key = load_dcor_results()
    draw_kmeans(kmeans_summary, kmeans_key)
    draw_dcor(dcor_summary, dcor_key)


if __name__ == "__main__":
    main()
