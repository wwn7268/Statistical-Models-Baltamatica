import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


ROOT = Path(__file__).resolve().parent
plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False


def load_json(name):
    return json.loads((ROOT / name).read_text(encoding="utf-8"))


def timing_summary(values):
    values = np.asarray(values, dtype=float).reshape(-1)
    return {
        "mean_seconds": float(values.mean()),
        "median_seconds": float(np.median(values)),
        "std_seconds": float(values.std(ddof=1)),
        "cv_percent": float(values.std(ddof=1) / values.mean() * 100.0),
        "min_seconds": float(values.min()),
        "max_seconds": float(values.max()),
        "trials": int(values.size),
    }


lasso_bex_times = np.loadtxt(ROOT / "lasso_bex_times.csv", delimiter=",")
lasso_bex_result = np.loadtxt(ROOT / "lasso_bex_result.csv", delimiter=",")
lasso_bex_memory = load_json("lasso_bex_memory.json")
lasso_python = load_json("lasso_python_result.json")

dbscan_bex_times = np.loadtxt(ROOT / "dbscan_bex_times.csv", delimiter=",")
dbscan_bex_result = np.loadtxt(ROOT / "dbscan_bex_result.csv", delimiter=",")
dbscan_bex_memory = load_json("dbscan_bex_memory.json")
dbscan_python = load_json("dbscan_python_result.json")

rows = []
rows.append(
    {
        "task": "Lasso",
        "implementation": "Baltamatica C-BEX",
        **timing_summary(lasso_bex_times),
        "incremental_peak_mb": lasso_bex_memory["incremental_peak_mb"],
        "quality_metric": "objective",
        "quality_value": float(lasso_bex_result[81]),
    }
)
rows.append(
    {
        "task": "Lasso",
        "implementation": "Python scikit-learn",
        **{
            key: lasso_python[key]
            for key in [
                "mean_seconds",
                "median_seconds",
                "std_seconds",
                "cv_percent",
                "min_seconds",
                "max_seconds",
                "trials",
            ]
        },
        "incremental_peak_mb": lasso_python["incremental_peak_mb"],
        "quality_metric": "objective",
        "quality_value": lasso_python["objective"],
    }
)
rows.append(
    {
        "task": "DBSCAN",
        "implementation": "Baltamatica C-BEX",
        **timing_summary(dbscan_bex_times),
        "incremental_peak_mb": dbscan_bex_memory["incremental_peak_mb"],
        "quality_metric": "cluster_count",
        "quality_value": float(dbscan_bex_result[0]),
    }
)
rows.append(
    {
        "task": "DBSCAN",
        "implementation": "Python scikit-learn kd-tree",
        **{
            key: dbscan_python[key]
            for key in [
                "mean_seconds",
                "median_seconds",
                "std_seconds",
                "cv_percent",
                "min_seconds",
                "max_seconds",
                "trials",
            ]
        },
        "incremental_peak_mb": dbscan_python["incremental_peak_mb"],
        "quality_metric": "cluster_count",
        "quality_value": dbscan_python["cluster_count"],
    }
)

with (ROOT / "revision_benchmark_summary.csv").open(
    "w",
    newline="",
    encoding="utf-8-sig",
) as handle:
    writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)

fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.8), dpi=180)
colors = ["#006D77", "#E29578", "#3A86FF", "#8338EC"]
labels = [
    "Lasso\nC-BEX",
    "Lasso\nscikit-learn",
    "DBSCAN\nC-BEX",
    "DBSCAN\nkd-tree",
]
means = [row["mean_seconds"] for row in rows]
stds = [row["std_seconds"] for row in rows]
memory = [row["incremental_peak_mb"] for row in rows]

axes[0].bar(labels, means, yerr=stds, capsize=4, color=colors)
axes[0].set_ylabel("平均时间（s）")
axes[0].set_title("运行时间：均值 ± 样本标准差（20 次）")
axes[0].grid(axis="y", alpha=0.25)
for index, value in enumerate(means):
    axes[0].text(index, value, f"{value:.4f}", ha="center", va="bottom")

axes[1].bar(labels, memory, color=colors)
axes[1].set_ylabel("增量峰值 RSS（MiB）")
axes[1].set_title("数据载入后的进程增量内存")
axes[1].grid(axis="y", alpha=0.25)
for index, value in enumerate(memory):
    axes[1].text(index, value, f"{value:.1f}", ha="center", va="bottom")

fig.suptitle("新增实验：Lasso 与 DBSCAN")
fig.tight_layout()
fig.savefig(ROOT / "新增实验_Lasso_DBSCAN_时间与内存.png", bbox_inches="tight")

print(json.dumps(rows, ensure_ascii=False, indent=2))
print(
    "Lasso max |beta difference|:",
    lasso_python["max_abs_beta_difference_vs_bex"],
)
print(
    "DBSCAN adjusted Rand index:",
    dbscan_python["adjusted_rand_vs_bex"],
)
