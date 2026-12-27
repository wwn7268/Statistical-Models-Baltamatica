from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch


OUT_DIR = Path(__file__).resolve().parents[2] / "reproduction_output" / "legacy_figures"


def add_box(ax, x, y, w, h, title, detail, face, edge):
    box = FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle="round,pad=0.012,rounding_size=0.018",
        linewidth=1.8,
        edgecolor=edge,
        facecolor=face,
    )
    ax.add_patch(box)
    ax.text(x + w / 2, y + h * 0.64, title, ha="center", va="center", fontsize=13, weight="bold", color="#17324d")
    ax.text(x + w / 2, y + h * 0.30, detail, ha="center", va="center", fontsize=9.2, color="#354654", linespacing=1.35)


def add_arrow(ax, x1, y1, x2, y2, color="#6b7785", width=1.6, style="-|>"):
    ax.add_patch(
        FancyArrowPatch(
            (x1, y1),
            (x2, y2),
            arrowstyle=style,
            mutation_scale=14,
            linewidth=width,
            color=color,
            shrinkA=2,
            shrinkB=2,
        )
    )


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Microsoft YaHei", "SimHei", "Noto Sans CJK SC", "Arial Unicode MS", "DejaVu Sans"],
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )

    fig, ax = plt.subplots(figsize=(12.8, 7.2), dpi=220)
    fig.patch.set_facecolor("white")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    ax.text(0.035, 0.91, "模型决策轴（先）", fontsize=14, weight="bold", color="#17324d", va="center")
    ax.plot([0.035, 0.965], [0.875, 0.875], color="#b7c1c9", linewidth=1.0)

    top_x = [0.04, 0.235, 0.43, 0.625, 0.82]
    top_titles = ["研究目标", "数据条件", "假设与机制", "模型与算法", "评价与诊断"]
    top_details = [
        "解释、预测、分群\n推断或决策",
        "样本量与维度\n类型、缺失、分组",
        "独立性、尺度\n分布与函数关系",
        "候选模型、损失\n约束与超参数",
        "泛化误差、效应量\n残差与稳定性",
    ]
    top_faces = ["#dcebf7", "#e8f1df", "#fff0cc", "#f5dfdf", "#e7e0f2"]
    top_edges = ["#3276a6", "#4e7f4b", "#b57916", "#a94d44", "#6f5a9b"]
    for i, x in enumerate(top_x):
        add_box(ax, x, 0.675, 0.145, 0.145, top_titles[i], top_details[i], top_faces[i], top_edges[i])
        if i < len(top_x) - 1:
            add_arrow(ax, x + 0.147, 0.747, top_x[i + 1] - 0.004, 0.747)

    ax.text(
        0.5,
        0.58,
        "模型、评价指标和验证方案确定后，再决定计算落在哪一层",
        ha="center",
        va="center",
        fontsize=11.5,
        weight="bold",
        color="#8f3d2e",
    )
    add_arrow(ax, 0.5, 0.655, 0.5, 0.615, color="#8f3d2e", width=2.1)
    add_arrow(ax, 0.5, 0.545, 0.5, 0.505, color="#8f3d2e", width=2.1)

    ax.text(0.035, 0.47, "实现分层轴（后）", fontsize=14, weight="bold", color="#17324d", va="center")
    ax.plot([0.035, 0.965], [0.435, 0.435], color="#b7c1c9", linewidth=1.0)

    bottom_x = [0.055, 0.285, 0.515, 0.745]
    bottom_titles = ["原生统计函数", "矩阵函数组合", "C-BEX热点内核", "外部成熟库封装"]
    bottom_details = [
        "建立正确基线\n优先复用诊断与边界处理",
        "调用QR、SVD、特征分解\n以向量化表达计算",
        "迁移已测得的密集循环\n搜索、批量重采样",
        "复用索引、优化、并行与GPU\n保留版本、许可和测试",
    ]
    bottom_faces = ["#dcebf7", "#e8f1df", "#fff0cc", "#f5dfdf"]
    bottom_edges = ["#3276a6", "#4e7f4b", "#b57916", "#a94d44"]
    for i, x in enumerate(bottom_x):
        add_box(ax, x, 0.225, 0.19, 0.155, bottom_titles[i], bottom_details[i], bottom_faces[i], bottom_edges[i])
        if i < len(bottom_x) - 1:
            add_arrow(ax, x + 0.193, 0.302, bottom_x[i + 1] - 0.004, 0.302)

    ax.text(
        0.5,
        0.14,
        "升级依据：数据规模、计算热点、内存约束、接口粒度与维护成本",
        ha="center",
        va="center",
        fontsize=10.7,
        color="#465563",
    )
    ax.text(
        0.5,
        0.065,
        "先明确统计问题和模型假设，再选择算法，最后选择实现层",
        ha="center",
        va="center",
        fontsize=13.2,
        weight="bold",
        color="#17324d",
    )

    fig.subplots_adjust(left=0.02, right=0.98, top=0.98, bottom=0.02)
    fig.savefig(OUT_DIR / "图1_模型选择与北太天元实现双轴框架.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(OUT_DIR / "图1_模型选择与北太天元实现双轴框架.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
