# S4: Figure Sources & Publication-Grade Vector Exports

本目录包含论文图 1—图 4 的冻结源数据（`source_data/`）、绘图脚本（`plotting_scripts/`）与最终定稿高清矢量图件（`exported_figures/`，均提供 PDF 矢量、SVG 矢量与 600 dpi PNG）。

## 一键复现全部定稿图件

无需重新拟合混合效应模型或重跑基准实验，直接运行以下命令即可从冻结源数据完整复现图 1—图 4：

```bash
python S4_figures/plotting_scripts/generate_revised_figures.py
```

## 图件清单（`exported_figures/`）

- **图 1（模型选择与北太天元实现框架）**：`图1_模型选择与北太天元实现框架_{矢量.pdf,矢量.svg,600dpi.png}`
- **图 2（2025 年 C 题孕周效应个体内—个体间分解）**：`图2_2025C题孕周效应个体内_个体间分解_{矢量.pdf,矢量.svg,600dpi.png}`
- **图 3（K-means 多尺度运行时间）**：`图3_KMeans多尺度运行时间_{矢量.pdf,矢量.svg,600dpi.png}`
- **图 4（距离相关多尺度运行时间）**：`图4_距离相关多尺度运行时间_{矢量.pdf,矢量.svg,600dpi.png}`

## 脚本说明（`plotting_scripts/`）

- `generate_revised_figures.py`：最终定稿统一绘图脚本（复现上述全部 4 组高清矢量图件）。
- `make_figure1_v2.py`、`plot_figure2_from_frozen_curves.py`、`plot_performance_figures.py`：早期版本分图脚本，保留供审计追溯。
- 正文表格（表 5—表 7）的数值来源分别存放在 `S2_2025C_Q1/results/` 与 `S3_benchmarks/summarized_results/`。
