# 数学建模中的常用统计模型：从模型选择到实现（电子补充材料）

**Common Statistical Models in Mathematical Modeling: From Model Selection to Implementation — Supplementary Materials (S1–S6)**

本仓库为发表于《数学建模及其应用》（*Mathematical Modeling and Its Applications*，2026 年第 15 卷第 4 期）的论文**《数学建模中的常用统计模型：从模型选择到实现》**的配套电子补充材料，包含 18 个北太天元（Baltamatica）C 语言 BEX 扩展函数（`Baltamatica_C_BEX_Toolbox`）、2025 年全国大学生数学建模竞赛 C 题第一问完整建模与交叉核验脚本、4 类统计计算性能基准实验材料，以及论文全部高清矢量图件的冻结源数据与一键绘图脚本。

---

## 目录结构与论文对应（S1—S6）

| 编号 | 目录 | 核心内容 | 建议入口 | 对应论文位置 |
|---|---|---|---|---|
| **S1** | [`S1_code`](S1_code/) | 10 类任务、18 个 C-BEX 源码、构建脚本、冒烟测试、日志及 Windows x64 二进制（`.bexw64`） | [`S1_code/README.md`](S1_code/README.md) | 第 5 节、表 4、附录 A |
| **S2** | [`S2_2025C_Q1`](S2_2025C_Q1/) | 2025 年 C 题第一问官方来源校验、清洗脚本、去标识化数据、混合效应模型、按孕妇分组 5 折 CV 及 R/Python 核验 | [`S2_2025C_Q1/README.md`](S2_2025C_Q1/README.md) | 第 6.1 节、表 5—表 6、图 2 |
| **S3** | [`S3_benchmarks`](S3_benchmarks/) | K-means、距离相关、Lasso 与 DBSCAN 的基准协议、逐次计时、汇总结果及运行日志 | [`S3_benchmarks/benchmark_protocol.md`](S3_benchmarks/benchmark_protocol.md) | 第 6.2—6.4 节、表 7、图 3—图 4 |
| **S4** | [`S4_figures`](S4_figures/) | 图 1—图 4 冻结源数据、统一绘图脚本与定稿矢量图（PDF / SVG / 600 dpi PNG） | [`S4_figures/README.md`](S4_figures/README.md) | 图 1—图 4 |
| **S5** | [`S5_environment`](S5_environment/) | Windows、北太天元 2025.0.0（SDK API 3.9）、MSVC 19.44、Python 3.11、R 4.5.1 与单线程配置 | [`S5_environment/reproduction_notes.md`](S5_environment/reproduction_notes.md) | 第 6 节实验环境 |
| **S6** | [`S6_documentation`](S6_documentation/) | 18 个 C-BEX 函数接口清单、时间/空间复杂度、基准协议与已知工程边界 | [`S6_documentation/function_manifest.tsv`](S6_documentation/function_manifest.tsv) | 附录 A（表 A1、续表 A1） |

- 机器可读索引：[`SUBMISSION_INDEX.tsv`](SUBMISSION_INDEX.tsv)
- 全仓库文件清单与完整性校验：[`MANIFEST.tsv`](MANIFEST.tsv)、[`SHA256SUMS.txt`](SHA256SUMS.txt)

---

## 核心图表数据对应

- **表 5（2025 年 C 题模型递进比较）**：`S2_2025C_Q1/results/table_case_model_progression_v1.1.tsv`、`mixed_model_R2_comparison.tsv`、`group_cv_refined.tsv`
- **表 6（最终 WB-M4 REML 固定效应估计）**：`S2_2025C_Q1/results/final_WB_M4_REML_fixed_effects.tsv`（完整 ML/REML 对比与协方差矩阵见同目录 `ML_REML_fixed_effects.tsv`、`final_REML_fixed_covariance.csv`）
- **表 7（不同实现性能比较）**：`S3_benchmarks/summarized_results/table7_source_data_v2.3.csv`
- **图 1—图 4（最终定稿矢量图件）**：`S4_figures/exported_figures/`（可由 `S4_figures/plotting_scripts/generate_revised_figures.py` 从冻结源数据直接复现）

---

## 快速复现指南

1. **检查软硬件与单线程环境**：先阅读 [`S5_environment/reproduction_notes.md`](S5_environment/reproduction_notes.md)，按需设置 `BALTAMATICA_HOME` 并配置单线程环境变量（`OMP_NUM_THREADS=1`、`OPENBLAS_NUM_THREADS=1`、`MKL_NUM_THREADS=1` 等）。
2. **编译与测试 18 个 C-BEX 扩展（S1）**：进入 `S1_code/c_bex_sources/Baltamatica_C_BEX_Toolbox/`，使用 `build_all.cmd`（MSVC `/O2 /std:c11`）编译并运行 `test_all.cmd` 复现分组冒烟测试；Windows x64 预编译二进制见 `S1_code/windows_x64_binaries/`。
3. **复现 2025 年 C 题第一问（S2）**：按 [`S2_2025C_Q1/README.md`](S2_2025C_Q1/README.md) 从组委会官方页面下载原始赛题附件并核验 SHA-256 后运行预处理脚本，或直接使用去标识化中间表运行 `scripts/run_phase_A.cmd` 与 `scripts/run_phase_A1.cmd`。
4. **复现性能基准实验（S3）**：按 [`S3_benchmarks/benchmark_protocol.md`](S3_benchmarks/benchmark_protocol.md) 使用冻结输入数据与固定随机种子运行 `S3_benchmarks/scripts/` 中的各任务脚本。
5. **一键重绘论文全部 4 张高清矢量图（S4）**：
   ```bash
   python S4_figures/plotting_scripts/generate_revised_figures.py
   ```
6. **校验补充材料完整性**：
   ```bash
   sha256sum -c SHA256SUMS.txt
   ```

---

## 数据再分发与使用边界说明

- **竞赛原始数据不作再分发**：全国大学生数学建模竞赛组委会官方发布页未明确附件数据的再分发许可，故本仓库**不包含**官方原始压缩包、赛题 PDF 或原始 XLSX 文件。读者可从[全国大学生数学建模竞赛官网](https://www.mcm.edu.cn/html_cn/node/03c91a444e62eee81a3740fa97a461a6.html)获取原始文件，并依据 [`S2_2025C_Q1/official_source/official_source_manifest.tsv`](S2_2025C_Q1/official_source/official_source_manifest.tsv) 核对 SHA-256 后再运行清洗脚本。
- **统计分析与医学边界**：S2 中对 2025 年 C 题的分析仅用于讨论重复测量统计建模方法与竞赛数据中的统计关联，**不构成临床诊断或产前检测建议**。
- **软件环境与二进制边界**：`S1_code/windows_x64_binaries/` 中的 `.bexw64` 仅在 Windows 11 x64 + 北太天元 2025.0.0（SDK API 3.9）+ MSVC 19.44 环境下完成编译与代表性数值验证；更换操作系统、编译器或 SDK 版本后请重新编译并测试（详见 [`S6_documentation/known_limitations.md`](S6_documentation/known_limitations.md)）。

---

## 引用方式（Citation）

**GB/T 7714 格式**：
> 王伟楠, 卢朓, 邓明华. 数学建模中的常用统计模型：从模型选择到实现[J]. 数学建模及其应用, 2026, 15(4).

**BibTeX**：
```bibtex
@article{wang2026statistical_models_baltamatica,
  author  = {Wang, Weinan and Lu, Tiao and Deng, Minghua},
  title   = {Common Statistical Models in Mathematical Modeling: From Model Selection to Implementation},
  journal = {Mathematical Modeling and Its Applications},
  year    = {2026},
  volume  = {15},
  number  = {4},
  note    = {In Chinese}
}
```

## 许可协议（License）

- 源代码与复现脚本采用 [MIT License](LICENSE) 开源。
- 配套说明文档、去标识化中间数据表及论文图件采用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 许可共享。
