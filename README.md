# 数学建模中的常用统计模型：从模型选择到实现

王伟楠、卢朓、邓明华｜《数学建模及其应用》配套电子补充材料 S1–S6

首次下载建议先复算第 6 节。**基础流程无需北太天元、R 或竞赛原始附件。** 程序会用公开分析表重新拟合 C 题模型，按原分组运行五折验证，再用归档计时重建表 7。要在 Windows 上重编北太天元扩展，请从 [S1](S1_code/README.md) 开始。

## 快速开始

在 GitHub 选择 **Code → Download ZIP**，解压后进入包含 `reproduce.py` 的目录。建议使用 64 位 Python 3.11 或 3.12，在新虚拟环境中运行。以下两套命令任选其一。

**Windows 命令提示符（cmd.exe）**

```bat
py -3.12 -m venv .venv
.venv\Scripts\activate.bat
python -m pip install -r requirements.txt
python reproduce.py
```

**macOS 或 Linux**

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python reproduce.py
```

若 Windows 安装的是 Python 3.11，将首行的 `-3.12` 改为 `-3.11`。出现 `PASS: all requested checks completed.` 表示本次选择的检查均通过。输出写入 `reproduction_output/`，其中 `run_summary.json` 记录实际执行范围和版本。重复运行会更新同名结果，保留多次结果请为每次运行指定新的 `--output-dir`。

| 查阅位置 | 复算和核对方法 | 预期结果 |
|---|---|---|
| 表 5 及第 6.1 节 | `case/model_comparison.tsv` 与 `case/group_cv_refit.tsv` | 267 人、1,020 次抽血。WB-M3 和 WB-M4 的分组 RMSE 为 3.002 和 3.011 |
| 表 6 | `case/table6_refit.tsv` | WB-M4 的五个 REML 固定效应依次约为 7.312、0.363、0.038、−0.407、−0.170 |
| 表 7 | `benchmarks/table7_recomputed.csv` 与 `benchmarks/archive_checks.json` | 从 2,309 条正式计时重建 12 行均值和样本标准差，核验聚类、距离相关、Lasso 与 DBSCAN 的结果 |
| 图 1–4 | [论文图件](S4_figures/exported_figures/)与[重绘说明](S4_figures/README.md) | 基础流程检查原图和源数据，选择 `--figures` 另行输出 4 组 PDF、SVG 和 600 dpi PNG |

## 按需扩展

在已激活的虚拟环境中执行 `python -m pip install -r requirements-full.txt`，再按需要选择命令。下列选项可以组合。

| 命令 | 额外执行的工作 |
|---|---|
| `python reproduce.py --xlsx "/path/to/附件.xlsx"` | 从用户自行下载的原始附件清洗，核对公开表后重新拟合。请替换示例路径 |
| `python reproduce.py --python` | 用 statsmodels 交叉核验混合模型，在本机重跑四项 Python 基准 |
| `python reproduce.py --r` | 用 nlme 复核混合模型、异方差和 R²，重跑 R 的 K-means 与距离相关 |
| `python reproduce.py --figures` | 用归档源数据重绘图 1–4。中文字体可用宋体、思源宋体等，或用 `--font` 指定文件 |

使用 `--r` 需另装 R 并能在命令行找到 `Rscript`。可在 R 中运行 `install.packages(c("nlme", "energy"))`。首次运行扩展检查会有编译和多轮计时，可能需要几分钟。全部非北太天元检查可合并执行。

```bash
python reproduce.py --python --r --figures
```

**如何理解复现范围**　表 7 的历史计时可直接重建。本机重新计时以数值一致性为验收条件，耗时和峰值内存会随硬件、编译选项和运行时变化。逐记录随机五折对照在基础流程中从归档折指标重算，重新随机划分需要北太天元。默认检查核对了 18 个 C-BEX 源文件、二进制和 10 组历史日志。Windows 原生编译与测试另有专门入口。

## 论文与文件索引

在原生 Windows 环境复核 V5，可按顺序执行 [S2 原始工作簿模式](S2_2025C_Q1/WINDOWS.md) 和 [S3 从源码重测](S3_benchmarks/README.md)。前者输出包含折间 MAE 标准差的 `cv_summary_v5.csv`，后者重编扩展、核对模拟输入并分别列出本机与论文计时。图件的精确重绘环境与性能测试环境不同，见 [S4](S4_figures/README.md)。下文均以正式归档数据为论文数值依据。

| 目录 | 主要内容 | 论文位置 |
|---|---|---|
| [S1　北太天元 C-BEX 工具箱](S1_code/README.md) | Windows x64 上构建和测试 10 类、18 个函数 | 第 5 节、表 4、附录 A |
| [S2　C 题建模](S2_2025C_Q1/README.md) | [模型和结果解读](S2_2025C_Q1/documentation/2025C题第一问_论文案例模块.md)、[北太天元原生运行](S2_2025C_Q1/WINDOWS.md) | 第 6.1 节、表 5–6、图 2 |
| [S3　性能实验](S3_benchmarks/README.md) | [各实现的预热与重复次数](S3_benchmarks/benchmark_protocol.md)、[表 7 对照值](S3_benchmarks/summarized_results/table7_source_data_v2.3.csv) | 第 6.2–6.4 节、表 7、图 3–4 |
| [S4　论文图件](S4_figures/README.md) | 归档源数据、统一绘图脚本与原图 | 图 1–4 |
| [S5　环境记录](S5_environment/reproduction_notes.md) | 原实验环境、依赖版本、重复次数、编译和内存测量说明 | 第 6 节 |
| [S6　函数清单](S6_documentation/function_manifest.tsv) | 复杂度、源文件、[已知限制](S6_documentation/known_limitations.md) | 附录 A |

另见[机器可读索引](SUBMISSION_INDEX.tsv)。仓库不含官方赛题包、赛题 PDF 或原始工作簿。需要从原始附件开始时，请按[官方来源说明](S2_2025C_Q1/official_source/redistribution_note.md)自行获取，并保存在仓库外。公开分析表使用分析序号。案例仅用于说明统计建模方法和样本内关联，不提供临床建议。

## 引用方式（Citation）

**GB/T 7714 格式**
> 王伟楠, 卢朓, 邓明华. 数学建模中的常用统计模型：从模型选择到实现[J]. 数学建模及其应用, 2026, 15(4).

**BibTeX**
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
