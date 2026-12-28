# 在 Windows 中用北太天元重跑第 6.1 节

以下命令在仓库根目录的 **命令提示符（cmd.exe）** 中运行。需要 Python 3.10 以上（仅用标准库）和带有 `fitlmematrix` 的北太天元。原实验使用北太天元 2025.0.0。R 和 Python 的独立核验入口见 [S2 说明](README.md)。

## 1. 指定北太天元

如果 `baltamaticaCLI.exe` 已在 PATH 中，可直接进入下一步。否则将下行路径换成本机的实际位置。若已设置 `BALTAMATICA_HOME`，程序会在该目录的 `lib` 下查找命令行程序。显式设置的 `BALTAMATICA_CLI` 优先。

```bat
set "BALTAMATICA_CLI=D:\Baltamatica\lib\baltamaticaCLI.exe"
python --version
```

若系统的 `python` 命令不可用，可用 `set "PYTHON_EXE=C:\Python311\python.exe"` 指定本机 Python 解释器。

## 2. 任选一种数据来源

**公开分析表。** 第一行只检查 1,020 条记录、267 个个体、五折分组与目录结构，第二行执行拟合。无需下载原始附件。

```bat
S2_2025C_Q1\scripts\run_phase_A1.cmd --prepare-only
S2_2025C_Q1\scripts\run_phase_A1.cmd
```

**自行下载的原始附件。** 按[组委会来源说明](official_source/redistribution_note.md)获取工作簿，放在仓库外。以下命令先完成清洗、探索性分析和个体内与个体间变量分解，再执行同一组模型。请使用与论文相同的工作簿，第一张表须为男胎检测记录。程序核对抽血记录的顺序、孕周、BMI 和响应值后才套用公开分组。

```bat
S2_2025C_Q1\scripts\run_phase_A.cmd --xlsx "D:\CUMCM2025\附件.xlsx"
```

两条入口均使用系统临时目录为原始 `.m` 脚本重建相对路径。退出时清理临时工作树。请勿公开原始附件、临时数据或含本机信息的日志。

## 3. 读取输出

每次运行新建 `reproduction_output/windows/public-*` 或 `raw-*`，终端会显示具体位置。可在命令后追加 `--output-dir "D:\results"` 更换父目录。原论文归档的 `results/` 保持不变。

| 文件 | 对应结果 |
|---|---|
| `m0_correlations.tsv`（仅原始附件入口） | 抽血记录层面孕周与 Y 染色体浓度的 Pearson 相关系数约为 0.1376 |
| `ols_model_statistics.tsv` | M1 的 R² 约为 0.0465。M2 取 `M2_OLS_interaction`，其他两种带平方项的模型为额外比较 |
| `interaction_sensitivity.tsv` | 补充核验：保留 M2 固定项只加随机截距，交互项 p=0.0380；再加孕周平方项 p=0.1510。两行都不是最终的 WB-M3 或 WB-M4 |
| `ML_REML_comparison.tsv` | 用 ML 比较 WB-M3、WB-M4 的 AIC 与 BIC |
| `ML_REML_fixed_effects.tsv` | 表 6 取 `WB_M4_RS_WB2` 且 `fit_method=REML` 的五行 |
| `group_cv_refined.tsv` | 前四行为按个体分组的五折验证，末行为逐记录随机分折对照 |
| `group_cv_refined_fold_metrics.tsv` | 四种模型各五折的 RMSE 和 MAE。合并误差按记录汇总，折间波动用五折样本标准差 |
| `cv_summary_v5.csv` | 在原生汇总表上按逐折 MAE 补出 `fold_MAE_SD`。前四行为正文第 6.1 节的分组五折，末行为逐记录对照。 |

显示 `BALTAMATICA_CASE_PASS` 表示脚本均返回成功，且关键数值通过核对。相对原归档值的绝对容差为 AIC/BIC 0.05、固定效应及标准误 0.0001、交叉验证逐折和汇总指标 0.0005。若中途退出，查阅输出目录内对应的 `.log`。按个体分组使用公开的 `group_cv_folds.csv`。逐记录随机分折沿用北太天元的 `rng(20250904)` 与 `randperm`，跨软件版本的随机排列可能不同。只有 `--prepare-only` 成功不能证明模型已经跑通。
