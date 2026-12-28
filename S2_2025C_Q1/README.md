# S2　2025 年全国大学生数学建模竞赛 C 题第一问

本节复现论文第 6.1 节的表 5、表 6 和图 2。可直接使用仓库中的去标识化分析表，也可从自行下载的原始附件开始。所有命令均从仓库根目录运行。

## 用公开表重拟合

```bash
python -m pip install -r requirements.txt
python S2_2025C_Q1/reproduce.py
```

程序使用 267 名孕妇的 1,020 次抽血记录，以 NumPy 和 SciPy 独立重估模型。北太天元的原始结果保存在 [results](results/) 中，程序将其用于数值核验。看到 `S2 PASS` 表示拟合、逐折及汇总检查均通过。新结果写入 `reproduction_output/case/`。

| 输出文件 | 怎样与论文核对 |
|---|---|
| `case_summary.tsv` | Pearson 相关系数 0.1376，M1 的 R² 为 0.0465，WB-M4 的 ICC 为 0.799，个体间与个体内系数之差为 −0.770 |
| `model_comparison.tsv` | 表 5 的 AIC 与 BIC 使用 ML，边际及条件 R² 使用 REML。WB-M4 的两个 R² 约为 0.196 和 0.852 |
| `table6_refit.tsv` | 表 6 五项固定效应、标准误、95% 置信区间和双侧 p 值，残差自由度为 1,015 |
| `group_cv_folds_refit.tsv` | 4 个模型各 5 折的独立拟合与验证误差 |
| `group_cv_refit.tsv` | 按全部折外预测汇总 RMSE、MAE，并计算五折指标的样本标准差 |
| `record_cv_from_archive.tsv` | 由已保存的逐记录随机分折指标重算重叠率 98.92% 和 RMSE 1.954。重新随机分折需用下文的北太天元入口 |

[案例解读](documentation/2025C题第一问_论文案例模块.md)列出模型、变量和关键结果。[表 5 的文字汇总](results/table_case_model_progression_v1.1.tsv)中，M2 是在 M1 基础上只增加孕周与 BMI 的交互项。WB-M3 使用随机截距，WB-M4 还加入个体内孕周的随机斜率，二者固定部分都包括个体内孕周的平方项。

## 用本次北太天元结果计算表 5 的 R²

表 5 的混合模型 R² 不是 ML 候选筛选表里的两列。Python 以北太天元的 REML 参数和公开设计表计算固定预测的样本方差与各记录随机效应方差的平均值，另以 R/nlme 重拟合核对。以下 PowerShell 示例将 `--native-results` 换成 [Windows 运行](WINDOWS.md)打印的本次目录。省略此参数时使用归档参数。

```powershell
$env:V5_CHECK_DIR = "reproduction_output\native-r2"
python S2_2025C_Q1/scripts/case_R2/compute_mixed_model_R2.py --native-results "reproduction_output\windows\raw-xxxxxxxx"
```

已有同一份数据的独立 R 检验表时，可附加 `--r-check 路径/mixed_model_R2_r_crosscheck.tsv` 复用。汇总见 `mixed_model_R2_comparison.tsv`。目录中的逐行计算文件仅供本地核对。

## 数据处理与分组

- [抽血层级数据](deidentified_data/analysis_draw_level_deidentified.tsv)中的 `patient_id` 是分析序号，`draw_id` 标记抽血，`Week` 以周为单位，`Y` 以百分数表示。5.2% 在模型中取 5.2，误差以百分点计。[数据字典](deidentified_data/data_dictionary.tsv)描述原始列和清洗变量，公开表仅保留建模需要的衍生字段。
- [五折分配](deidentified_data/group_cv_folds.csv)中 `woman_id` 与 `patient_id` 一一对应。训练集决定总体中心化参数。验证时用同一个体的完整已知孕周日程计算个体均值，仅用固定效应预测。若只知道第一次检测的孕周，应另看 M2 的单点预测情形。
- 各模型共用同一分折。按 M1、M2、WB-M3、WB-M4 顺序，合并 RMSE 约为 3.297、3.292、3.002、3.011。对比标注中的 ± 值时请用折间样本标准差。不要直接平均五个 RMSE 代替合并误差。
- 主要绝对容差为表 6 的系数、标准误和区间端点 0.00002，分组误差汇总 0.00005，ML 信息准则 0.001。数值越界时程序以非零状态退出。

## 自备附件、北太天元和独立核验

按[官方来源](official_source/redistribution_note.md)获取附件，保存在仓库外。读取原始 XLSX 需要 openpyxl。将下面的本机路径换成实际路径。

```bash
python -m pip install -r requirements-full.txt
python S2_2025C_Q1/reproduce.py --xlsx "/path/to/附件.xlsx"
```

第一张表含 1,082 条检测记录。按孕妇和抽血次数合并得到 1,021 组，对同次技术重复取中位数，去掉孕周不一致的一组，留下 1,020 次抽血。程序先逐项核对分析序号、孕周、BMI 和 Y，再使用本地清洗结果拟合。公开[清洗日志](deidentified_data/cleaning_log.tsv)按原因和处理方式汇总，无逐条原始编号。

- [Windows 原生流程](WINDOWS.md)提供公开表和自备原始附件两条入口。重新生成逐记录对照时沿用北太天元的随机数实现。
- 安装扩展依赖后，可单独执行下列对应命令。R 侧需要 Rscript 和 nlme。最后一行调用 R 重新拟合，再用北太天元的 REML 方差分量复算 R²，比较两套估计。输出在 `reproduction_output/crosschecks/`。

```bash
python S2_2025C_Q1/scripts/Python/crosscheck_wb_mixedlm.py
Rscript --vanilla S2_2025C_Q1/scripts/R/crosscheck_wb_lme.R
Rscript --vanilla S2_2025C_Q1/scripts/R/fit_heteroscedasticity.R
python S2_2025C_Q1/scripts/case_R2/compute_mixed_model_R2.py
```

旧版 Python 和 R 入口已转向上述流程或 [S4 绘图入口](../S4_figures/README.md)。若需追溯早期探索模型和内部目录结构，可查看[旧脚本归档](https://github.com/wwn7268/Statistical-Models-Baltamatica/tree/8fc43bdb39402bb7e04ba2972d111d1ac0368935/S2_2025C_Q1/scripts)。历史报告仅供追溯。结果描述竞赛数据中的统计关联，不用于临床决策。
