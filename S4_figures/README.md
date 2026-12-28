# S4　复现论文图 1 至图 4

[exported_figures](exported_figures/) 保存 V5 采用的图件。每幅图有矢量 PDF、SVG 和 600 dpi PNG。若只需查看论文原图，可直接打开此目录。

## 从归档数据重绘

**印刷版环境与性能实验环境分开。** V5 的四张 PNG 自带 Matplotlib 3.11.0 标记。使用 Windows、Python 3.13.3、Matplotlib 3.11.0、NumPy 2.4.4、pandas 3.0.3、Pillow 12.2.0、SimSun 与 Times New Roman 已重绘出与归档逐字节一致的四张 PNG。对应依赖见 [requirements-print.txt](requirements-print.txt)。在 Python 3.11 的性能环境中使用 Matplotlib 3.10.9 同样可运行，但字体度量和裁边略有不同。请勿为此改动性能环境。

在仓库根目录运行以下命令。建议使用 Python 3.11。已安装项目依赖时，直接执行第二行即可。

```bash
python -m pip install "matplotlib>=3.8" "pandas>=2.0"
python S4_figures/plotting_scripts/generate_revised_figures.py
```

脚本从 [source_data](source_data/) 读取数据，在仓库根目录下的 `reproduction_output/figures/` 写入 12 个文件。再次运行会更新该输出目录中的同名文件。脚本不需要北太天元或 R。

中文优先使用宋体（SimSun），也支持 Songti SC、思源宋体、Noto Sans CJK SC、微软雅黑等。若系统缺少中文字体，可安装相应字体，或将本机字体文件传给 `--font`。若想保留多次重绘结果，可为每次运行指定不同的 `--output-dir`。以下示例需将字体路径替换为实际文件路径。

```bash
python S4_figures/plotting_scripts/generate_revised_figures.py --font "/path/to/NotoSansCJKsc-Regular.otf" --output-dir "reproduction_output/figures-test"
```

字体和 Matplotlib 版本会影响排版及文件大小。新生成的 SVG 将文字转换为矢量轮廓，便于在没有中文字体的机器上查看。

## 图中数值如何得到

| 图号 | 数据与计算 | 核对要点 |
|---|---|---|
| 图 1 | 绘图代码直接定义流程图 | 从研究目标到四种实现方式 |
| 图 2 | 使用 267 个个体间观测点、1 020 个个体内观测点及归档曲线和置信带。脚本读取 WB-M4 固定效应表，检查预测曲线，并计算斜率标注 | 个体间斜率 −0.407，个体内在自身平均孕周处的斜率 +0.363 |
| 图 3 | 按实现和样本量汇总 K-means 逐次计时 | 12 万个样本下，脚本循环平均耗时约为纯 C-BEX 的 14.4 倍 |
| 图 4 | 按实现和样本量汇总距离相关逐次计时 | 2 500 个样本下，纯 C-BEX 平均耗时约为 Python dcor 的 4.5 倍 |

图 2 的阴影是固定效应的逐点 95% 正态近似置信带，不是个体预测区间。设 V 为表 6 固定效应协方差矩阵，带宽为 `1.96 * sqrt(L V L')`。面板 a 的对比向量是 `[1,0,0,W_between,0]`；面板 b 按 1,020 条观测居中，用 `[0,w-mean(w),w²-mean(w²),0,0]`，其中 w 为个体内孕周偏差。重绘脚本会核验曲线和上下界。表 6 的系数区间另用残差自由度 1,015 的 t 分布。

图 3、图 4 展示算术均值与样本标准差。重绘使用原实验记录，不重新拟合模型或测量本机耗时。若要重算统计模型或运行基准实验，参见 [S2 案例](../S2_2025C_Q1/) 和 [S3 实验方案](../S3_benchmarks/benchmark_protocol.md)。本机新生成的结果不会自动替换绘图数据。

`plotting_scripts/` 中另外三个分图脚本保留早期绘图方法，输出至 `reproduction_output/legacy_figures/`。复现 V5 请使用上述统一入口。
