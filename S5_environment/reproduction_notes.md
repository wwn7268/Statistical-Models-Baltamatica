# 原实验环境和新电脑的运行条件

## 选择环境

- 基础检查建议 Python 3.11 或 3.12，只需 [requirements.txt](../requirements.txt)。安装后无需网络。它覆盖 C 题的重新拟合与分组验证、归档图表数据和工具箱文件检查、表 7 统计量重建。
- 扩展检查请在新环境安装 [requirements-full.txt](../requirements-full.txt)。其中指定了 Python 直接依赖的版本，含读工作簿所需的 openpyxl 和绘图所需的 Matplotlib。macOS 使用 NumPy 2.4.6 和 Numba 0.65.1，避免在 Apple 芯片上使用旧版 NumPy 时可能出现的矩阵运算警告。Windows 原实验版本单独保留在 [Python_environment.txt](Python_environment.txt)。
- R 扩展需要在命令行找到 Rscript，并安装 nlme、energy。原实验使用 R 4.5.1，正式性能记录所用的 energy 1.7-12、Rcpp 1.1.2 与 gsl 2.1-9 在该环境编译。见 [R 会话](R_sessionInfo.txt)和 [energy 记录](energy_package_info.txt)。若在 Linux 从源码安装 gsl 包，需先准备系统 GSL 开发库。交叉核验中使用 nlme 3.1-168。可用以下命令确认本地版本。

```bash
Rscript --vanilla -e "print(R.version.string); print(packageVersion('nlme')); print(packageVersion('energy'))"
```

## 计时与可比性

[原主机](Windows_environment.txt)采用 Windows 11 x64。运行时使用[北太天元 2025.0.0 和 SDK API 3.9](Baltamatica_environment.txt)，构建选项见[编译环境](compiler_environment.txt)。[工具箱说明](../S1_code/README.md)列出了安装目录、指定编译器和测试任务的方法。

统一入口在子进程中将 OMP、OpenBLAS、MKL、VECLIB、NUMEXPR 和 NUMBA 的线程上限设为 1。原计时排除了读写、绘图、编译与首次加载。复测请同时保留处理器、操作系统、运行时版本、BLAS 实现、完整编译输出和逐次结果。比较均值和样本标准差时使用相同的数据、初值、预热与停止规则。

## 阅读第 6 节时需要区分的记录

1. 表 7 的 12 行覆盖 5–150 次。图 4 全部规模的距离相关最少为 3 次，最多为 500 次。比如 2,500 个样本时，C-BEX 用 100 次，Python dcor 用 150 次。逐项计数见[实验协议](../S3_benchmarks/benchmark_protocol.md)。
2. 原 C++ K-means 开发命令显式传入 `/EHsc`，而本机复编时北太天元调用的 `cl.exe` 命令已含 `/O2`。复编的 C++ 模块和 18 个 C 模块与归档版本的机器码段一致，但不能据此反推历史命令行。计时比较无法分离编译选项与实现差异的影响。
3. 以 Python dcor 为参照时，距离相关的全方法最大绝对差为 4.11 × 10⁻¹⁴，单看 C-BEX 为 3.55 × 10⁻¹⁵。DBSCAN 增量峰值 RSS 以 2 ms 为目标采样间隔，BEX 端统计启动器及其子进程，Python 端统计当前进程。两个值都包含运行时开销。

本机复测以数值等价为验收条件。重建表 7 时始终使用论文归档计时，具体方法见 [S3](../S3_benchmarks/README.md)。

2026-12-28 复测使用 Windows 11（系统版本 10.0.26300）、Core Ultra 9 275HX 和 63.43 GiB 内存。原实验系统版本见 Windows_environment.txt。Windows 计算环境用 Python 3.11.15、Numba 0.65.1，成图用独立的 [S4 依赖](../S4_figures/requirements-print.txt)。原计时使用的 Numba 版本未记录。本次运行的 energy 1.7-12 提示该包在 R 4.5.3 下构建，R 4.5.1 实际运行成功。
