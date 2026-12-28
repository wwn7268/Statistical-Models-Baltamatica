# S3　重建表 7 与重跑数值实验

以下命令从仓库根目录运行。归档计时来自论文实验主机。新机器的运行时间、峰值内存和加速比会随硬件和软件环境变化。

## 从逐次记录重建表 7

[V5 正式数值摘要](summarized_results/key_results_v5.json)给出 12 行计时、七种距离相关实现与一致性指标。这里 R K-means（120,000 行）均值为 0.829 s，R energy（2,500 对）为 0.332 s；早期 v2.0 文件分别是 0.969 s 和 0.497 s。摘要只收录正式批次，不含本机新测时间。

使用 Python 3.11、NumPy 和 pandas。此步骤可在 Windows、macOS 或 Linux 上离线运行，无需北太天元。

```bash
python S3_benchmarks/reproduce.py
```

程序读取 [raw_results](raw_results/) 中的 2,309 次正式计时，按实现和规模计算均值与样本标准差，逐项比较[分任务汇总表](summarized_results/)和[表 7 对照值](summarized_results/table7_source_data_v2.3.csv)。同时用 12 万个样本和六套标签重算簇内平方和，检查各划分能否通过标签重排完全重合，并核对其他任务的归档数值。任一检验失败时，进程以非零状态退出。

输出默认位于 `reproduction_output/benchmarks/`。可用 `--output-dir 路径` 指定 S3 目录之外的其他结果目录。

- `table7_recomputed.csv` 保存 12 行计时及重复次数。按论文精度核验，K-means 保留 4 位小数，其余任务保留 6 位。文件保留未舍入的统计值。
- `archive_checks.json` 保存各项数值核验结果，包括距离相关的两种误差口径和 DBSCAN 的内存测量范围。

## 在本机重跑 Python 和 R 实验

可以单独选用其中一个命令，或将两个选项放在同一次调用中。

```bash
python S3_benchmarks/reproduce.py --python
python S3_benchmarks/reproduce.py --r
```

- `--python` 需要 scikit-learn、SciPy、threadpoolctl、psutil、dcor 0.7 和兼容的 Numba。运行四个任务。K-means 和距离相关读取固定输入，Lasso 和 DBSCAN 用种子 20260726 生成输入，并和已归档的 C-BEX 系数或标签比较。此命令不执行 Windows 二进制文件。
- `--r` 需要命令行能找到 `Rscript`，并安装 R 包 `energy` 及其依赖。运行 K-means 和距离相关。论文环境为 R 4.5.1 和 energy 1.7-12，详见 [S5](../S5_environment/)。

程序在临时目录中运行各驱动，完成数值核验后将新计时和结果分别保存到输出目录下的 `python/`、`r/`。再次运行会更新同名输出，保留多次测量请指定不同的输出目录。部分函数含 JIT 编译或多次循环，运行需要几分钟。

## 在 Windows 上从源码完整重测

需要 VS 2022 C++ Build Tools、北太天元 2025.0.0、已配置的 `BALTAMATICA_HOME`、Python 扩展依赖和装有 energy 的 Rscript。请使用新的简短路径，避免编译器路径过长。以下命令在仓库根目录执行，第二行只用于再次检查同一批输出，无须重新计时。

```powershell
python S3_benchmarks/windows_benchmarks.py --output-dir C:\work\v5-bench
python S3_benchmarks/windows_benchmarks.py --output-dir C:\work\v5-bench --summarize-only
```

程序从源码副本构建 18 个 C 模块及 C++ K-means，要求 10 组冒烟测试均通过。用 [北太天元脚本](scripts/rebuild_kmeans.m) 的种子 20260725 重新生成 12 万行输入，核对落盘精度下的数值；在该输入上使用 scikit-learn 的 K-means++（种子 2026 至 2030），核对 5 组初始中心。距离相关数据以 Python 标准库 `random.Random(20260725)` 生成 1,250 组共享响应的正负样本对，打乱后核对全部 2,500 行。通过后各实现使用相同的固定 CSV。Lasso 和 DBSCAN 仍由原脚本生成。

逐项计时与内存日志写入工作目录。核验覆盖各规模的重复编号、聚类分区与 SSE、距离相关、Lasso 和 DBSCAN。新结果不回填归档。请查看 `local_checks.json`、`table7_local_vs_archive.csv` 和两个 `*_local_summary.csv`。分区与论文标签对齐比较；Lasso 和 DBSCAN 比较的是本次生成的两端结果。

## 仅重测北太天元及配套实验

需要 Windows x64、北太天元 2025.0.0、对应 SDK 及本机可用的 BEX 文件。以下 PowerShell 示例在独立副本内执行，先设置 `BALTAMATICA_HOME` 环境变量，指向包含 `lib\baltamaticaCLI.exe` 的安装目录。Lasso 和 DBSCAN 的比较脚本还要求上述 Python 环境与 Matplotlib。

```powershell
$cli = Join-Path $env:BALTAMATICA_HOME "lib\baltamaticaCLI.exe"
if (!(Test-Path $cli)) { throw "Check BALTAMATICA_HOME" }
$work = Join-Path (Get-Location) ("reproduction_output\baltamatica_" + (Get-Date -Format "yyyyMMdd_HHmmss"))
New-Item -ItemType Directory -Path $work -ErrorAction Stop | Out-Null
Copy-Item "S3_benchmarks\scripts\*" -Destination $work -Recurse
$env:OMP_NUM_THREADS = $env:OPENBLAS_NUM_THREADS = $env:MKL_NUM_THREADS = "1"
$env:NUMEXPR_NUM_THREADS = $env:VECLIB_MAXIMUM_THREADS = "1"
Push-Location $work
try {
    & $cli -nodesktop -m benchmark_kmeans_multiscale.m
    if ($LASTEXITCODE) { throw "K-means failed" }
    & $cli -nodesktop -m benchmark_distance_correlation_multiscale.m
    if ($LASTEXITCODE) { throw "Distance correlation failed" }
    .\run_all_revision_benchmarks.ps1 -Python python
} finally {
    Pop-Location
}
```

前两个命令生成北太天元各规模的 K-means 与距离相关原始计时，最后一个脚本只负责 Lasso 和 DBSCAN。四个 C-BEX 模块的源文件和编译说明在 [S1](../S1_code/)。若重编，请把对应模块放入上述工作副本，再开始计时。

C++ K-means 的原开发脚本显式传入 `/EHsc`，仓库早期构建说明曾列出 `/O2 /EHsc`。在单独的工作副本内执行 `build_kmeans_cpp_bex.cmd` 会按原开发命令重编。若在另一副本执行 `build_kmeans_cpp_bex.cmd /O2`，则可单独测试显式优化。两种方式都需要 Visual Studio C++ Build Tools，建议保留完整编译日志。仅凭旧脚本不能确定归档二进制实际采用的全部编译选项，也不能将历史用时差异归因于单个选项。

## 核对实验设置

[实验协议](benchmark_protocol.md)列出各实现的预热方式、实际重复次数、误差基准和测量范围。表 7 使用正式的 R v2.1 结果，重建入口读取合并的逐次计时表。早期 `key_results_v2.0_non_r.json` 保留作预检记录，内含旧 R 计时和非正文的 Iris 任务，例如其 R K-means 结果为 0.969 s，正式值为 0.829 s。核对 V5 请用 [正式表 7](summarized_results/table7_source_data_v2.3.csv) 和重建生成的 `archive_checks.json`，不要混用不同批次的计时。
