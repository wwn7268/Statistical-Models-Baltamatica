# 北太天元 C-BEX 统计建模工具箱

本目录包含 10 组共 18 个 C 函数。[S1 使用说明](../../README.md)说明如何在 Windows x64 上检查环境、建立工作副本，以及如何重编源码或使用预编译模块。归档的二进制文件单独存放于 [windows_x64_binaries](../../windows_x64_binaries/)。

## 运行入口

- [build_all.cmd](build_all.cmd) 在各子目录调用分组编译脚本。共享的 [build_bex.cmd](build_bex.cmd) 读取环境变量 `BALTAMATICA_HOME` 并设置 MSVC x64 环境。
- [test_all.cmd](test_all.cmd) 在各子目录运行 `smoke_test.m`。运行前应已在同一任务目录中生成或放入对应的 `.bexw64` 文件。
- 交互使用时，在北太天元中进入已准备好的任务目录。例如进入工作副本的 `07_lasso` 后，可运行下列小样本示例。

```matlab
X = [-2 0; -1 1; 0 -1; 1 1; 2 -1; 3 0];
y = 3 * X(:, 1) + [0.1; -0.1; 0; 0.1; -0.1; 0];
[beta, intercept] = lasso_cd_bex_c(X, y, 0.05);
```

## 目录与函数

| 目录 | C-BEX 函数 | 主要任务 |
|---|---|---|
| [01_centroid_clustering](01_centroid_clustering/README.md) | `kmeans_bex_c`、`kmedoids_bex_c`、`fuzzy_cmeans_bex_c` | 中心型聚类 |
| [02_density_message_clustering](02_density_message_clustering/README.md) | `dbscan_bex_c`、`affinity_propagation_bex_c` | 密度聚类和 AP 消息迭代 |
| [03_gmm_em](03_gmm_em/README.md) | `gmm_em_bex_c` | 对角协方差 GMM-EM |
| [04_correlation](04_correlation/README.md) | `pearson_corr_bex_c`、`distance_correlation_bex_c`、`kendall_tau_bex_c` | 三类相关系数 |
| [05_nmf](05_nmf/README.md) | `nmf_bex_c` | 非负矩阵分解 |
| [06_knn](06_knn/README.md) | `knn_predict_bex_c` | 精确 KNN 分类 |
| [07_lasso](07_lasso/README.md) | `lasso_cd_bex_c` | Lasso 坐标下降 |
| [08_isomap_graph](08_isomap_graph/README.md) | `isomap_graph_bex_c` | k 近邻图与全源最短路 |
| [09_spectral_similarity](09_spectral_similarity/README.md) | `spectral_similarity_bex_c` | 相似度矩阵和归一化拉普拉斯矩阵 |
| [10_resampling](10_resampling/README.md) | `kfold_indices_bex_c`、`bootstrap_indices_bex_c`、`permutation_indices_bex_c`、`pearson_resampling_bex_c` | K 折、Bootstrap、置换检验 |

## 重要边界

- 这些实现面向教学、算法验证和二次开发。各算法的适用范围见[函数清单](../../../S6_documentation/function_manifest.tsv)。
- GMM 当前采用对角协方差，因此适合特征条件独立或高维样本较少的场景。
- DBSCAN、KNN 和 Kendall 使用精确暴力搜索，结果直接，但超大数据应进一步加入 kd-tree、网格索引或归并计数。
- AP、ISOMAP 图和谱相似度使用稠密矩阵，存储量按样本数的平方增长。距离相关分两遍遍历样本对，计算时间为 O(n²)，额外空间为 O(n)。
- NMF 使用欧氏损失的乘法更新；Lasso 使用单个 `lambda` 的高斯线性模型坐标下降。
- ISOMAP 模块完成最耗循环的图构造与最短路；低维嵌入可继续对返回的测地距离矩阵做经典 MDS。
- 谱聚类模块完成相似度和拉普拉斯矩阵；特征分解和最后的 K-means 可交给北太天元优化矩阵函数及本工具箱 K-means。

## 源码入口

多个模块共享 `common/bex_utils.h`，其中只有参数校验、行距离、随机数和软阈值等基础设施。每个 `.c` 文件都保留标准入口：

```c
BEX_EXPORT void bexFunction(
    int nlhs,
    bxArray* plhs[],
    int nrhs,
    const bxArray* prhs[])
```

这意味着模型计算发生在 C 中，北太天元只负责传入 `bxArray` 和接收结果。
