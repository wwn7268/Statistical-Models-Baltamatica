# 北太天元纯 C-BEX 统计建模工具箱

本目录把课件中的十类计算任务实现为纯 C BEX。`.m` 文件只负责传入小型测试数据、调用 BEX 和检查结果，不包含模型算法。

## 当前状态

- 北太天元：2025，64 位 Windows
- SDK：北太天元 2025（手册封面标注 API v3.9，并包含 V4.1 新增条目）
- 编译器：MSVC 2022，C11，`/O2`
- BEX 函数：18 个
- 自动测试：10 组全部通过

每个函数都同时提供：

1. `.c`：算法核心；
2. `.bexw64`：已经编译的北太天元扩展；
3. `build.cmd`：该目录的重新编译入口；
4. `smoke_test.m`：只调用和验证 BEX 的最小测试。

## 一键使用

重新编译全部模块：

```bat
cd /d "<PROJECT_ROOT>\Baltamatica_C_BEX_Toolbox"
build_all.cmd
```

运行全部北太天元测试：

```bat
test_all.cmd
```

单独使用时，在北太天元中进入对应目录，然后像普通函数一样调用：

```matlab
cd('<PROJECT_ROOT>\Baltamatica_C_BEX_Toolbox\07_lasso')
[beta, intercept] = lasso_cd_bex_c(X, y, 0.05);
```

## 目录与函数

| 目录 | C-BEX 函数 | 主要任务 |
|---|---|---|
| `01_centroid_clustering` | `kmeans_bex_c`、`kmedoids_bex_c`、`fuzzy_cmeans_bex_c` | 中心型聚类 |
| `02_density_message_clustering` | `dbscan_bex_c`、`affinity_propagation_bex_c` | 密度聚类和 AP 消息迭代 |
| `03_gmm_em` | `gmm_em_bex_c` | 对角协方差 GMM-EM |
| `04_correlation` | `pearson_corr_bex_c`、`distance_correlation_bex_c`、`kendall_tau_bex_c` | 三类相关系数 |
| `05_nmf` | `nmf_bex_c` | 非负矩阵分解 |
| `06_knn` | `knn_predict_bex_c` | 精确 KNN 分类 |
| `07_lasso` | `lasso_cd_bex_c` | Lasso 坐标下降 |
| `08_isomap_graph` | `isomap_graph_bex_c` | k 近邻图与全源最短路 |
| `09_spectral_similarity` | `spectral_similarity_bex_c` | 相似度矩阵和归一化拉普拉斯矩阵 |
| `10_resampling` | 4 个重采样函数 | K 折、Bootstrap、置换检验 |

## 重要边界

- 这些实现面向教学、算法验证和二次开发，不冒充 R/Python 成熟包的全部功能。
- GMM 当前采用对角协方差，因此适合特征条件独立或高维样本较少的场景。
- DBSCAN、KNN 和 Kendall 使用精确暴力搜索，结果直接，但超大数据应进一步加入 kd-tree、网格索引或归并计数。
- AP、距离相关、ISOMAP 图和谱相似度可能需要二次方内存或时间。
- NMF 使用欧氏损失的乘法更新；Lasso 使用单个 `lambda` 的高斯线性模型坐标下降。
- ISOMAP 模块完成最耗循环的图构造与最短路；低维嵌入可继续对返回的测地距离矩阵做经典 MDS。
- 谱聚类模块完成相似度和拉普拉斯矩阵；特征分解和最后的 K-means 可交给北太天元优化矩阵函数及本工具箱 K-means。

## 源码入口

所有新模块共享 `common/bex_utils.h`，其中只有参数校验、行距离、随机数和软阈值等基础设施。每个 `.c` 文件都保留标准入口：

```c
BEX_EXPORT void bexFunction(
    int nlhs,
    bxArray* plhs[],
    int nrhs,
    const bxArray* prhs[])
```

这意味着模型计算发生在 C 中，北太天元只负责传入 `bxArray` 和接收结果。
