# DBSCAN 与 AP 聚类

```matlab
[labels, clusterCount, coreMask] = ...
    dbscan_bex_c(X, epsilon, minPts)

[labels, exemplars, iterations, converged] = ...
    affinity_propagation_bex_c(X, preference, maxIter, damping, convIter)
```

DBSCAN 标签 `0` 表示噪声，邻域计数包含样本自身。当前实现直接扫描精确邻域，时间复杂度约 `O(n^2 d)`，不构造距离矩阵。

AP 使用负平方欧氏距离作为相似度；若省略 `preference`，使用非对角相似度中位数。AP 需要 `O(n^2)` 内存。
