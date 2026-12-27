# 中心型聚类

## 函数

```matlab
[idx, centers, sse, iterations] = ...
    kmeans_bex_c(X, k, maxIter, replicates, seed, initialCenters)

[idx, medoids, medoidIndices, cost, iterations] = ...
    kmedoids_bex_c(X, k, maxIter, seed)

[centers, U, objective, iterations] = ...
    fuzzy_cmeans_bex_c(X, k, m, maxIter, tol, seed)
```

`X` 的每行是一个样本。类别编号从 1 开始。K-means 可显式传入由 k 行初始中心组成的矩阵，此时 replicates 必须为 1。省略初始中心时采用 K-means++ 初始化。K-medoids 交替进行样本分配和簇内 medoid 更新。模糊 C-means 返回 `n×k` 隶属度矩阵。

K-medoids 当前是精确簇内候选搜索，并非完整 PAM swap，因此单次更新约为二次复杂度。
