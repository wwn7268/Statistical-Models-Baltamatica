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

`X` 的每行是一个样本。类别编号从 1 开始。K-means 使用 K-means++；K-medoids 使用交替分配/簇内 medoid 更新；模糊 C-means 返回 `n×k` 隶属度矩阵。

K-medoids 当前是精确簇内候选搜索，并非完整 PAM swap，因此单次更新约为二次复杂度。
