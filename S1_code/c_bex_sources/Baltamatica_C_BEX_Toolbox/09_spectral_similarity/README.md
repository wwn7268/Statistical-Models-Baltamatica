# 谱聚类相似度核心

```matlab
[W, degree, L] = spectral_similarity_bex_c(X, sigma, k)
```

权重为：

```text
W(i,j) = exp(-||xi-xj||^2 / (2*sigma^2))
```

`k=0` 构造完全图；`k>0` 构造对称 k 近邻并集图。`L` 是归一化拉普拉斯矩阵：

```text
L = I - D^(-1/2) W D^(-1/2)
```

后续取 `L` 最小特征值对应的特征向量，再调用 `01_centroid_clustering/kmeans_bex_c` 即可完成谱聚类剩余步骤。
