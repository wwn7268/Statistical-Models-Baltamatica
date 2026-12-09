# 重采样

```matlab
folds = kfold_indices_bex_c(n, k, seed, shuffle)
bootstrapIndices = bootstrap_indices_bex_c(n, B, seed)
permutationIndices = permutation_indices_bex_c(n, B, seed)

[observed, pValue, bootstrapR, permutationR] = ...
    pearson_resampling_bex_c(x, y, Bboot, Bperm, seed)
```

前三个函数产生 1 基索引，可用于任意模型。K 折分配保证各折样本量之差不超过 1。

第四个函数展示如何把完整重复计算放进 C：它直接完成 Pearson 相关的 Bootstrap 分布和双侧置换检验，并采用 `(extreme+1)/(B+1)` 修正。
