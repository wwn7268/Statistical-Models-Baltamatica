# 相关系数

```matlab
r = pearson_corr_bex_c(x, y)

[dcor, dcov2, dvarx2, dvary2] = ...
    distance_correlation_bex_c(x, y)

[tau, concordant, discordant, tiesX, tiesY, tiesBoth] = ...
    kendall_tau_bex_c(x, y)
```

距离相关采用论文中的有偏样本定义，使用两遍成对距离算法，时间 `O(n^2)`、额外空间 `O(n)`。Kendall 返回处理并列值的 tau-b，当前精确成对计数为 `O(n^2)`。
