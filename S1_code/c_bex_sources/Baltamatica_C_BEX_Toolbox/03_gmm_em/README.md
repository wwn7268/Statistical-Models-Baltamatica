# GMM-EM

```matlab
[labels, means, weights, variances, logLik, iterations] = ...
    gmm_em_bex_c(X, k, maxIter, tol, seed, varianceFloor)
```

这是对角协方差高斯混合模型。E 步采用 log-sum-exp，M 步估计混合权重、均值和逐特征方差；`varianceFloor` 防止方差塌缩。

输出 `means`、`variances` 均为 `k×d`。完整协方差 GMM 需要额外的 Cholesky 分解和 `k×d×d` 存储，不在当前接口中。
