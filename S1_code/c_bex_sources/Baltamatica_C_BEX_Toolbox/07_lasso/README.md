# Lasso 坐标下降

```matlab
[beta, intercept, fitted, objective, iterations] = ...
    lasso_cd_bex_c(X, y, lambda, maxIter, tol, standardize)
```

优化目标为：

```text
(1 / (2n)) * ||y - X beta||^2 + lambda * ||beta||_1
```

模型始终估计不受惩罚的截距；`standardize` 非零时先对自变量中心化并按总体标准差缩放，返回值再恢复到原始尺度。

当前接口拟合一个 `lambda`。正则化路径和交叉验证可使用 `10_resampling` 的折号重复调用本函数。
