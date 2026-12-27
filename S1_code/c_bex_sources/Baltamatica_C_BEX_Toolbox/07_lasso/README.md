# Lasso 坐标下降

```matlab
[beta, intercept, fitted, objective, iterations] = ...
    lasso_cd_bex_c(X, y, lambda, maxIter, tol, standardize)
```

优化目标为：

```text
(1 / (2n)) * ||y - intercept - X beta||^2 + lambda * ||beta||_1
```

模型估计不受惩罚的截距。`standardize` 非零时，以上目标函数中的设计矩阵和系数采用标准化尺度，返回的斜率与截距再转换回原始尺度。表 7 的实验输入由生成脚本预先标准化，调用时设置 `standardize=0`。

当前接口拟合一个 `lambda`。正则化路径和交叉验证可使用 `10_resampling` 的折号重复调用本函数。
