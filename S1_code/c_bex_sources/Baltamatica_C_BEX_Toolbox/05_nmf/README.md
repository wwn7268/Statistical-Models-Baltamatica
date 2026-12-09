# 非负矩阵分解

```matlab
[W, H, reconstructionError, iterations] = ...
    nmf_bex_c(V, rank, maxIter, tol, seed)
```

要求 `V >= 0`，并计算 `V ≈ W*H`。算法采用课件中的 Frobenius/欧氏损失乘法更新，并在每轮归一化 `W` 的列以控制尺度。

乘法更新稳定且直观，但不保证得到全局最优解；不同随机种子可能得到不同局部解。
