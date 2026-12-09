# KNN 分类

```matlab
[predicted, scores, classes] = ...
    knn_predict_bex_c(Xtrain, ytrain, Xtest, k, weighted)
```

`weighted=0` 使用等权投票，非零值使用反距离权重。类别标签可以是任意有限数值，`scores` 每行之和为 1。

当前实现进行精确线性近邻搜索，适合验证和中等数据；大规模数据可在此 C 入口中继续加入 kd-tree。
