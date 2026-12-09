# ISOMAP 图核心

```matlab
[geodesic, neighbors, adjacency] = ...
    isomap_graph_bex_c(X, k)
```

函数完成：

1. 每个样本的精确 k 近邻搜索；
2. 使用并集规则构造无向加权图；
3. 对所有源点运行 Dijkstra，得到测地距离矩阵。

不可达点的距离为 `Inf`。当前使用稠密邻接矩阵和线性选点 Dijkstra，适合教学和中等样本；返回 `geodesic` 后可在北太天元中继续执行经典 MDS。
