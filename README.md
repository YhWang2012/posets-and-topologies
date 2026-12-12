# 有限拓扑计数 T(n)

研究固定标号集合 $\{0,\ldots,n-1\}$ 上的拓扑数量。每个主题是一个可独立构建的 Lean 项目。

## [二分图完美匹配计数的归约证明](./reduction_bipartite-perfect-matching/)

对每个 $n\times n$ 的 0-1 矩阵 $R$，只保留两端邻域之间的交叉边全部存在的边，得到矩阵 $M_R$。对所有输入矩阵的完美匹配数求和，有

$$
\sum_R \operatorname{per}(M_R) = n!\,T(n).
$$

[主定理 TN.topology_count](./reduction_bipartite-perfect-matching/Reduction.lean) 适用于所有自然数，包含空集。公式中有 $2^{n^2}$ 个求和项，单张图的完美匹配算法只能计算其中一项。

```sh
cd reduction_bipartite-perfect-matching
lake build
lake env lean Audit.lean
```

作者为 [Yinghe Wang](https://github.com/Wyh-OIer)。
