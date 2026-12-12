# 有限拓扑计数 T(n)

$T(n)$ 表示固定标号集合 $\lbrace 0,\ldots,n-1\rbrace$ 上的拓扑数量。每个主题是一个可独立构建的 Lean 项目。

## [二分图完美匹配计数的归约证明](./reduction_bipartite-perfect-matching/)

把每个 $n\times n$ 的 0-1 矩阵 $R$ 看作二分图。若一条边两端的邻域之间存在所有交叉边，就保留这条边。记筛选后的邻接矩阵为 $M_R$，它的永久积 $\mathrm{per}(M_R)$ 等于筛选后的图的完美匹配数。对所有输入矩阵求和，得到

```math
\sum_{R \in \lbrace 0,1\rbrace^{n \times n}} \mathrm{per}(M_R) = n! \cdot T(n)
```

主定理 [`TN.topology_count`](./reduction_bipartite-perfect-matching/Reduction.lean) 对所有自然数 $n$ 成立，包括 $n=0$。公式中有 $2^{n^2}$ 个求和项，单张图的完美匹配算法只能计算其中一项。

## 在仓库根目录运行核验

```sh
cd reduction_bipartite-perfect-matching
lake build
lake env lean Audit.lean
```

作者为 [Yinghe Wang](https://github.com/YhWang2012)，在 GPT-6.3 Astra 的协作下完成。
