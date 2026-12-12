# 从有限拓扑到二分图完美匹配计数

设 $T(n)$ 为固定标号点集 `Fin n` 上所有拓扑的个数。让 $R$ 遍历左右两侧各有 $n$ 个标号点的所有二分图，用 $R(i,j)$ 表示左点 $i$ 和右点 $j$ 相邻。保留满足下式的边。

```math
R(i,j) \land \bigl(\forall a,b,\quad (R(a,j) \land R(i,b)) \Rightarrow R(a,b)\bigr)
```

判断时所有邻接关系均取自原图。记筛选后的邻接矩阵为 $M_R$。为配合 Mathlib 对永久积的下标约定，代码中左点对应列，右点对应行。

```math
n! \cdot T(n) = \sum_{R \in \lbrace 0,1\rbrace^{n \times n}} \operatorname{per}(M_R)
```

## 为什么要除以阶乘

1. 有限拓扑给出预序。若每个包含 $j$ 的开集都包含 $i$，定义 $i\preceq j$。点 $j$ 的全部开邻域之交是开集，且正是 $j$ 的主下集。所有下集都是这些主下集的并，因而可恢复原拓扑。
2. 取图 $R$ 和一个保留边上的完美匹配 $\sigma$，令 $P(i,j)=R(i,\sigma(j))$。匹配保证自反性。对匹配边 $(j,\sigma(j))$ 使用筛选条件，即得传递性。
3. 给定预序 $P$ 和任意置换 $\sigma$，令 $R(i,j)=P(i,\sigma^{-1}(j))$。预序的自反性和传递性保证匹配 $\sigma$ 的每条边都能保留。两种操作互逆，所以每个拓扑贡献恰好 $n!$ 对图与指定匹配。同一张图可以贡献多次。
4. 0-1 矩阵的永久积按置换逐项求和，每项恰好是指定匹配存在的指示函数。

## 证明与核验

| 文件 | 内容 |
| --- | --- |
| [Basic.lean](Basic.lean) | 二元关系、预序 |
| [Topology.lean](Topology.lean) | `topEquivPre` 将 Mathlib 的拓扑空间结构与预序一一对应 |
| [Matching.lean](Matching.lean) | `markedEquiv` 给出带匹配的图与置换、预序的双射 |
| [Reduction.lean](Reduction.lean) | `permanent_eq_card`、`permanent_sum` 和 `topology_count` |
| [Audit.lean](Audit.lean) | 输出主定理及六项声明的公理依赖 |

项目使用 Lean 4.36.0，Mathlib 版本由 [`lake-manifest.json`](./lake-manifest.json) 固定。在本目录运行

```sh
lake build
lake env lean Audit.lean
python3 example.py
```

最后一条命令运行 [`example.py`](./example.py)，用 Python 3.10+ 独立枚举预序与完美匹配，供核对小例子。Lean 证明不依赖这些数字。

| $n$ | 候选图数 | 有合格匹配的图数 | 永久积之和 | $T(n)$ |
|---:|---:|---:|---:|---:|
| 0 | 1 | 1 | 1 | 1 |
| 1 | 2 | 1 | 1 | 1 |
| 2 | 16 | 7 | 8 | 4 |
| 3 | 512 | 142 | 174 | 29 |
| 4 | 65536 | 6727 | 8520 | 355 |

## 计算量

对一张图，可按左侧顺序，用右侧已使用的点集作状态，以 $O(n2^n)$ 次算术运算求永久积。直接枚举公式中的 $2^{n^2}$ 个矩阵仍需平方指数级的时间。证明给出的是计数恒等式，尚未解决怎样高效地合并这些求和项。

还有一个简单的限制。把固定点集分为尽量等大的两层，只允许从第一层到第二层自由加入严格关系，再补自反关系，就有 $2^{\lfloor n^2/4\rfloor}$ 个不同预序。每侧 $O(n)$ 个点的单张简单二分图至多有 $2^{O(n\log n)}$ 个完美匹配。因此其未加权匹配数无法对所有 $n$ 直接等于 $T(n)$。这个观察没有排除加权方法或其他快速算法。
