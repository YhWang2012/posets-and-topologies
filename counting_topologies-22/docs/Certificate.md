# 线性系统与目标恒等式

[基础矩阵](../data/certificates/matrix.in) 有 1,546 条仿射关系、773 个变量和一个单独的目标行。每个变量对应 [columns.tsv](../data/certificates/columns.tsv) 的一行，表示一种固定分组的轮图计数。变量从 0 开始编号，第 773 列为常数项。每行先写非零项个数，再按列号递增列出列号与系数。文件后半段是主元行及目标余项。

[Matrix.lean](../T22/Matrix.lean) 对给定的有理数消元结果通分，用整数核对各行余项为零，并在模 $1000000007$ 下独立核对主元列。因此基础矩阵在有理数域上的秩是 687。单独加入目标行后，秩为 688，基础系统本身还不能唯一确定总数。

## 82 项如何确定总数

记基础关系为 $r_i=0$，目标为 $f=720T(22)$，另有 161 个统计量 $y_j$。[Certificate.lean](../T22/Certificate.lean) 对 [target-plan.in](../data/certificates/target-plan.in) 中给出的系数，逐列检查下列恒等式，包含最后的常数列。

```math
D f=C+\sum_i h_i r_i+\sum_j a_j y_j.
```

其中 $D=1826767176585$，$C$ 等于该文件第一行最后一个整数。687 个 $h_i$ 和 82 个 $a_j$ 非零，所以

```math
T(22)=\frac{C+\sum_j a_j y_j}{720D}.
```

[统计量清单](../data/certificates/target-plan.tsv) 逐行给出来源、标签和带符号权重。下表只统计权重非零的行。

| 批次 | 使用项数 | 核验模块 |
| --- | ---: | --- |
| `corner13` | 16 | [Corner13.lean](../T22/Corner13.lean) |
| `arm13` | 8 | [Arm13.lean](../T22/Arm13.lean) |
| `fourcap` | 20 | [FourCap.lean](../T22/FourCap.lean) |
| `core7` | 17 | [Core7.lean](../T22/Core7.lean) |
| `core6` | 18 | [Core6.lean](../T22/Core6.lean) |
| `ten19` | 3 | [TenSum.lean](../T22/TenSum.lean) |

直接统计量按七个组大小 $c,z_0,\ldots,z_5$ 索引。带 `mark` 的行给出 $l,r$，对 `core7` 取 $m=11,t=7$，对 `core6` 取 $m=12,t=6$。对应的计数为

```math
\sum_{i=0}^2\sum_{j=0}^t\binom 2i\binom tj
W(m-1-l-r;i,2-i,l,j,t-j,r).
```

[Link.lean](../T22/Link.lean) 用组大小将全部 773 个坐标、161 项统计量和 21 份直接计数表与轮图值逐项对应。[solution.in](../data/certificates/solution.in) 的四行依次给出 $T(22),P(22)$、从 0 到 21 点的偏序数、解向量和常数坐标、161 项统计量的值。核验器把解代回每条关系，并比较目标行和 82 项公式的求值。

## 数据核对

- [aggregate](../data/aggregate/) 中按规模分段的文件使用 `@m` 作段首。`core6` 包括 6 至 10 点的对照和 12 点的正式数据。每段有独立的计数、权重与整除性检查。
- 对十点核心，[TenSum.lean](../T22/TenSum.lean) 利用四条度数约束和一条不交上集约束，核对五个待恢复值，并计算五阶行列式以检查唯一性。8 个新标签用作对照，9 个新标签用于正式计算。
- [Marks.lean](../T22/Marks.lean)、[Direct.lean](../T22/Direct.lean) 和 [Profiles.lean](../T22/Profiles.lean) 核对标记点、分组重数和五个互素模数下的余数。原始 GPU 内核和分片枚举不参与此步骤。
- [Layers.lean](../T22/Layers.lean) 对 20 点和 21 点做对照，再用 19 点轮图表重算 22 个极小元层。各分层求和见[数学推导](Counting.md)。

以上检查从给定的矩阵、下集矩、轮图值和加权统计出发。方程的组合来源、每个分项的原始枚举及 GPU 内核的正确性仍需独立核查。
