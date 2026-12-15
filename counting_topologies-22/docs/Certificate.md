# 线性系统与目标恒等式

[基础矩阵](../data/certificates/matrix.in) 有 1,546 条仿射关系、773 个变量和一个单独的目标行。每个变量对应 [columns.tsv](../data/certificates/columns.tsv) 的一行，表示一种固定分组的轮图计数。变量从 0 开始编号，第 773 列为常数项。每行先写非零项个数，再按列号递增列出列号与系数。文件后半段是主元行及目标余项。

[Matrix.lean](../T22/Matrix.lean) 对给定的有理数消元结果通分，用整数核对各行余项为零，并在模 $1000000007$ 下独立核对主元列。因此基础矩阵在有理数域上的秩是 687。单独加入目标行后，秩为 688，基础系统本身还不能唯一确定总数。

## 为什么还剩 4 个自由度就能求出总数

设 $x$ 是 773 个轮图计数组成的列向量。我们要算的是一个数 $f(x)=720T(22)$。例如，若只知道 $u+v=9$，就已经能算出 $3u+3v=27$，即使 $u$ 和 $v$ 各自的值还没有确定。这里把同一个思路用在 773 个变量上。

将基础关系和选定的统计量写成 $Ax=b$ 和 $Bx=s$，目标写成 $f(x)=q^\top x+f_0$。假设方程组在有理数域上有解。两个解的差 $d$ 满足 $Ad=Bd=0$。所有解给出同一目标值，当且仅当每个这样的 $d$ 都满足 $q^\top d=0$。等价地，目标系数向量在这些行张成的空间里。于是可以解下面的转置方程，直接找出各行的权重。

```math
A^\top u+B^\top v=q
\quad\Longrightarrow\quad
f(x)=f_0+u^\top b+v^\top s.
```

这个判据只用各行的变量系数。选出权重后再处理常数列。这样，在尚未取得统计量的数值时，就可以先确定哪些统计量足以求出总数。

## 怎样找出 82 项公式

1. **让估计难算的轮图优先成为主元。** 对一个分组 $k=(c,z_0,\ldots,z_5)$，按下式从高到低排各列。同分时先取 $c$ 较大的列，再按 $k$ 的字典序升序排列。令 $z_6=z_0$。这个分数是选择列顺序的经验指标。它让消元优先尝试用其他列表示高分列，没有给出枚举时间的上界。

```math
24c+\sum_{i=0}^{5} z_i^2+\sum_{i=0}^{5} z_i z_{i+1}.
```

2. **短行优先。** 对 1,546 条基础关系按原始非零项数稳定升序排列，计入非零常数项。消元时暂时取出常数列，只存非零系数。用已有主元行消去当前行最左边的非零项，直到行为空或找到新主元。新主元归一为 1，运算使用精确有理数。短行优先的目的是让较少的非零项传入后面的行。
3. **按批次补行。** 按 [统计量清单](../data/certificates/target-plan.tsv) 中的顺序加入 161 条候选行，复用已有主元。只有能提高秩的行才进入基。每一批加入后都可以把目标行对当前的基做消元。目标的变量部分消为零，就能由已选统计量确定总数。
4. **只反推一个目标的权重。** 对每个新主元，额外记录原行编号、归一化前的主元值和消元用过的倍数。先把目标表示为主元行的组合，再倒着读记录。若主元行 $H_j=(R_i-\sum_k t_k H_k)/p$ 在目标中的权重为 $w$，便给原行 $R_i$ 分配 $w/p$，并将各旧主元行的权重减去 $wt_k/p$。这样只需回代一次，无需为每个主元维护一整行原始方程的组合系数。

### 换行的效果

在相同的列顺序和有理数算法下，只改变基础方程的输入顺序。每用一条主元行消去一个系数，计一次消元，并累计这次遍历的主元行非零系数个数。不计后续的候选行和目标回代。

| 基础方程行序 | 消元次数 | 遍历的主元行非零系数总数 | 秩 |
| --- | ---: | ---: | ---: |
| `matrix.in` 原顺序 | 49,041 | 6,538,068 | 687 |
| 短行优先 | 9,706 | 86,876 | 687 |

两种顺序的系数遍历量相差约 75 倍。这项对照只度量本次基础消元的内层循环工作量。大整数位数、主元查找以及轮图枚举等开销都没有计入，不能据此推算总运行时间的加速倍数。这里用的是开始前的一次排序，消元中没有反复搜索最短行。

## 82 项如何确定总数

记基础关系为 $r_i=0$，目标为 $f=720T(22)$，另有 161 个统计量 $y_j$。[Certificate.lean](../T22/Certificate.lean) 对 [target-plan.in](../data/certificates/target-plan.in) 中给出的系数，逐列检查下列恒等式，包含最后的常数列。

```math
D f=C+\sum_i h_i r_i+\sum_j a_j y_j.
```

取所有有理数权重的分母的最小公倍数 $D=1826767176585$，通分得到整数权重 $h_i,a_j$。用 $Df$ 的常数项减去两组加权行的常数项，就得到 $C$，即该文件第一行最后一个整数。687 个 $h_i$ 和 82 个 $a_j$ 非零，所以

```math
T(22)=\frac{C+\sum_j a_j y_j}{720D}.
```

[统计量清单](../data/certificates/target-plan.tsv) 逐行给出来源、标签和带符号权重。以下的秩和自由度只针对变量列。表中最后一列表示已知该批及此前各批统计量的数值时，是否能唯一确定目标。

| 批次与核验模块 | 候选数 | 非零权重数 | 累计秩 | 剩余自由度 | 目标确定 |
| --- | ---: | ---: | ---: | ---: | --- |
| [基础关系](../T22/Matrix.lean) | — | — | 687 | 86 | 否 |
| [corner13](../T22/Corner13.lean) | 23 | 16 | 703 | 70 | 否 |
| [arm13](../T22/Arm13.lean) | 9 | 8 | 711 | 62 | 否 |
| [fourcap](../T22/FourCap.lean) | 20 | 20 | 731 | 42 | 否 |
| [core7](../T22/Core7.lean) | 51 | 17 | 748 | 25 | 否 |
| [core6](../T22/Core6.lean) | 55 | 18 | 766 | 7 | 否 |
| [ten19](../T22/TenSum.lean) | 3 | 3 | 769 | 4 | 是 |

这次每批非零权重数恰好等于该批的秩增量。总共 82 个统计量足以确定目标。其余 79 项在这份恒等式中的权重为零，部分统计量可以在同一次枚举中取得。这里没有证明 82 是所有选法中的最小项数，也没有把零权重项数换算成省下的枚举次数。

### 一个实际的自由方向

按照 [列编号](../data/certificates/columns.tsv) 从 0 开始计数，消元后可取第 324、325、336、387 列为自由坐标。以第 336 列为例，只对下列五个坐标加上相应的变化量，其他坐标保持不变。

| 列号 | 262 | 264 | 301 | 326 | 336 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 变化量 | 30 | 60 | −40 | −63 | 112 |

把这个向量代入 1,546 条基础关系、161 条候选统计量和目标行的变量部分，点积全部为零。另外三个自由方向也都使目标变化量为零。这个例子说明给定线性约束留有余地，并不意味着改动后的数值也能由真实轮图计数产生。

[核验日志](../verification.log) 中的 81 是只用基础关系化简目标后，在所选自由坐标中带非零系数的项数。候选统计量可以是多个坐标的加权和，所以 81 与最终使用的 82 统计的是不同对象。

### 重建 W22 全表时的整数消元

重建全表需要确定每个坐标。[generate_w22.py](../generator/generate_w22.py) 从六批原始汇总数据直接构造补充约束，与基础关系合计 1,787 行，秩达到 773。这一步不读 82 项公式。

程序先按行长排序。若当前行 $R$ 和主元行 $P$ 在待消列上的系数分别是 $a,b$，取 $g=\gcd(a,b)$，更新

```math
R\gets (b/g)R-(a/g)P.
```

每步只遍历两行出现过的列，删去零项，再将包括常数项的整行除以系数的最大公因数，控制中间整数的大小。回代时逐项检查整除性，最后代回全部 1,787 条方程。这与前面只求目标权重的有理数消元用途不同。

## 统计量与轮图的对应

直接统计量按七个组大小 $c,z_0,\ldots,z_5$ 索引。带 `mark` 的行给出 $l,r$，对 `core7` 取 $m=11,t=7$，对 `core6` 取 $m=12,t=6$。对应的计数为

```math
\sum_{i=0}^2\sum_{j=0}^t\binom 2i\binom tj
W(m-1-l-r;i,2-i,l,j,t-j,r).
```

[Link.lean](../T22/Link.lean) 用组大小将全部 773 个坐标、161 项统计量和 21 份直接计数表与轮图值逐项对应。[solution.in](../data/certificates/solution.in) 的四行依次给出 $T(22),P(22)$、从 0 到 21 点的偏序数、解向量和常数坐标、161 项统计量的值。核验器把解代回每条关系，并比较目标行和 82 项公式的求值。

## 复算选行和权重

展开下方代码，另存为 `replay_plan.py`，在项目目录运行 `python3 replay_plan.py`。只需 Python 3.8 或更高版本的标准库。代码从基础行、目标行和候选行重算权重，不使用预存的消元结果或 `solution.in`。发布的权重只用于最后的比对。它还检查四个自由方向，并在文件原顺序下重做基础消元作为对照。

<details>
<summary>展开 Python 复算代码</summary>

```python
"""Replay the target calculation and compare two orders of the base rows."""
from collections import Counter
from fractions import Fraction as Q
from itertools import groupby
from math import gcd
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run Python without -O to enable the checks")
data = Path("data/certificates")


def read_row(line):
    v = list(map(int, line.split()))
    a = dict(zip(v[1::2], v[2::2]))
    assert len(v) == 2*v[0] + 1 and len(a) == v[0]
    assert all(0 <= j <= n and x for j, x in a.items())
    return a


with (data / "matrix.in").open() as f:
    n, m, rank = map(int, next(f).split())
    rows = [read_row(next(f)) for _ in range(m)]
    target = read_row(next(f))
with (data / "target-plan.in").open() as f:
    n1, m1, p, D0, C0 = map(int, next(f).split())
    assert (n1, m1) == (n, m)
    rows.extend(read_row(next(f)) for _ in range(p))
    expected = list(map(int, next(f).split()))
    assert len(expected) == m+p and not f.read().strip()
labels = (data / "target-plan.tsv").read_text().splitlines()
assert [int(s.split()[-1]) for s in labels] == expected[m:]


def column_key(k):
    c, *z = k
    score = 24*c + sum(x*x for x in z) + sum(z[i]*z[(i+1) % 6] for i in range(6))
    return -score, -c, k


columns = [tuple(map(int, s.split())) for s in (data / "columns.tsv").read_text().splitlines()]
assert len(columns) == n and columns == sorted(columns, key=column_key)


def replay(order, control=False):
    basis, trace = {}, []
    steps = visits = 0

    def reduce_row(row):
        v = {i: Q(x) for i, x in row.items() if i < n}
        used = []
        while v and min(v) in basis:
            j = min(v)
            c = v[j]
            used.append((j, c))
            for k, x in basis[j].items():
                y = v.get(k, 0) - c*x
                if y:
                    v[k] = y
                else:
                    v.pop(k, None)
        return v, used

    def insert(i):
        nonlocal steps, visits
        v, used = reduce_row(rows[i])
        steps += len(used)
        visits += sum(len(basis[j]) for j, _ in used)
        if v:
            j = min(v)
            c = v[j]
            basis[j] = {k: x/c for k, x in v.items()}
            trace.append((j, i, c, used))

    for i in order:
        insert(i)
    assert len(basis) == rank and reduce_row(target)[0]
    base_counts = (steps, visits)
    print("Base steps, coefficient visits:", *base_counts)
    if control:
        return base_counts

    for tag, group in groupby(range(m, m+p), lambda i: labels[i-m].split()[0]):
        batch = list(group)
        before = len(basis)
        for i in batch:
            insert(i)
        fixed = not reduce_row(target)[0]
        print(tag, len(batch), len(basis)-before, len(basis), n-len(basis), fixed)
        assert fixed == (tag == "ten19")

    # Express the target in the original rows, following the trace backwards.
    residual, used = reduce_row(target)
    assert not residual
    w = Counter(dict(used))
    coef = [Q(0)] * len(rows)
    for j, i, c, earlier in reversed(trace):
        coef[i] = w.pop(j, 0) / c
        for k, x in earlier:
            w[k] -= coef[i]*x
    assert not w
    D = 1
    for x in coef:
        D *= x.denominator // gcd(D, x.denominator)
    weights = [int(D*x) for x in coef]
    total = Counter()
    for row, a in zip(rows, weights):
        for k, x in row.items():
            total[k] += a*x
    C = D*target.get(n, 0) - total[n]
    assert all(total[j] == D*target.get(j, 0) for j in range(n))
    assert (D, C, weights) == (D0, C0, expected)
    assert sum(map(bool, weights[m:])) == 82
    print("PASS", len(weights), "multipliers, D, C and", n+1, "identity columns")

    # Set each free coordinate to one in turn and solve the homogeneous system.
    free = sorted(set(range(n)) - set(basis))
    assert free == [324, 325, 336, 387]
    for k in free:
        d = [Q(int(j == k)) for j in range(n)] + [Q(0)]
        for j in sorted(basis, reverse=True):
            d[j] = -sum(x*d[t] for t, x in basis[j].items() if j != t)
        for row in rows + [target]:
            assert sum(x*d[t] for t, x in row.items()) == 0
        if k == 336:
            assert {i: 112*x for i, x in enumerate(d) if x} == {
                262: 30, 264: 60, 301: -40, 326: -63, 336: 112}
        print("PASS free column", k, "nonzeros", sum(map(bool, d)), "target change 0")
    return base_counts


print("Short rows first")
short = replay(sorted(range(m), key=lambda i: len(rows[i])))
print("File order")
original = replay(range(m), control=True)
assert short == (9706, 86876) and original == (49041, 6538068)
print("PASS both orders. Ratio of coefficient visits %.2f" % (original[1]/short[1]))
```

</details>

## 数据核对

- [aggregate](../data/aggregate/) 中按规模分段的文件使用 `@m` 作段首。`core6` 包括 6 至 10 点的对照和 12 点的正式数据。每段有独立的计数、权重与整除性检查。
- 对十点核心，[TenSum.lean](../T22/TenSum.lean) 利用四条度数约束和一条不交上集约束，核对五个待恢复值，并计算五阶行列式以检查唯一性。8 个新标签用作对照，9 个新标签用于正式计算。
- [Marks.lean](../T22/Marks.lean)、[Direct.lean](../T22/Direct.lean) 和 [Profiles.lean](../T22/Profiles.lean) 核对标记点、分组重数和五个互素模数下的余数。原始 GPU 内核和分片枚举不参与此步骤。
- [Layers.lean](../T22/Layers.lean) 对 20 点和 21 点做对照，再用 19 点轮图表重算 22 个极小元层。各分层求和见[数学推导](Counting.md)。

以上检查从给定的矩阵、下集矩、轮图值和加权统计出发。方程的组合来源、每个分项的原始枚举及 GPU 内核的正确性仍需独立核查。
