# 22 点有标号拓扑计数

在固定标号集合 $\lbrace 0,\ldots,21\rbrace$ 上，两个拓扑只要开集族不同就分别计数。记拓扑总数为 $T(22)$，偏序总数为 $P(22)$。本次计算得到

| 计数对象 | 精确计数 |
| --- | ---: |
| 全部拓扑 $T(22)$ | **74185407413107857526886872764874547923913665447071** |
| $T_0$ 拓扑，即偏序 $P(22)$ | 71555924581522336649448907874459537213444374743303 |
| 含有不可区分点的拓扑 | 2629482831585520877437964890415010710469290703768 |

[纯文本结果](./result.txt) · [22 个极小元层](./data/layers.tsv) · [15,497 个轮图计数分项](./data/wheels/W22.tsv) · [核验日志](./verification.log)

## 在仓库根目录运行核验

项目使用 [Lean 4.36.0](./lean-toolchain) 自带的标准库。通过 [Elan](https://github.com/leanprover/elan) 安装工具链后，在 `posets-and-topologies` 根目录执行

```sh
cd counting_topologies-22
lake build
lake env lean Audit.lean
lake env lean ./PivotProof.lean
lake env lean ./TableProof.lean
lake exe verify
```

若已经在本目录，可从 `lake build` 开始。`lake env lean Audit.lean` 列出公理依赖。`lake exe verify` 读取随项目提供的表格与证书，成功时末尾应为

```text
P(22) = 71555924581522336649448907874459537213444374743303
T(22) = 74185407413107857526886872764874547923913665447071
PASS-COMPLETE
```

上述步骤已在 Linux 上核验，无需 Mathlib、Python 或 GPU。首次安装工具链可能需要联网。若要核对下载的文件，在本目录执行 `sha256sum -c SHA256SUMS` 即可检查[文件清单](./SHA256SUMS)中的全部哈希值。

## 生成 W22 和直接计数表

在含有 `lakefile.toml` 的目录运行。下面两条路线分别用于快速重建和从定义抽查。

### 用已保存的统计数据重建

[generate_w22.py](./generator/generate_w22.py) 只用 Python 3.8 以上的标准库。默认写入新目录 `rebuilt/`。如果该目录已存在，请用 `--out` 另选新目录。程序不会覆盖发布数据。

```sh
python3 generator/generate_w22.py
cmp rebuilt/W22.tsv data/wheels/W22.tsv
diff -qr rebuilt/direct data/direct
python3 sum_wheel.py rebuilt/W22.tsv
```

两条比较命令在 Linux 上成功时没有输出。重建全部 15,497 行 W22 和 21 张直接表的 4,458 行只需下列输入。生成程序不读取发布的 `W22.tsv`、`data/direct/`、`solution.in`、目标公式或最终总数。

- [known.tsv](./data/wheels/known.tsv) 收录早期计算已确定的 **15,307 个 19 点代表**。全表另有 190 个代表。[low.tsv](./data/wheels/low.tsv) 提供较小规模的轮图计数。
- [aggregate](./data/aggregate/) 中的 `arm13`、`corner13`、`fourcap`、`core6`、`core7`、`tensum9` 提供六批加权统计。程序还原五个待定的十点计数，生成六张直接表和标记点关系。
- [columns.tsv](./data/certificates/columns.tsv) 和 [matrix.in](./data/certificates/matrix.in) 的表头与前 1,546 条方程给出基础系统。程序用稀疏整数消元求出 773 个变量，逐项代回并与早期已知值核对。部分变量与已知值重合。最后按二面体群轨道展开，补齐 190 个代表。
- [residues](./data/residues/) 中 13 份 `*-mods.in` 和两份 `*-cells.in` 提供五个模数下的余数。程序用中国剩余定理还原另外 15 张直接表。两份分组文件中已有的整数字段仅用于事后核对。

重建时，程序直接从六批统计构造额外方程，连同基础关系共检查 1,787 行。这样可以跳过为求总数而选取的 [82 项公式](./docs/Certificate.md)。这条路线从已保存的中间数据开始，没有重跑生成这些数据的全部 CPU 和 GPU 枚举。

### 从七个组大小直接计数

[count_wheel.cpp](./generator/count_wheel.cpp) 是独立的 C++17 参考实现。它按 [删点双射](./PivotProof.lean) 递归枚举严格偏序，按连通分量相乘，合并可自由交换的点，并缓存相同的子问题。默认只读取标准输入的七列组大小，不读轮图表、矩阵或预存计数。每行依次为中心大小和六个外圈组大小，输出追加第八列精确计数。需要 GNU C++ 和 GMP 开发库。

```sh
g++ -std=c++17 -O3 generator/count_wheel.cpp -lgmpxx -lgmp -o count_wheel
echo '0 0 4 5 0 5 5' | ./count_wheel
```

应输出

```text
0 0 4 5 0 5 5 570708607256668729856
```

以下命令生成全部 15,497 个规范输入，并抽取一个输入做复算。生成输入仅枚举非负七元组及其旋转、反射，不读取任何计数文件。

```sh
python3 generator/generate_w22.py --keys > shapes.in
grep -x '0 0 4 5 0 5 5' shapes.in | ./count_wheel
```

完整枚举可用 `./count_wheel < shapes.in > W22.raw.tsv`。某些单项耗时很长，建议先选行或拆分任务。可选的 `--cliques data/layers/earlier-minima.in` 仅对没有强制边的完全双向子问题使用已知的 $P(0),\ldots,P(19)$。

在关闭 `--cliques` 的情况下，参考程序复算了总大小 0 至 10 的全部 1,963 个代表，以及 261 个总大小为 19 的代表。后者分别取中心大小为 0、1、2，要求去掉空组后外圈每个连通分量的总大小依次不超过 11、9、7。这是按计算难度选择的子集。尚未用参考程序从头跑完整张 W22，也未形式化证明该 C++ 实现的正确性。

## 怎样从轮图表得到拓扑总数

将拓扑上不可区分的点合为一块，块集上的特化关系是偏序。反向取该偏序全部上集的原像，就能恢复原拓扑。因此，记第二类斯特林数为 $S(n,k)$，有

```math
T(n)=\sum_{k=1}^{n} S(n,k)P(k).
```

先按极小元个数将 $P(22)$ 分成 22 层。第 1、2 层由 $P(21)$ 确定，第 7 到 22 层可用至多 15 点的下集数矩做容斥。余下四层转为计算 21 点偏序中大小为 2 至 5 的反链总数。

在反链中指定一对有序不可比点，按其余 19 个点与该点对的关系分成七组。利用六边形的旋转和反射合并同类项后，得到 15,497 个轮图代表。五元反链的计数使用一个六点局部恒等式，使这四层可以共用同一张表。详见[求和公式与推导](./docs/Counting.md)。

## 如何在方程组还有 4 个自由度时求出总数

只求 $T(22)$ 时，可以先找出哪些方程相加能消掉所有未知量。1,546 条基础关系在 773 个变量上留下 86 个自由度。加入六批统计量后，仍有 4 个自由方向，但沿每个方向改变解，$720T(22)$ 的变化都为零。因此只需把 161 个候选统计量中的 82 个代入一条加权公式，就能得到总数。

[消元方法与复算代码](./docs/Certificate.md) 给出了选列、短行优先、反向推算权重的过程和一个真实的五坐标例子。固定列顺序后，先处理短行让基础消元中遍历的主元行非零系数总数从 6,538,068 降至 86,876。这个数字衡量消元工作量，不能直接换算成运行时间。

## 证明与数值核验

| 文件 | 内容 |
| --- | --- |
| [Result.lean](./T22/Result.lean) | `T22.layer_sum` 和 `T22.stirling_sum` 分别证明所列分层值的和及所列偏序数的斯特林变换 |
| [CheckFlags.lean](./T22/CheckFlags.lean) | 穷举 40 个四点和 357 个五点自然标号偏序，核对局部权重恒等式 |
| [Matrix.lean](./T22/Matrix.lean) 与 [Certificate.lean](./T22/Certificate.lean) | 检查 1,546 条基础关系及 82 项公式，逐列核对整数线性组合 |
| [Link.lean](./T22/Link.lean) | 将 773 个变量、161 项候选统计和 21 份直接计数表与轮图值对应 |
| [TenSum.lean](./T22/TenSum.lean) | 检查五个待恢复的计数和确定它们的五阶行列式 |
| [Layers.lean](./T22/Layers.lean) | 对照 20 点和 21 点，重算 22 个极小元层与拓扑总数 |
| [Twins.lean](./T22/Twins.lean) | 反演分层数据，检验无孪生点偏序数的整除性 |
| [T22.lean](./T22.lean) 与 [Audit.lean](./Audit.lean) | 汇总检查步骤，列出各项定理的公理依赖 |

[线性证书说明](./docs/Certificate.md) · [群作用与整除性证明](./docs/Orbits.md)

[核验日志](./verification.log) 中，`T22.layer_sum` 和 `T22.stirling_sum` 均无公理依赖。两个局部穷举使用 `native_decide`，依赖原生计算的可信性。Lean 对给定表格和算术证书做了检查，尚未将原始枚举、所有组合推导和底层计算程序的正确性全部形式化。完整计数仍欢迎外部独立复算。

## 在编译时核验整表

[TableProof.lean](./TableProof.lean) 用 `include_str` 把数据嵌入 Lean 定义，重新执行纯函数检查，并用 `native_decide` 证明三个关于给定数据的命题。修改数据后应重新执行上面的命令。直接运行 `lake exe verify` 只会执行运行时检查。

| 定理 | 核验范围 |
| --- | --- |
| `T22.Embedded.direct_agreement` | 逐行检查 21 张直接表中的 4,458 行与轮图表的键和值。共 3,974 个不同键，其中 3,367 行属于 W22，去重后覆盖 2,969 个 W22 代表 |
| `T22.Embedded.wheel_sums` | 检查 W22 全部 15,497 个代表的规范性、互斥性、轨道覆盖和正整数范围，重算 22 层并核对 $P(22)$ 和 $T(22)$ |
| `T22.Embedded.arithmetic_certificates` | 检查 13 批直接表余数、两批分组数据、1,944 条标记关系、汇总表、线性证书和低阶对照 |

三个定理依赖 Lean 原生求值。直接表与 W22 中的 2,969 个对应值共用部分计算来源。其余 12,528 个 W22 代表没有在这 21 张直接表里逐项出现。整表求和与表间一致性都不能单独证明原始图计数正确。

[PivotProof.lean](./PivotProof.lean) 给出了与数表无关的删点双射。把一个顶点指定为枢轴，记录其严格前驱集和严格后继集。删除枢轴后，前驱集必须向下封闭，后继集必须向上封闭，且每个前驱都必须小于每个后继。满足这些条件的较小偏序可以唯一地还原。定理 `T22.Pivot.wheel_deletion` 将这个双射应用于轮图允许的关系，公理依赖为 `propext` 和 `Quot.sound`。目前尚缺从每个表项到相应递推实例的完整计数证书。

## 低阶输入核对

[核对记录](./prior-check.log) 列出了 $0$ 至 $21$ 点的偏序数和拓扑数。两张 OEIS 数表 [A001035](https://oeis.org/A001035/b001035.txt) 和 [A000798](https://oeis.org/A000798/b000798.txt) 在核对时列到 19 点。20 点使用 [Ayala 的数据](https://github.com/Rafael-Ayala/posets-and-topologies-20/tree/c1742d2be171e75180d85e25e3e0acbad0a9fbae)核对 471,634 个余数分片，并由下集数直方图重建 384 个矩。21 点对照 [LimLi0930 的结果](https://github.com/LimLi0930/posets-and-topologies-21/blob/c63d5524fa11747b159c3024415f9ebb3d6d209e/result.txt)和 [jellyfish-p 的复算表](https://gist.github.com/jellyfish-p/1438bd342ba14bfd55fbb32802a75cee/2da0741adf8d5366038c6bb4b62f97c441a68fa7)。11,845 项全表复算沿用原有删点算法，不同算法的转移矩阵检查覆盖其中 1,276 项。上述来源核对单独进行，常规 Lean 构建无需下载这些外部资料。

## 可选的 Python 对照

在本目录使用 Python 3.8 或更高版本运行

```sh
python3 sum_wheel.py
python3 negative_test.py
```

[sum_wheel.py](./sum_wheel.py) 从空偏序开始，仅读取轮图表与下集矩，逐阶计算到 22 点。输出可与 [all-sums.txt](./data/all-sums.txt) 对照。该路径与 Lean 路径共用部分输入。第二条命令在 `lake build` 后运行，分别改动四份临时副本中的一个整数，检查核验器能否拒绝错误数据。两条命令均不修改项目中的原始表。

## 参考与署名

分层与轮图方法参考 [LimLi0930 的 21 点计算](https://github.com/LimLi0930/posets-and-topologies-21/blob/c63d5524fa11747b159c3024415f9ebb3d6d209e/wheel.md)。低阶数据见[该项目的数据来源](https://github.com/LimLi0930/posets-and-topologies-21/blob/c63d5524fa11747b159c3024415f9ebb3d6d209e/SOURCES.md)和 Rafael Ayala 的 [19 点](https://arxiv.org/abs/2606.31526)、[20 点](https://arxiv.org/abs/2612.07927)研究。

主要作者为 [Yinghe Wang](https://github.com/YhWang2012)。OpenAI 语言模型参与了组合推导、计算程序与 Lean 核验代码的编写和检查。
