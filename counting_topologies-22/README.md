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
lake exe verify
```

若已经在本目录，可从 `lake build` 开始。`lake env lean Audit.lean` 列出公理依赖。`lake exe verify` 读取随项目提供的表格与证书，成功时末尾应为

```text
P(22) = 71555924581522336649448907874459537213444374743303
T(22) = 74185407413107857526886872764874547923913665447071
PASS-COMPLETE
```

上述步骤已在 Linux 上核验，无需 Mathlib、Python 或 GPU。首次安装工具链可能需要联网。若要核对下载的文件，在本目录执行 `sha256sum -c SHA256SUMS` 即可检查[文件清单](./SHA256SUMS)中的全部哈希值。

## 怎样从轮图表得到拓扑总数

将拓扑上不可区分的点合为一块，块集上的特化关系是偏序。反向取该偏序全部上集的原像，就能恢复原拓扑。因此，记第二类斯特林数为 $S(n,k)$，有

```math
T(n)=\sum_{k=1}^{n} S(n,k)P(k).
```

先按极小元个数将 $P(22)$ 分成 22 层。第 1、2 层由 $P(21)$ 确定，第 7 到 22 层可用至多 15 点的下集数矩做容斥。余下四层转为计算 21 点偏序中大小为 2 至 5 的反链总数。

在反链中指定一对有序不可比点，按其余 19 个点与该点对的关系分成七组。利用六边形的旋转和反射合并同类项后，得到 15,497 个轮图代表。五元反链的计数使用一个六点局部恒等式，使这四层可以共用同一张表。详见[求和公式与推导](./docs/Counting.md)。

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
