# T(22) 的枚举计数算法

计算对象是固定标签分组的轮图值 $W(c;z_0,\ldots,z_5)$。七个整数是各组大小，总和至多 19。每个组内允许任意严格偏序，中心可指向所有外组，偶数号外组可指向相邻的两个奇数号外组，外圈下标模 6。计数时要求整体传递。标签已固定在各组中，单个 $W$ 不再乘分配组标签的多项式系数。

从轮图值推导拓扑总数的过程见[计数公式](Counting.md)。若要复核其中的分项，可以按目的选择程序。

| 目的 | 程序 | 输入 |
| --- | --- | --- |
| 从定义复算一个轮图值 | [count_wheel.cpp](../generator/count_wheel.cpp) | 每行七个组大小。默认无需预计算表 |
| 从已保存的中间结果重建 W22 和 21 张直接计数表 | [generate_w22.py](../generator/generate_w22.py) | 完整项目 `data/` 下的已知轮图值、低阶表、加权统计及余数 |
| 研究大规模枚举中如何复用中间结果 | [CPU 源码](../generator/cpu/) 和 [OpenCL 源码](../generator/opencl/) | 各阶段的偏序目录、扩充表和工作文件，详见第 2 节 |

## 1. 逐项递归删点

在 `counting_topologies-22/` 目录下执行以下命令。编译需要支持 C++17 的编译器和 GMP 开发库。

```sh
g++ -std=c++17 -O3 generator/count_wheel.cpp -lgmpxx -lgmp -o count_wheel
printf '1 1 0 0 0 0 0\n' | ./count_wheel
```

输出为 `1 1 0 0 0 0 0 2`。最后一列是计数。这个例子中，中心和第一个外组各有一个点，它们可以不可比，也可以由中心指向外组。

`wheel` 按组号顺序分配连续标签。`Counter::count` 用两张逐行位掩码 $A,B$ 表示允许弧与强制弧，第 $i$ 行第 $j$ 位表示 $i\to j$。根的 $B$ 为空。目标是求满足 $B\subseteq R\subseteq A$ 的严格偏序 $R$ 的个数。

1. 若强制弧超出允许集或两个相反方向同时被强制，贡献为零。若忽略方向后的允许图不连通，递归计算各分量并相乘。缓存复用时比较顶点数和两张完整掩码。
2. 选择未固定的关联弧尽量少的顶点 $v$，枚举它的严格前驱集 $D$ 和严格后继集 $U$。二者必须不交，包含强制邻居，且各自只能取允许的邻居。其余点与 $v$ 不可比。
3. 对剩余顶点 $i,j$，更新两张掩码，再删除 $v$ 的行列，按原相对次序压紧标签。

```math
\begin{aligned}
 A'_{ij}&=A_{ij}\land(j\in D\Rightarrow i\in D)\land(i\in U\Rightarrow j\in U),\\
 B'_{ij}&=B_{ij}\lor(i\in D\land j\in U).
\end{aligned}
```

前两条蕴涵保证 $D$ 向下封闭、$U$ 向上封闭。强制 $D\times U$ 保证经过 $v$ 的传递性。给定子偏序后，插回 $v$ 的关联弧由 $D,U$ 唯一确定。

`twins` 将自由邻居按可互换性分组。交换组内任意两点必须同时保持 $A,B$。一个大小为 $b$ 的组中选 $d$ 个前驱和 $u$ 个后继，只需递归一次，重数为 $\binom bd\binom{b-d}u$。各组重数相乘，各分支带权相加。计数使用 GMP 整数。

## 2. 批量枚举固定核心的扩充

### 预计算数据

批量程序按阶段读写工作目录中的文件。仓库保留了重建计数表所需的中间结果，但没有收录原始枚举的全部工作文件。单独下载源码无法直接重跑所有批次。以下是几条主要依赖。

- [atlas_small.cpp](../generator/cpu/atlas_small.cpp) 生成 `atlas1.tsv` 至 `atlas9.tsv`。[cores.cpp](../generator/cpu/cores.cpp) 生成 `atlas10.bin`，[grow11.cpp](../generator/cpu/grow11.cpp) 读取它并生成 `expanded11.bin`。
- [cut10wide.cpp](../generator/cpu/cut10wide.cpp) 读取偏序目录和对应的扩充表。部分分支使用 `K10small.bin` 或 `K11345.bin`。
- [star_rows.py](../generator/cpu/star_rows.py) 导入时会读取 `calc/low.tsv`、`calc/moments.json` 和 `calc/inputs.json`。[arm13.py](../generator/cpu/arm13.py) 核对计数时还读取 `calc/solved.tsv`。这些路径相对于进程的工作目录。

### 扩充数的计算

设 $H$ 是固定的 $m$ 点偏序。给它增加 $t$ 个标签，新增部分形成偏序 $Q$，跨组比较只允许从 $H$ 到 $Q$，方案数记作 $K_H(t)$。对每个 $x\in Q$，选择它在 $H$ 中的前驱集 $I_x$。它必须是下集，若 $x<_Q y$ 则 $I_x\subseteq I_y$。枚举 $Q$ 和这样的赋值即可得到扩充数。只检查覆盖边上的包含关系就足够。

- [cores.cpp](../generator/cpu/cores.cpp)、[grow11.cpp](../generator/cpu/grow11.cpp)、[pair_direct.cpp](../generator/cpu/pair_direct.cpp) 生成偏序目录，合并同构副本。一个无标号类型对应 $m!/|\mathrm{Aut}(H)|$ 个标号，按目录存储的重数累加。把跨组比较取补并反向可交换两组的上下位置。再取整体对偶得到 $K_H(t)=K_{H^\ast}(t)$。
- 对附加部分按覆盖图的连通分量分解。若 $c_j$ 为 $j$ 点连通贡献，固定第一个标签所在分量，有 $K_H(0)=1$ 和 $K_H(t)=\sum_{j=1}^t\binom{t-1}{j-1}c_jK_H(t-j)$。在连通块内部，先固定少数点的下集像，再把剩余点的合法选择合并为乘积或子集求和。见 [twin_compile.py](../generator/cpu/twin_compile.py)、[twin_count.cpp](../generator/cpu/twin_count.cpp)、[pin_program.py](../generator/cpu/pin_program.py)、[pin_count.cpp](../generator/cpu/pin_count.cpp)。
- 把中心与三个偶数外组合成核心。三个偶数外组是两两不交的上集。每个奇数外组能看到的核心是删去对面那个上集所得的下集。给定核心及三个上集后，三个奇数外组独立扩充。将对应的三个扩充数相乘，再按各组大小汇总，除去标记和标签分配的重复次数。

## 3. 十点核心加九个标签

[layers19.py](../generator/cpu/layers19.py) 采用新增标签置于下方的等价方向。取 $H$ 中严格前驱数为 $d$、后继数为 $u$ 的点 $r$，这样的点有 $n_{d,u}(H)$ 个。固定 $i$ 个新增标签为 $r$ 的前驱，对所有这类 $r$ 的扩充求和，记为 $E_{H,d,u,i}$。有

```math
n_{d,u}(H)K_H(9)=\sum_{i=0}^9\binom9i E_{H,d,u,i},\qquad
E_{H,d,u,i}=E_{H^\ast,u,d,9-i}.
```

删去 $r$，记其在 $H$ 内的前驱、后继、不可比点为 $D,U,M$，新增点中的前驱和其余点为 $I,V$。先对下块 $D\cup I$ 与其余点之间的跨边取补反向，再对下块 $V$ 作同样变换。剩余轮图的中心为 $M$，外圈为路径 $U\to V\leftarrow I\to D$。固定 $M\cup U\cup I$ 后，可以复用大小为 $9-d+i$ 的核心的扩充数。

| 计算内容 | 源码 |
| --- | --- |
| 选对偶方向，按极大元的前驱数分层 | [classify10.cpp](../generator/cpu/classify10.cpp) |
| $d\ge4$ 时直接处理 $0\le i\le5$ | [cut10wide.cpp](../generator/cpu/cut10wide.cpp)、[cut10cache7.cpp](../generator/cpu/cut10cache7.cpp)、[long_tree.cpp](../generator/cpu/long_tree.cpp)、[long_index.cpp](../generator/cpu/long_index.cpp) |
| $6\le i\le9$ 转到对偶的 $3,2,1,0$ 层 | [first19.cpp](../generator/cpu/first19.cpp)、[third19.cpp](../generator/cpu/third19.cpp)，复用 [cut9.cpp](../generator/cpu/cut9.cpp) 与 [rank9.cpp](../generator/cpu/rank9.cpp) |
| 十一点核心七点扩充、十二点核心六点扩充 | [stream_cache.cpp](../generator/cpu/stream_cache.cpp)、[stream_six_two.cpp](../generator/cpu/stream_six_two.cpp) |
| 标记上集和分组枚举 | [arm13.cpp](../generator/cpu/arm13.cpp)、[corner13.cpp](../generator/cpu/corner13.cpp)、[four_avx.cpp](../generator/cpu/four_avx.cpp)、[tensum.cpp](../generator/cpu/tensum.cpp) |

[third19.cpp](../generator/cpu/third19.cpp) 在十二点核心上枚举九点下集 $X$，记录其余三点在 $X$ 中的前驱并集 $Y$，按 $X$ 的同构类型和 $Y$ 合并，再做子集求和。还原时分别处理标号重数、选取三点的组合数、轨道大小及内部整数缩放。

## 4. GPU 枚举

[ocl.py](../generator/opencl/ocl.py) 使用 OpenCL 1.2 接口，需要 OpenCL 运行库和可用的 GPU 设备。部分内核由 Python 按覆盖图和所需表达式生成，部分写在 `.cl` 文件中。主机按目录分片送入核心和标记参数，设备端计算每个核心的扩充数或加权贡献，再按批次汇总。不同内核按位宽采用多字整数或多个模数的余数。

| 计算内容 | [OpenCL](../generator/opencl/) 中的入口 |
| --- | --- |
| 生成十二点目录分片与解码 | [grow12.cpp](../generator/opencl/grow12.cpp)、[twelve_code.py](../generator/opencl/twelve_code.py)、[twelve_full.py](../generator/opencl/twelve_full.py)、[twelve_test.py](../generator/opencl/twelve_test.py) 中的 `Run` |
| 下集格上的六点、七点和八点扩充 | [six126.cl](../generator/opencl/six126.cl)、[six126.py](../generator/opencl/six126.py)、[seven_code.py](../generator/opencl/seven_code.py)、[seven.py](../generator/opencl/seven.py)、[eight_code.py](../generator/opencl/eight_code.py)、[eight.py](../generator/opencl/eight.py) |
| 同一张扩充表的两种求和方向 | [trans117.py](../generator/opencl/trans117.py)、[trans810.py](../generator/opencl/trans810.py)、[trans89.py](../generator/opencl/trans89.py) |
| 按指定点的前驱和后继分组 | [marked_gpu.py](../generator/opencl/marked_gpu.py)、[color_code.py](../generator/opencl/color_code.py)、[profile12_code.py](../generator/opencl/profile12_code.py) |
| 以分隔点、公共汇点或指定上集拆分轮图 | [arm34.cl](../generator/opencl/arm34.cl)、[common2.cl](../generator/opencl/common2.cl)、[double3.cl](../generator/opencl/double3.cl)、[path3.cl](../generator/opencl/path3.cl)、[lift13.cl](../generator/opencl/lift13.cl)、[frontier6.cl](../generator/opencl/frontier6.cl) 及同名驱动 |

批量 C++ 使用 GNU C++17、OpenMP、GMP 和 x86 位操作。[stream_cache.cpp](../generator/cpu/stream_cache.cpp) 和 [stream_six_two.cpp](../generator/cpu/stream_six_two.cpp) 的驱动分别使用程序名 `stream_seven` 和 `stream_six`。[rank9.cpp](../generator/cpu/rank9.cpp) 单独生成自然标号目录时定义 `WRITE_NATURAL9`。辅助 Python 模块仅保留这批枚举所需的部分。
