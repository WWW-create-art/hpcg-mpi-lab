# HPCG 3.1 · MPI 五节点练习

这是我在 Codex 辅助下做的一组 HPCG 源码优化实验。我自己也还在学习，很多细节理解得不够透，放出来供大家对照、复现和讨论。

五节点练习中，v58vec 一次长测得到 **146.546 GFLOP/s**。原生计时 1960.37 秒，5550 次迭代，四项检查通过。这个数来自练习环境。自定义实现的正式参赛资格未确认，成绩也会受机器、绑核和软件栈影响。

## 一次迭代，时间花在哪里

HPCG 反复改进方程组 `Ax = b` 的近似解。这里的矩阵很稀疏，每行只有少量非零元素。做一次乘法，CPU 先得查出该用向量的哪些位置，有时还要等相邻进程把数据发来。这版主要尝试**在通信时先算本地部分**，并且**复用刚算出的结果**。

[这次长测的分项记录](results/practice.csv)里，v58vec 每步平均用时 **353.22 毫秒**，其中多重网格约占 **65.7%**。如果只读一个文件，建议先看 [OptimizeProblem.cpp](optimized/OptimizeProblem.cpp#L508-L534)。

| 每步做什么 | 平均用时 | 对应改动 |
| --- | ---: | --- |
| 多重网格（MG）在粗细不同的网格上修正误差 | 232.12 毫秒 | [保留上一次扫描算出的部分乘积](optimized/OptimizeProblem.cpp#L424-L447) |
| 稀疏矩阵乘向量（SpMV）计算 `A × x` | 72.23 毫秒 | [先算本地部分，再补邻居的数据](optimized/OptimizeProblem.cpp#L457-L491) |
| 点积（DDOT）把对应元素相乘后求和 | 32.44 毫秒 | [分成 16 路累加](optimized/ComputeDotProduct.cpp#L30-L53) |
| 向量更新（WAXPBY）把两个向量按权重相加 | 16.34 毫秒 | [给原地更新单独分块](optimized/ComputeWAXPBY.cpp#L27-L54) |

表里是同一次运行的耗时，不能用来推算每一项改动各自提速多少。MG 内部也会做矩阵乘法，这部分时间计入 MG。

## 先在本机跑通

需要 C++11 编译器、MPI 的 mpicxx 和 mpirun、GNU Make、Bash、Python 3。请在有计算权限的环境运行。学校登录节点上不要跑算例。Windows 建议使用 WSL 或 Linux，源码按 LF 换行。

```bash
git clone https://github.com/WWW-create-art/hpcg-mpi-lab.git
cd hpcg-mpi-lab
make -j2
make check
```

`make check` 分别启动参考版和优化版，两个 MPI 进程，每进程 32³，结果分别保存在 `runs` 下的新目录。两份报告都应显示 `4/4 PASSED`。它只检查小规模算例是否正常。MPI 编译和运行要用同一套环境。更换编译器或架构参数时用 `make -B` 强制重新编译。

## 对照参考版，四个文件具体改了什么

[upstream](upstream) 保留 HPCG 3.1 的参考源码，[optimized](optimized) 放这次替换的四个文件。两边共用[共轭梯度迭代主循环](upstream/CG.cpp#L100-L123)。下面按程序实际用到它们的顺序讲。

### 1. [SetupHalo.cpp](optimized/SetupHalo.cpp#L83-L114) · 先弄清楚该向谁要数据

每个进程只存一部分向量。假设某行要用到 `x[7]` 和 `x[90]`，其中前者在本地，后者在相邻进程。要从邻居拿来的这些值就叫 **halo**。

[参考版](upstream/SetupHalo_ref.cpp#L79-L98) 先遍历矩阵判断每个列号属于哪个进程，之后[再遍历一次](upstream/SetupHalo_ref.cpp#L142-L157)把全局编号换成本地编号。现在第一次扫描就填好本地编号。编号比较密集时直接查数组，跨度太大时沿用原映射表，避免为大量空号分配内存。只有外部列才需要查所属进程，等邻居列表建好后[只回填这些位置](optimized/SetupHalo.cpp#L145-L161)。

这一项省的是初始化时的查找。每次迭代真正收发数据的代码在下一个文件里。

### 2. [OptimizeProblem.cpp](optimized/OptimizeProblem.cpp#L494-L534) · 改变数据存放和计算顺序

这个文件同时实现了 `OptimizeProblem`、`ComputeSPMV` 和 `ComputeMG`。读的时候可以分成三个问题。

#### 能否少查几次列号

[参考版](upstream/OptimizeProblem.cpp#L37-L43) 在默认编译选项下不重排矩阵。优化版在每层网格上[读取实际列号和系数](optimized/OptimizeProblem.cpp#L264-L314)，分别存放对角线、本地下三角、本地上三角和外部项。上三角按从后往前的计算顺序保存。这样做需要额外内存，程序会[统计并汇总这部分占用](optimized/OptimizeProblem.cpp#L493-L507)。

普通 SpMV 还会[检查连续四行](optimized/OptimizeProblem.cpp#L182-L204)。例如四行中对应的一项依次要读 `x[20]`、`x[21]`、`x[22]`、`x[23]`，就有机会一次连续读出四个数。只有四行等宽、每行有 4 到 32 个本地非对角项，而且**每一项**都满足这种偏移关系，才把系数排在一起[同时算四行](optimized/OptimizeProblem.cpp#L205-L244)。不符合条件的行仍按各自的真实列号计算。

平滑时行与行之间有依赖，不能直接套用这套四行算法。代码会[检查每行 13 项的规则区段](optimized/OptimizeProblem.cpp#L20-L50)，确认列号按相同规律移动后，才[复用首行的地址偏移和刚求出的相邻值](optimized/OptimizeProblem.cpp#L120-L147)。同时提前请求后面要用的数据，尽量减少等内存的时间。

#### 等邻居时能否先做点计算

[参考版 SpMV](upstream/ComputeSPMV_ref.cpp#L52-L70) 先完成边界交换，再逐行做乘法。优化版把同一行拆成两部分。假设这一行只有两项，计算顺序如下。

| 时机 | 这一行在做什么 |
| --- | --- |
| 开始交换 | 用 `MPI_Irecv` 和 `MPI_Isend` 发起接收和发送 |
| 数据在路上 | 先算本地项 `y[i] = 2 × x[7]` |
| `MPI_Waitall` 返回后 | 把邻居提供的项补上，`y[i] += 3 × x[90]` |

实际系数来自矩阵。代码先[计算本地贡献](optimized/OptimizeProblem.cpp#L373-L383)，再[只遍历需要外部数据的边界行](optimized/OptimizeProblem.cpp#L385-L396)。[收发和等待顺序](optimized/OptimizeProblem.cpp#L457-L491)决定了哪些工作可以重叠。网络慢时仍可能等数据。

#### 多重网格里，为什么能少算一遍

[参考版 MG](upstream/ComputeMG_ref.cpp#L42-L60) 先在细网格上做几轮局部修正，称为“平滑”，接着重新计算 `A × x`，把误差传到粗网格求解，再把修正加回细网格，最后继续平滑。

优化版保留[先正向、再反向](upstream/ComputeSYMGS_ref.cpp#L67-L100)的依赖顺序。第一轮从零开始，邻居初值也已知为零，可以[省去第一次边界交换](optimized/OptimizeProblem.cpp#L514-L532)。后续需要邻居新值时仍会同步。

关键在于**反向扫到第 i 行时，编号比 i 大的本地变量已经更新完了**。这一行的上三角乘积刚刚算过，后面可以接着用。

1. 在最后一次预平滑的[反向扫描](optimized/OptimizeProblem.cpp#L430-L447)中保留这部分结果。紧接着做矩阵乘法时，只需[补上下三角和对角线](optimized/OptimizeProblem.cpp#L343-L372)，再加上邻居的贡献。
2. 粗网格只会修正部分细网格位置。代码按原映射加回修正，并记录[实际新值减旧值](optimized/OptimizeProblem.cpp#L315-L334)作为 `Δx`。
3. 在有预平滑和后平滑、且已保留乘积的情况下，第一次后平滑用[原乘积加受影响项的变化](optimized/OptimizeProblem.cpp#L424-L429)。写成公式就是 `U × (x + Δx) = U × x + U × Δx`，其中 `U` 只指本地严格上三角部分。其他情况下按当前数据计算。

### 3. [ComputeDotProduct.cpp](optimized/ComputeDotProduct.cpp#L30-L53) · 让点积能同时累加

[参考版](upstream/ComputeDotProduct_ref.cpp#L46-L72) 把每个乘积加到同一个局部和上。现在用 16 个双精度累加器，每个累加器每隔 16 项取一个乘积，最后两两合并。比如长度为 35 的向量，前 32 项分两组处理，剩下 3 项单独加回。这样 CPU 可以并行推进多个加法。最后仍由 [MPI_Allreduce](optimized/ComputeDotProduct.cpp#L77-L88) 汇总所有进程的结果。

### 4. [ComputeWAXPBY.cpp](optimized/ComputeWAXPBY.cpp#L74-L98) · 单独处理写回原向量的情况

这里算的是 `w = αx + βy`。[参考版](upstream/ComputeWAXPBY_ref.cpp#L52-L67) 已经对系数为 1 的情况做了简化。我们另外利用了[主循环](upstream/CG.cpp#L115-L123)里很常见的写法，例如 `x ← x + 步长 × p` 和 `r ← r − 步长 × Ap`，结果直接覆盖一个输入。

当函数的第一个系数为 1、输出与一个输入完全同址且与另一个输入不重叠时，代码[从向量末尾往前选块](optimized/ComputeWAXPBY.cpp#L27-L54)，每块最多 32768 个数。块内从前向后处理，先做几项让写入地址对齐到 64 字节，再每组更新 16 项，最后补齐尾部。输出和输入只有部分重叠时，交给参考函数处理。

### 如何核对两版的结果

- [Makefile](Makefile#L1-L23) 同时构建参考版和优化版，两版都用 MPI，默认关闭 OpenMP。因为 `OptimizeProblem.cpp` 已经提供了 `ComputeMG` 和 `ComputeSPMV`，优化版编译时排除这两个同名入口，保留 `*_ref` 实现、[原生验证](upstream/main.cpp#L218-L257)和评分代码。
- 两版都使用双精度。点积的加法顺序有变化，平滑时还会[读取当前对角元，通常先算倒数再乘](optimized/OptimizeProblem.cpp#L397-L403)。末位可能有舍入差别。可用 [report.py](tools/report.py) 核对谱收敛、对称性、迭代次数和可重复性四项检查。
- [optimized.sha256](results/optimized.sha256) 左边是文件内容的校验值，右边是源码路径。在仓库根目录运行 `shasum -a 256 -c results/optimized.sha256` 可检查四份源码是否和公开版一致。

## 五节点参数与结果

学校测试使用 Xeon Gold 6130、每台 32 个 MPI 进程、每进程 1 线程，局部 96³，进程网格 4×4×10。Intel C++ 2021.3 经 MPI 包装器编译，使用 -O3 和 -march=skylake-avx512。后一个参数只适用于支持该指令集的 CPU，本机默认不加。

| 同组对照 | 版本 | GFLOP/s | 观察 |
|---|---|---:|---|
| 短测 | v49 → v52b | 123.432 → 141.219 | 多重网格每步少用 55.06 ms |
| 短测 | v52b → v58vec | 141.919 → 146.257 | 向量更新每步少用 5.04 ms |
| 短测 | v58vec → v73 | 147.053 → 143.661 | 暂存倒数等改动在这组机器上有回退 |
| 分别长测 | v52b → v58vec | 141.948 → 146.546 | 原生计时均超过 1800 秒 |

[实测分项](results/practice.csv)来自原生报告。短测只是选版，每组内顺序执行，存在顺序和负载影响。每步毫秒数为对应分项秒数乘 1000 再除以实际优化迭代数。总时间列不含另行摊销的初始化与优化开销，分数直接取最终 3.1 评级。仓库只提供 v58vec 的实现和参考版，其他版本用于说明实验过程。

[集群启动示例](examples/slurm-practice.sh)需事先在 ASC 练习队列取得 5 台、160 核分配，加载兼容的 MPI 和 PMIx 环境，并确保各节点能访问同一目录。示例通过 srun 绑核，原实验另有逐进程亲和性验证。此简化脚本未在学校重新跑过，需按当地环境调整。使用前先检查 [输入文件](examples/long.dat) 和内存余量。

```bash
# 仅在已有相应计算资源分配时，按需选择一项
bash examples/slurm-practice.sh short
# bash examples/slurm-practice.sh long
```

用 `python3 tools/report.py 路径/报告.txt` 查看四项原生检查、每步耗时和分数。加 `--long` 还会核对上述网格、进程、线程数和至少 1800 秒的计时。工具无法代替正式评测。

## 许可与致谢

原作者和授权见 [AUTHORS](AUTHORS)、[COPYRIGHT](COPYRIGHT)、[COPYING](COPYING) 和 [LICENSE](LICENSE)。代码、实验分析和文档由 Codex 辅助完成。欢迎指出问题。
