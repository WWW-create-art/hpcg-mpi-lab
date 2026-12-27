# HPCG 3.1 · MPI 五节点练习

这是我在 Codex 辅助下做的一组 HPCG 源码优化实验。我自己也还在学习，很多细节理解得不够透，放出来供大家对照、复现和讨论。

五节点练习中，v58vec 一次长测得到 **146.546 GFLOP/s**。原生计时 1960.37 秒，5550 次迭代，四项检查通过。这个数来自练习环境。自定义实现的正式参赛资格未确认，成绩也会受机器、绑核和软件栈影响。

## 先在本机跑通

需要 C++11 编译器、MPI 的 mpicxx 和 mpirun、GNU Make、Bash、Python 3。请在有计算权限的环境运行。学校登录节点上不要跑算例。Windows 建议使用 WSL 或 Linux，源码按 LF 换行。

```bash
git clone https://github.com/WWW-create-art/hpcg-mpi-lab.git
cd hpcg-mpi-lab
make -j2
make check
```

make check 分别启动参考版和优化版，两个 MPI 进程，每进程 32³，结果分别保存在 runs 下的新目录。它只检查小规模算例是否正常。MPI 编译和运行要用同一套环境。更换编译器或架构参数时用 make -B 强制重新编译。

## 改了什么

- [参考源码](upstream)保留本次实验使用的 HPCG 3.1 源文件。原作者和授权见 [AUTHORS](AUTHORS)、[COPYRIGHT](COPYRIGHT)、[COPYING](COPYING) 和 [LICENSE](LICENSE)。
- [OptimizeProblem.cpp](optimized/OptimizeProblem.cpp) 从实际列号和系数构造稀疏行，检查相邻行是否满足地址复用条件。满足条件的行段复用寻址，非规则区域保留通用路径。稀疏乘尝试四行一组，先发起邻居交换，在等待之前算本地部分。多重网格保留平滑的先后依赖，并复用部分中间乘积。
- [SetupHalo.cpp](optimized/SetupHalo.cpp) 负责边界交换准备。[点积](optimized/ComputeDotProduct.cpp) 用多路累加，[向量更新](optimized/ComputeWAXPBY.cpp) 针对原地更新分块。FP64 求和顺序、倒数乘法可能导致末位舍入差别。
- [Makefile](Makefile) 将四个替换文件编入优化版。ComputeMG 和 ComputeSPMV 已定义在优化版 OptimizeProblem.cpp 中，不能再把同名原入口编进去。参考计算和原生验证都保留。

## 五节点参数与结果

学校测试使用 Xeon Gold 6130、每台 32 个 MPI 进程、每进程 1 线程，局部 96³，进程网格 4×4×10。Intel C++ 2021.3 经 MPI 包装器编译，使用 -O3 和 -march=skylake-avx512。后一个参数只适用于支持该指令集的 CPU，本机默认不加。

| 同组对照 | 版本 | GFLOP/s | 观察 |
|---|---|---:|---|
| 短测 | v49 → v52b | 123.432 → 141.219 | 多重网格每步少用 55.06 ms |
| 短测 | v52b → v58vec | 141.919 → 146.257 | 向量更新每步少用 5.04 ms |
| 短测 | v58vec → v73 | 147.053 → 143.661 | 暂存倒数等改动在这组机器上有回退 |
| 分别长测 | v52b → v58vec | 141.948 → 146.546 | 原生计时均超过 1800 秒 |

[实测分项](results/practice.csv)来自原生报告。短测只是选版，每组内顺序执行，存在顺序和负载影响。每步毫秒数为对应分项秒数乘 1000 再除以实际优化迭代数。总时间列不含另行摊销的初始化与优化开销，分数直接取最终 3.1 评级。这里只提供 v58vec 的实现和参考版，其他版本用于说明实验过程。[四份源码的校验值](results/optimized.sha256)可用于比对。

[集群启动示例](examples/slurm-practice.sh)需事先在 ASC 练习队列取得 5 台、160 核分配，加载兼容的 MPI 和 PMIx 环境，并确保各节点能访问同一目录。示例通过 srun 绑核，原实验另有逐进程亲和性验证。此简化脚本未在学校重新跑过，需按当地环境调整。使用前先检查 [输入文件](examples/long.dat) 和内存余量。

```bash
# 仅在已有相应计算资源分配时，按需选择一项
bash examples/slurm-practice.sh short
# bash examples/slurm-practice.sh long
```

用 `python3 tools/report.py 路径/报告.txt` 查看四项原生检查、每步耗时和分数。加 `--long` 还会核对上述网格、进程、线程数和至少 1800 秒的计时。工具无法代替正式评测。

代码、实验分析和文档由 Codex 辅助完成。欢迎指出问题。
