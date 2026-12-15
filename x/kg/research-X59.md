# X59 · 位移成为下一轮的输入

2026-12-16 [B]。总线 344、349。[推过] [依赖预印本: OpenAI 联合 Dickman 工作的辅助估计]。与 [X57](research-X57.md) 直接使用大筛和长模的路线分开。另用 Dirichlet GRH 的非主特征素数和 (T1)。

## 1　改变问题的哪一步

把一个反射 $N-n$ 消掉时，产生的步长带有整个 $N$。若只剩 $(\log N)^{.029}$ 个点，大模数方差的代价过高。把每一条新边重新送入原操作，并把各次辅助素数的幂次按严格下降排列，旧权受到的影响趋于零。正比例的有序乘积仍测试同一个函数。这一共同性给出在整箱上对同一频率的回返，最终进程长度超过 $(\log N)^{9.5}$。不必要求每个乘积只出现一次。

完整论证按 [入口和复算](../../experiments/X59/README.md) 阅读。主要变化为[鞅差与两轮同余](../../experiments/X59/MARTINGALE.md)、[反射重排](../../experiments/X59/AMPLIFY.md)、[乘积回返](../../experiments/X59/ITERATE.md)、[长进程](../../experiments/X59/TERMINAL.md)及[独占相位](../../experiments/X59/TWIST.md)。另有[用连续素数点的替代证明](../../experiments/X59/POISSON.md)与[独立复核](../../experiments/X59/AUDIT.md)。

## 2　能按什么精度读数

逐个 $N$，每个固定正长度内窗，任意固定剩余类。两端的对数素因子序列趋向两份独立 PD(1)，$\Omega\bmod k$ 各自均匀并与两份序列独立。固定 $1/2<\alpha,\beta<1$ 时双高比例趋于 $\log(1/\alpha)\log(1/\beta)$。给定任意小的固定 $\epsilon>0$，能找到 $N=ap+bq$，$a,b<N^\epsilon$，任意指定两余因子的固定模因子个数。对角选取给两余因子均为 $N^{o(1)}$。

更强的是[第一端的精确剩余整数](../../experiments/X59/FIBRE.md)。除去 $(\log N)^{83}$ 到 $\exp(5(\log N)^{.09})$ 的所有素数幂。按剩下的整数准确分组，任意读取这些组的答案，平均全变差仍趋零。典型一行至多再补 $O((\log N)^{.1})$ 比特便可完整恢复。这个结论服从组大小加权。内窗的大素数首端恰分在单行，删去全部双素行的质量代价趋于零。对 $1000034$ 的错位保留了双边际、逐行和模 30，改变 9080 个真实行配对，4540 对归零，全变差读数变化约 .000232。

## 3　前例和三个不同的下一步

[OpenAI 的 84 页稿](https://mathcommunity.github.io/oai-math-revised/papers/The-joint-Dickman-law-for-consecutive-integers-September-24-2026/paper.pdf) 是相邻整数，原始放大先定辅助尺度。此处用 §§3–10 的局部环节，未调用其最终定理处理移动位移。[Pouly §2 的候选命题](https://hexagonmath.org/pdf/2611.01210v1#page=8) 对移动反射给出另一套来源条件，原定理 1.2 的光滑阈值到 $1/4$，扩到双 PD 所需的额外选择见 [PRIOR](../../experiments/X57/PRIOR.md)。[Li 等 v2](https://hexagonmath.org/pdf/2612.01196v2) 在纯符号特例给近一对数的节省。[Pouly 仿射逆定理](https://hexagonmath.org/pdf/2612.02133v1#page=1) 允许任意余因子标签，须区别固定仿射系数与本题的反射中心。[查阅页码](../../experiments/X59/JD-SOURCES.md)，[原文件定位](../../experiments/X59/sources.json)。

1. X63 同时保留两边剩余整数。末端标记移到已删区间的上端。先把依赖全整数的标签从主特征中投影到最大公因子，再检验独立着色能读到什么。
2. X60 把第一端换成真素数。追踪相对误差在哪个标记数失效。
3. X61 将稀薄分拆层全部送进有限置换。寻找即使低层可任意修改也无法隐藏的等式。

重放 `sh experiments/X59/replay.sh`。查询 `python3 x/kg prior X59-lag`、`python3 x/kg think review X59-lag`。
