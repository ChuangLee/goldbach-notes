# 双端形状的正反入口

[B] 2026-12-16。前一组真实算例、单端 Fourier、形状积分和随机化的入口为 [INDEX](../X61/INDEX.md) 及 `sh replay.sh`。本组保留以下五篇，另运行 `sh pair_replay.sh`，三份检验只依赖 Python 标准库。

| 文件 | 状态和主结论 | 直接依赖 |
|---|---|---|
| [PAIRED](../X75/PAIRED.md) | [推过] 每个偶中心，双端折线核的绝对层尾和临界低模校准 | ENDPOINT、CROSS、Ford 定理 2.4 |
| [GATE](../X75/GATE.md) | [推过] 两端低模同时越过平方根。双端各三片起的三个有号数，层数对精度倒数只取对数。若高高偏差有限支撑，素数对偏差等于奇奇有限层的半长子集差分 | PAIRED、HARMONIC、X57 LARGE、Bettin–Chandee 定理 1。反例另用 X57 PD |
| [LIFT](LIFT.md) | [证过] 任意固定 K 的精确光滑标记消元及短长度门槛。[推过] 任意固定指数的层尾。缺一个额外的算术校准标量 | PAIRED §6、GATE §7。不得把所缺标量记成已算 |
| [COVARIANCE](COVARIANCE.md) | [证过，含有理数证书] 一端任意总长不超过 $17/33$ 的标记，另一端完整形状。两端均四片起或任一端五片起时普通，$g$ 仍可取 $[0,2]$ 的任意值 | X57 PD 的两个逐子集替换。偏差为有限有号测度 |
| [ALLLENGTH](ALLLENGTH.md) | [证过] 预先给任意固定 $\theta<1$，可选有限层 K。第一模型保持一端短标记、另一端任意，任一端超过 K 即普通。第二模型同时保持任意双短光滑标记，P 端配另一侧保到 $\theta$，两端都超过 K 时普通。二者 $g$ 可取 $[0,2]$ | Ford–Maynard §9 的修正 Liouville 权和本篇两侧限幅。第二模型另用 PAINT、GATE |

两篇非负构造给线性校准模型的反例，没有指定固定和整数实现。真实恢复公式只在 PAIRED、GATE 给定的极限顺序下使用。GATE 前三层非标记反例与新标记反例的区别是前者**一端**达到四片即普通，后者允许完整标记并要求**两端同时**达到四片。

复演包为 `gate_cert.py`、`gate_cert.json`、`cov_cert.py`、`cov_weights.json.gz`、`cov_cert.json`、`alllength_cert.py`、`alllength_cert.json`、`pair_replay.sh`。来源为 [pair_sources.json](../X75/pair_sources.json)。若需要重新寻找 COVARIANCE 证书，另取 `gate_bounded.py`、`gate_four.py`、`gate_search.py` 和 `cov_export.py`，按 COVARIANCE §5 在空目录操作。暂存浮点数组、先前的 `pair_cert.py`、未采用的搜索程序均不属于证明。

试探更长范围的低层替换时，现有 (6)、(7) 仅由平衡三片提供 P 质量，若 $\theta=.535$，仅平衡三片的容量不足。额外尝试把四原子所有置换循环的符号和纳入，同时允许某些二片合并接近半长。在 `cov_four_general.py 100 7 1 1.51` 的有限网格和仿射限幅下，未归一共同 P 质量实测 $0.9400363$，未达到 1。这一读数仅标记探索边界。该程序只用于探索，不用于证明不可行。任意 $\theta<1$ 已可用 ALLLENGTH 处理，代价是放宽被扰动的最大层数。
