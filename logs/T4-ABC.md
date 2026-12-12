已写入 [notes/07-abc-leverage.md](/root/ai-workspace/article/goldbach/notes/07-abc-leverage.md)。**对排除单个二元哥德巴赫例外，ABC 基本无用。**

- **[用 ABC]** 任取预先固定的有限素数集 \(P\)，对所有充分大的 \(N\)，余数 \(N-p\)（\(p\in P\)）中至多两个是强幂数，即每个素因子的指数都至少为 2。反过来，无条件就能证明，有正密度的偶数使这些余数**全部是无平方因子的合数**。这给出了根基估计能排除什么、又会漏掉什么的严格界线。[Granville 原文](https://dms.umontreal.ca/~andrew/PDF/polysq3.pdf)
- Droll 的任意阶能量下界与经典 \(S\)-单位方程计数合用，能推出一条例外集结构限制。若 \([X,2X]\) 中有至少 \(X^\alpha\) 个例外，其比值生成的乘法群秩至少为 \(c_\alpha\log X\)。这一步无需 ABC，对孤立例外没有约束。Frey 曲线和 Vojta 高度界也没有给出 M4 所需的带符号零点对下界。[Droll 原文](/root/ai-workspace/article/goldbach/refs/droll-exceptional-0129.txt) · [单位方程定理](https://arxiv.org/abs/math/0409604)

作者原包的 **41 个 Lean 文件**均以 `sorry` 结束。报告按题设把公告结果当作定理，并逐字核对了所涉 14 份文件的声明。公告确有显式常数和 Vojta 推广，但其任意次数 ABC 界保留了次数误差，不能直接代入 Granville–Stark 要求常数只依赖 \(\varepsilon\) 的强一致假设。新增推导已按工程章程标为待独立审稿。[作者原包](https://alpo.ge/statements_only.tar.gz) · [Granville–Stark 原文](https://wstein.org/people/granville/seigel.pdf)