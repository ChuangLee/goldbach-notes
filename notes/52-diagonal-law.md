# 52 · 随机乘性函数的伸缩协方差

**[猜想]（完整证明草稿，待独立审稿）** 两种 Rademacher 模型都满足逐点对角律。固定互素正整数 $a,b$，任意 $\varepsilon>0$，对每个整数 $N\ge2$，实符号完全乘性型的非对角数为 $O_{a,b,\varepsilon}(N^{2/3+\varepsilon})$，无平方因子型为 $O_{a,b,\varepsilon}(N^\varepsilon)$。前者的无权归一化极限为 $1/\sqrt{ab}$。后者的主项可随 $N\bmod p^2$ 变化。[完整计数与归一化](../proofs/T34-dilation-covariance.md)

**[已证伪]** 「给 Steinhaus 随机函数乘固定的完全乘性单位模权 $g_0$，普通协方差便有同一非零伸缩对角。」若 $a\ne b$，其分子至多 $2\tau(|a^2-b^2|N^2)$，归一化极限为零。相同行 $M$ 的二阶矩恰为 $2(M-1)-\mathbf1_{2\mid M}$。[反例与精确公式](../proofs/T34-dilation-covariance.md)

## 两种 Rademacher 模型的量词与误差

**[猜想]（完整证明草稿，待独立审稿）** 令 $R$ 完全乘性，在素数处独立地以相同概率取 $\pm1$。对任意确定权 $|w|\le1$ 取 $f=wR$。设 $A=aN,B=bN,H=\max(A,B)$，写
\[
 W_M(x)=w(x)w(M-x),\quad V_M=\sum_{0<x<M}|W_M(x)|^2,\quad
 T=\sum_{0<j<N}W_A(aj)\overline{W_B(bj)}.
\]
精确对角 $D=2T-J$，其中 $J$ 为偶 $N$ 的中点权 $W_A(A/2)\overline{W_B(B/2)}$，奇 $N$ 取零。下表给 $\mathbb E[C_f(A)\overline{C_f(B)}]-D$ 的绝对界，以及充分大 $N$ 满足 $V_A,V_B\ge cN$ 时归一化相关与 $T/\sqrt{V_A V_B}$ 的差，其中 $c>0$ 固定。中心化也给同阶误差。

| 权的支撑 | 矩的绝对误差 | 归一化误差 |
|---|---|---|
| 任意 | $O_\varepsilon(H^{2/3+\varepsilon})$ | $O_{a,b,c,\varepsilon}(N^{-1/3+\varepsilon})$ |
| 仅在无平方因子数上非零 | $O_\varepsilon(H^\varepsilon)$ | $O_{a,b,c,\varepsilon}(N^{-1+\varepsilon})$ |

**[猜想]（完整证明草稿，待独立审稿）** 对完全乘性单位模权，极限为 $(w(a)\overline{w(b)})^2/\sqrt{ab}$。一般乘性权由各素位的取值决定对角和，在 $\sum_p(1-|w(p)|^2)/p<\infty$ 时有相应局部积分乘积。任意有限组伸缩量 $i,j$ 可先除去 $d=(i,j)$，再将 $N$ 换为 $dN$。[局部密度与平方相位](../proofs/T34-local-densities.md)

**[猜想]（完整证明草稿，待独立审稿）** 无平方因子型取 $w=\mu^2$。令 $S_Q(M)$ 数 $x,M-x$ 均平方自由且 $x(M-x)$ 与 $Q$ 互素的有序位置。则 $V_M=S_1(M)\asymp M$，$T=\mu^2(ab)S_{\operatorname{rad}(ab)}(N)$。当 $ab$ 平方自由，且 $ab$ 为奇数或 $N$ 为偶数时，对角为正阶 $N$，误差相对它为 $O_{a,b,\varepsilon}(N^{-1+\varepsilon})$。其余情形对角严格为零，采用绝对界。尺度 $(p^2,1)$ 的相关趋于零。尺度 $(2,1)$ 在 $N$ 奇、$N\equiv2\bmod4$、$4\mid N$ 上分别趋于 $0,1/\sqrt3,\sqrt2/3$。[局部乘积及误差](../proofs/T34-local-densities.md)

## 计数与试运行

**[已知定理+出处]** Lin 引理 4.3 对同一二倍区间的不同目标，只在保留位置上给 $2(i,k)+X^{1/5+o(1)}$ 的同标签上界。[Lin，引理 4.1、4.3 原文已读](https://arxiv.org/html/2611.29521v1#S4)

**[猜想]（完整证明草稿，待独立审稿）** 用 Lin 的平方差分解。若 $x(A-x)=t z^2,\ u(B-u)=t v^2$ 标签相同，固定 $z,v$ 后，非对角解给出非零整数 $v^2 A^2-z^2 B^2$ 的一组因子。写 $x=dr,\ A-x=ds,\ (r,s)=1$。当 $r,s$ 最大平方因子的平方根之积超过 $H^{1/3}$ 时，按两个平方模用中国剩余定理计数，这类位置共 $O_\varepsilon(H^{2/3+\varepsilon})$ 个。每个标签每行只有 $O_\varepsilon(H^\varepsilon)$ 个伙伴。其余位置按平方部分枚举即可。若加数平方自由，$z\mid A,\ v\mid B$，直接用除数界。期望在每个素位消去奇次幂，这一步依赖独立随机符号。[逐步证明](../proofs/T34-dilation-covariance.md)

**[猜想]（完整证明草稿，待独立审稿）** 设 $Z$ 为 Steinhaus 函数。普通二阶矩要求 $xy=uv$。若在被积量内另乘 $\overline{Z(a)^2}Z(b)^2$，正交条件才为 $b^2xy=a^2uv$，此时对任意 $w$ 精确得到 $2T-J$。[两个期望的推导](../proofs/T34-dilation-covariance.md)

**[已知定理+出处]** Pylaiev 定理 1.13 中的无平方因子方差尺度是 $2S_1(M)$。**[猜想]（完整证明草稿，待独立审稿）** 试运行给出较短的二阶证明。取两行同为 $M$，精确扣掉重复中点和均值平方，得 $\operatorname{Var} C_{R_{\rm sf}}(M)=2S_1(M)-2\mathbf1_{2\mid M,\ \mu^2(M/2)=1}+O_\varepsilon(M^\varepsilon)$。独立推导只用 $z,v\mid M$ 和一次平方差分解，省去原文引理 4.4 对平方比的互素坐标还原。[Pylaiev §4.1 原文已读](https://arxiv.org/pdf/2611.14579v1#page=40) · [方差短证](../proofs/T34-dilation-covariance.md)

**[已知定理+出处]** Aymone–Maiti–Ramaré–Srivastav 定理 1.2 的有理伸缩相关有一个 $(a,b)^{-1/2}$ 因子，余下是常数乘以约分后分子分母之积的乘性函数。该结果来自除数误差的 Voronoï 对角。[定理 1.2 与 §4 原文已读](https://arxiv.org/html/2305.06260v3#S4)

## 样本外

**[数值证据]** $X=9600000$，主窗 160000 个偶数 $320000\le N<640000$。取 $\chi_7(3)=e^{i\pi/3}$，测量 $z(kN)\overline{z(N)}$ 方向的相关。$\lambda\chi_7$ 在 $k=2,3$ 的预言为 $-0.35355-0.61237i,-0.28868+0.50000i$，实测 $-0.35593-0.61332i,-0.28582+0.49913i$。对 $\mu\chi_4$，$k=2,3,9,15$ 预言 $0,0.31980,0,0.09898$，实测 $0.00155,0.32090,-0.00225,0.09818$。$k=3$ 且 $3\parallel N$ 层的偏差为 $-0.00924$。预言来自固定特征扭曲的 Rademacher 模型，两个确定性序列只给出实测证据。[预言、全部对照与复现](../experiments/T34-diagonal-law/RESULTS.md)
