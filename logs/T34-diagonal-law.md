两种 **Rademacher 模型都得到逐点对角律**。完全乘性型的非对角计数为 \(O_\varepsilon(H^{2/3+\varepsilon})\)，无平方因子型为 \(O_\varepsilon(H^\varepsilon)\)，其中 \(H=\max(aN,bN)\)。**普通 Steinhaus 模型的非零伸缩极限已证伪**：对每一对固定的 \(a\ne b\)，归一化极限都是零。[结论笔记](/root/ai-workspace/article/goldbach/notes/52-diagonal-law.md)

### 逐点陈述

**[猜想]（完整证明草稿，待独立审稿）** 设 \(R\) 完全乘性，在素数处独立等概率取 \(\pm1\)。对任意确定性权 \(|w(n)|\le1\)、互素正整数 \(a,b\)、整数 \(N\ge2\) 及 \(\varepsilon>0\)，令 \(f=wR\)、\(A=aN\)、\(B=bN\)，并记
\[
W_M(x)=w(x)w(M-x),\qquad V_M=\sum_{0<x<M}|W_M(x)|^2,\qquad
T=\sum_{j=1}^{N-1}W_A(aj)\overline{W_B(bj)}.
\]
精确对角项为 \(D=2T-J\)，其中偶数 \(N\) 取中点权 \(J=W_A(A/2)\overline{W_B(B/2)}\)，奇数 \(N\) 取 \(J=0\)。

| 模型 | \(\mathbb E[C_f(A)\overline{C_f(B)}]-D\) | 归一化相关与 \(T/\sqrt{V_AV_B}\) 的差 |
|---|---|---|
| 完全乘性符号，任意权 \(w\) | \(O_\varepsilon(H^{2/3+\varepsilon})\) | \(O_{a,b,c,\varepsilon}(N^{-1/3+\varepsilon})\) |
| \(w\) 支撑在无平方因子数上 | \(O_\varepsilon(H^\varepsilon)\) | \(O_{a,b,c,\varepsilon}(N^{-1+\varepsilon})\) |

第二列对每个 \(N\) 成立。第三列对固定 \(a,b,c>0\) 及所有满足 \(V_A,V_B\ge cN\) 的充分大 \(N\) 成立。扣除均值后，两列误差阶相同。[计数及归一化的完整证明](/root/ai-workspace/article/goldbach/proofs/T34-dilation-covariance.md)

- **完全乘性型。** \(w=1\) 时 \(D=2(N-1)-\mathbf1_{2\mid N}\)，相关趋于 \(1/\sqrt{ab}\)。固定完全乘性单位模权把极限乘以 \((w(a)\overline{w(b)})^2\)。对任意有限组伸缩量，无权极限矩阵元为 \(\gcd(i,j)/\sqrt{ij}\)。
- **无平方因子型。** 取 \(w=\mu^2\)。令 \(S_Q(M)\) 数 \(x,M-x\) 均平方自由且 \(x(M-x)\) 与 \(Q\) 互素的有序位置，则 \(T=\mu^2(ab)S_{\operatorname{rad}(ab)}(N)\)，\(V_M=S_1(M)\)。当 \(ab\) 平方自由且 \(ab\) 为奇数或 \(N\) 为偶数时，对角项为正阶 \(N\)，相对误差为 \(O_{a,b,\varepsilon}(N^{-1+\varepsilon})\)。其余情形对角严格为零，采用绝对误差界。特别地，\((p^2,1)\) 的相关趋零，而 \((2,1)\) 沿 \(N\) 奇、\(N\equiv2\bmod4\)、\(4\mid N\) 三列分别趋于 \(0,1/\sqrt3,\sqrt2/3\)。[局部因子及误差证明](/root/ai-workspace/article/goldbach/proofs/T34-local-densities.md)

**[已证伪]** 设 \(f=g_0Z\)，其中 \(Z\) 是 Steinhaus 随机完全乘性函数，\(g_0\) 是任意固定完全乘性单位模函数。正交性只保留 \(xy=uv\)，此时扭曲权恰为 \(1\)。若 \(A\ne B\)，则
\[
0\le \mathbb E[C_f(A)\overline{C_f(B)}]\le 2\tau(|A^2-B^2|).
\]
这是因为 \((x-y)^2-(u-v)^2=A^2-B^2\)，每个带符号因子对至多给一解。同一行 \(M\) 的二阶矩恰为 \(2(M-1)-\mathbf1_{2\mid M}\)，所以固定异尺度的归一化相关为 \(O_{a,b,\varepsilon}(N^{-1+\varepsilon})\)。若在期望内另乘 \(\overline{Z(a)^2}Z(b)^2\)，正交条件才变为 \(b^2xy=a^2uv\)，此时精确得到 \(D\)。[两个期望的推导](/root/ai-workspace/article/goldbach/proofs/T34-dilation-covariance.md)

### 试运行与文献核查

**试运行缩短了 Pylaiev 的方差证明。** 平方自由时，两行乘积的平方部分分别是 \(z^2,v^2\)，其中 \(z,v\mid M\)。离开恒等线和反射线后，只需分解非零整数 \((v^2-z^2)M^2\)，一次除数界就给出全部 \(O_\varepsilon(M^\varepsilon)\) 个非平凡配对。因此
\[
\operatorname{Var} C_{R_{\rm sf}}(M)
=2S_1(M)-2\mathbf1_{\{M\text{ 偶且 }M/2\text{ 平方自由}\}}
 +O_\varepsilon(M^\varepsilon)\sim2S_1(M).
\]
这省去了原文引理 4.4 在平方比情形下还原互素坐标的步骤。缩短范围是二阶计数与方差。[Pylaiev 定理 1.13 及 §4.1，读到原文](https://arxiv.org/pdf/2611.14579v1#page=40)

**[已知定理+出处]** Lin 引理 4.3 的 \(2\gcd(i,k)+X^{1/5+o(1)}\) 只覆盖同一二倍区间内两个不同目标的保留位置。本稿沿用其平方差分解，用平方模的中国剩余定理估计大平方因子，再以单个标签的重数界加回全部位置。Aymone–Maiti–Ramaré–Srivastav 定理 1.2 给出除数误差在有理伸缩下的乘性因子，其对角来自 Voronoï 展开。[Lin 引理 4.1、4.3，读到原文](https://arxiv.org/html/2611.29521v1#S4) · [Aymone 等定理 1.2 及 §4，读到原文](https://arxiv.org/html/2305.06260v3#S4)

### 样本外预言与实测

**[数值证据]** 两组预言均在生成数据前写入代码，来自固定特征扭曲的 Rademacher 模型。取六阶特征 \(\chi_7(3)=e^{i\pi/3}\)，主窗为 \(320000\le N<640000\) 的 160000 个偶数。测量 \(z(kN)\overline{z(N)}\) 方向的相关，\(z(M)=C(M)/\sqrt M\)，两列各自按整窗去均值。[预言代码](/root/ai-workspace/article/goldbach/experiments/T34-diagonal-law/check.py)

| \(k\) | \(\lambda\chi_7\) 预言 | \(\lambda\chi_7\) 实测 | \(\mu\chi_4\) 预言 | \(\mu\chi_4\) 实测 |
|---:|---:|---:|---:|---:|
| 2 | \(-0.35355-0.61237i\) | \(-0.35593-0.61332i\) | 0 | +0.00155 |
| 3 | \(-0.28868+0.50000i\) | \(-0.28582+0.49913i\) | 0.31980 | +0.32090 |
| 4 | \(-0.25000+0.43301i\) | \(-0.24883+0.43754i\) | 0 | −0.00215 |
| 5 | \(-0.22361-0.38730i\) | \(-0.22482-0.38503i\) | 0.30949 | +0.31013 |
| 6 | \(+0.40825\) | \(+0.40881-0.00341i\) | 0 | +0.00491 |
| 7 | \(0\) | \(+0.00132+0.00120i\) | 0.28900 | +0.29055 |
| 9 | \(-0.16667-0.28868i\) | \(-0.16794-0.28612i\) | 0 | −0.00225 |
| 15 | \(+0.25820\) | \(+0.25587-0.00170i\) | 0.09898 | +0.09818 |

模 7 世界的非零预言全部落在 \(0^\circ,\pm120^\circ\) 三条射线上，实测辐角最大偏差为 \(0.48^\circ\)。模 4 世界预先指定的三个分层中，偏差最大的是 \(k=3,\ 3\parallel N\)，预言 \(0.46291\)，实测 \(0.45367\)。实验经 `tools/run-limited.sh -m 3` 串行运行，\(X=960\) 万，峰值约 453 MiB。[完整结果与复现命令](/root/ai-workspace/article/goldbach/experiments/T34-diagonal-law/RESULTS.md)