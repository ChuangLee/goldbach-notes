# 1　伸缩核、平均与 Haar 情形

**[猜想]（命题 55.2 的完整证明草稿，待独立审稿）。** 令 $G=\mathbb Q_{>0}^{\times}$ 取离散拓扑，$H=\widehat G=\prod_p S^1$，$m$ 为概率 Haar 测度。下文一律取 $K(a,b)=\langle E(a\cdot)\overline{E(b\cdot)}\rangle$，第一变量线性。

此对偶的识别来自素因数唯一分解。任意一族 $z_p\in S^1$ 唯一给出 $X(q)=\prod_p z_p^{v_p(q)}$，每个乘积都是有限的。由于离散群的紧集都是有限集，字符的紧开拓扑就是逐点评价拓扑，恰为这些素坐标的乘积拓扑。

**平均的假设。** 在正实数或正整数上给定概率平均 $M_T$（积分或求和）。要求每个固定正整数 $a$ 的伸缩在每个平均中平方可积，所有整数对的乘积平均有有限极限。记 $g_{a,b}(x)=E(ax)\overline{E(bx)}$。从核降到群上所需且足够的附加条件是，对每个正整数 $a,b,c$，

$$
\lim_T[M_T(g_{a,b}(c\cdot))-M_T(g_{a,b})]=0. \tag{1}
$$

一个无需另验 (1) 的选择是连续对数平均 $M_Tg=T^{-1}\int_1^{e^T}g(x)\,dx/x$，其中 $E\in L^2_{\rm loc}((0,\infty),dx/x)$，且上述全参数极限存在。写 $h=\log c$，变量代换给出
$$
 M_T(g(c\cdot))=\frac{T+h}{T}M_{T+h}g-\frac1T\int_1^c g(x)\,dx/x .
$$
右端趋于同一极限。这也说明仅在稀疏子列上知道极限时，必须另验移动端点的误差。另一个可用的选择是连续 Cesàro 平均 $T^{-1}\int_0^T g(x)dx$，在原点局部可积且全参数极限存在时，代换给出 $M_{cT}g$。连续的 $[T,2T]$ 平均同理。

**正性与表示。** 对任意有限组 $a_i\in\mathbb N,z_i\in\mathbb C$，有
$$
 \sum_{i,j}z_i\bar z_jK(a_i,a_j)
 =\lim_T M_T\left|\sum_i z_i E(a_i\cdot)\right|^2\ge0 .
$$
由 (1) 得 $K(ca,cb)=K(a,b)$。若 $a/b=a'/b'$，把第一对乘 $b'$、第二对乘 $b$，得到同一对，故 $\phi(a/b)=K(a,b)$ 定义无歧义。对任意有限组 $q_i\in G$，取公分母 $D$，则 $\phi(q_i/q_j)=K(Dq_i,Dq_j)$ 仍为半正定矩阵。反之，任何比值核均满足 (1)。

以下给出此群上的 Bochner–Herglotz 步骤。按升序列出素数，令 $F_N=\{\prod_{i=1}^N p_i^{e_i}:0\le e_i<N\}$。给定 $q=\prod p_i^{v_i}$，从包含全部有关素数起，$|F_N\cap qF_N|/|F_N|=\prod_{v_i\ne0}(1-|v_i|/N)_+\to1$。由正定性，
$$
 d\mu_N(X)=\frac1{|F_N|}\sum_{s,t\in F_N}\phi(s/t)\overline{X(s)}X(t)\,dm(X)\ \ge0 .
$$
环面坐标独立且均匀，故积分 $X(q)$ 得 $\phi(q)|F_N\cap qF_N|/|F_N|$，特别地总质量为 $\phi(1)$。紧度与紧可度量空间上有界正测度的弱紧性给出一个极限点 $\mu_E$。其矩为 $\int X(q)d\mu_E=\phi(q)$。有限字符和的代数含常数、共轭封闭、分离点，由 Stone–Weierstrass 稠密于 $C(H)$，故该测度唯一。这样
$$
 K(a,b)=\int_H X(a)\overline{X(b)}\,d\mu_E(X).
$$
质量零时整个核为零。有正质量时，按 55.1 的方向 $f(q)=\phi(1/q)/\phi(1)$。于是 $|f|\le1$、$f(1)=1$、$f(1/q)=\overline{f(q)}$，矩阵 $f(q_i/q_j)$ 由上式取共轭仍为半正定。

**离散自然平均的反例。** 对 $n\le N$ 取等权，令 $E(n)=\mathbf1_{2\mid n}$。所有核极限均存在，$K(1,1)=1/2$，$K(2,2)=1$。代换 $m=2n$ 只遍历偶数。上述连续平均的换元等式在这里失效。离散的 $1/n$ 对数权同样保留这个反例。正性本身不需要 (1)。

**D 类的充要条件与一个实现。** 质量为 $v$ 的比值核恰在 $K(a,b)=v\mathbf1_{a=b}$ 时给出 $v m$，直接由 Haar 正交性与唯一性得证。取有界、独立同分布的复权 $E(n)$，均值零，二阶矩 $v$。固定 $a,b$，令 $Y_n=E(an)\overline{E(bn)}$，则期望为 $v\mathbf1_{a=b}$。除非 $\{an,bn\}\cap\{aj,bj\}\ne\varnothing$，$Y_j,Y_n$ 独立，每个 $n$ 至多有四个这样的 $j$。有界性给出前 $N$ 项和的方差 $O(N)$。对 $N=l^2$ 用切比雪夫和 Borel–Cantelli，中心化均值几乎处处趋于零（依次取可数个正误差阈值）。两相邻平方之间的 $O(l)$ 项由有界性补齐。再对可数整数对取交，几乎处处得到同一个 Haar 核。非零均值会保留常数分量。

**[已知定理+出处]** Frantzikinakis–Mountakis §2.3，原文已读，给出乘法作用的相同谱测度定义。上面的论证写出了从单个误差函数的平均得到作用所需的条件。[原文 §2.3](https://arxiv.org/html/2508.09778v3#S2.SS3)
