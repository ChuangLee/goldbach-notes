# [B] X112 · 用近端一段吸收端点误差，保留整数标签

[推过，用 GAP §3] 给定 $0<\theta<1/2$。对任意 $1/4<\tau<1/2$，下面构造一张无限零一表 B 和增长很快的偶数列 N。真素表 P 不动。各 N 的中央段有真双素主项，$B+B$ 在整个 N 上无表示，$B+P$ 在中央段无表示。小端留在旧表，故后一结论只取中央段。

在 $\Re s>1$ 按 [EULER](EULER.md) 定义欧拉对数。对模 q 的任意特征，一致有
$$
 \log Z_B(s,\chi)-\log Z_P(s,\chi)
 \quad\text{延拓到包含 }\Re s\ge\theta\text{ 的半平面，且在该闭半平面上}
 \quad\ll_\theta (q(2+|\Im s|))^{C_\theta}.
$$
固定 GAP 参数后可取 $C_\theta=O_{\rm GAP}(1/\theta)$。表依赖预定的 $\theta$。延拓到临界线左侧的是两份对数的差。结合真素表的 GRH 界，本原观察 A 可达每个 $\Re s\ge1/2+\epsilon$，同一张表对全部 $\epsilon>0$ 有效。每个新增合数 n 有两枚素因子且 $P^-(n)\gg n^\tau$，故对 $1/2<\sigma<1$，
$$
 H_\sigma(Y)\ll_\sigma Y^{1-\sigma}+
    2\sum_{n\ll Y^{1/\tau}} O_\sigma(n^{-\sigma})
 \ll_{\sigma,\tau} Y^{(1-\sigma)/\tau}.
$$

## 1　允许动哪些格

沿用 [GAP §3](GAP.md) 的好偶数 $X\le N\le2X$，$T=\lceil X^{1-\kappa}\rceil$，$C=[T,N-T]$，$L=\log X$。记
$$
 R(n)=H(n)D(N-n),\quad U(n)=P(n)P(N-n),\quad
 \Omega_d=\{b\bmod d:(b(N-b),d)=1\}.
$$
在 C 上 $0\le R\le1-\gamma$，$\gamma>0$ 固定，H 与 D 的支撑互斥且都是合数。对 $F=R,U$，$d\le X^c$ 和 $J\subset C$，使用共同主项
$$
 \sum_{n\in J,\ n\equiv b(d)} F(n)=
 \frac{\mu_N(J)}{|\Omega_d|}+O(X^{1-c})\quad (b\in\Omega_d),\qquad
 \mu_N(J)=S_N\int_J\frac{dt}{\log t\log(N-t)}.
$$
其余类 F 为零。缩小参数使 $\kappa<c/10$，$\kappa<1/4$。取
$$
 \eta=\min(\kappa,c,\theta)/100,\qquad Q=\lfloor X^\eta\rfloor,\qquad
 m=\lceil6/\eta\rceil .
$$

从 P 开始，选 X 使上轮已改动的全部地址 $\le Q$。本轮 $n<T$ 保持原值。$n\in C$ 先置 $B_0=P-U+R$。$N-T<n<N$ 只在 $B(N-n)=1$ 时把 $P(n)$ 删掉，其他处沿用 P。最后只改 $R>0$ 的格。该处对面是 D 合数，既非素数又不在 H，故任意这样改都保留所述无表示性质。下一轮留住本轮的全部地址。

设 $E_0$ 为本轮相对 P 的改变量，暂略 $N-n\le Q$ 的至多 Q 个端点，旧轮的改动不计入。于是 $E_0$ 在 C 等于 $R-U$。在右端有改动时 $N-n>Q$ 且旧表在那里就是 P，所以改动点的两端都为大素数。整个 $E_0$ 及其后续修正都落在所有 $d\le Q$ 的双许可类内。这是只按对面标签删除的用途。

## 2　同时校准小模及局部矩

把 $[T,N)$ 按相对长度 $\asymp X^{-\eta}$ 分段 I，余段并入邻段。总段数 $O(X^\eta L)$，每段长 $\gg X^{1-\kappa-\eta}$。末段长 $\asymp X^{1-\eta}$，一次装下右端 T 个位置。只用 $I\cap C$ 的 R 来吸收整段的误差。

对每个素数幂 $p^e\le Q$，在 $\Omega_{p^e}$ 的均匀概率下，取由 $p^{e-1}$ 提升的函数空间的正交补的实标准正交基。提升保持均匀概率。跨素数作张量，保留层级乘积 $d=\prod p^e\le Q$，并加常数。由中国剩余定理，这些 $\phi_i$ 在共同的乘积概率下标准正交，并张成每个模 $q\le Q$ 在许可类上的所有函数。总数 $\le\sum_{d\le Q}d$，单个函数上界 $\sqrt Q$，两函数的乘积只需模 $\operatorname{lcm}(d_i,d_j)\le Q^2$。

取 $I$ 上按长度归一的零至 m 次正交多项式 $P_j$，写 $f=(\phi_iP_j)_{i,j}$，维数 $r\ll_m Q^2$。每个多项式的上界与总变差为 $O_m(1)$。置
$$
 G=\sum_{I\cap C}R(n)f(n)f(n)^t,\qquad e=\sum_I E_0(n) f(n).
$$
用共同主项和分部求和，G 的主项是单位阵与 $(\int_{I\cap C}P_jP_{j'}\,d\mu_N)_{j,j'}$ 的张量积。最小特征值 $\gg_m |I|/L^2$，因为末段截掉的相对长度只有 $O(X^{\eta-\kappa})$。每个矩阵元的误差 $\ll_m Q^3X^{1-c}$，算子范数误差 $\ll_m Q^5 X^{1-c}=o(|I|/L^2)$。

记 $T_I=T$ 对末段，其他段取零。每个 e 分量 $\ll_m Q^{3/2}(X^{1-c}+T_I)$。在 $I\cap C$ 将 R 改成 $R(1-f^tG^{-1}e)$。改变量恰好消去全部 r 个矩，且
$$
 \sup |f^tG^{-1}e|\ll_m
 \frac{Q^4 L^2(X^{1-c}+T_I)}{|I|}=o(1).
$$
末段在这里用自身的长下界 $|I|\gg X^{1-\eta}$。故所有值仍在 $[0,1]$ 内。没有要求在 $N-n<T$ 的短端另证圆法。

## 3　舍入与解析范围

每段保持这 r 条线性等式，只放开 $R>0$ 的格到 $[0,1]$。取可行多面体的顶点。若有超过 r 个分数坐标，它们存在非零保持等式的双向小扰动，矛盾。逐个舍入，整轮只付 $O_m(X^{3\eta}L)$ 个格，加上前述 Q 个端点。

记本轮最终增量为 E。取 $1\le j\le\lceil2/\theta\rceil$、$\theta/2\le\Re s\le 2$，并令 $q(2+|\Im s|)\le X^{\eta/2}$。每个 $\chi(n)^j$ 在许可格上都是基的线性组合，故舍入前所有至 m 次的局部多项式乘此特征都已消去。对 $n^{-js}$ 沿相对长度 $O(X^{-\eta})$ 展开 m 次，单点余项
$$
 \ll_{\theta,m} n^{-j\Re s}X^{-(m+1)\eta/2}.
$$
先对舍入前的和用展开，再把舍入差直接按原函数上界付费。于是
$$
 \left|\sum_n E(n)\chi(n)^j n^{-js}\right|
 \ll_{\theta,m} X^{-2}+X^{3\eta}L X^{-(1-\kappa)\theta/2}
 \ll_{\theta,m} X^{-\theta/4}.
$$
更大的 j 在 $\Re s\ge\theta$ 绝对可和，按上述截断点也在 $\Re s>\theta/2$ 局部绝对可和。故逐轮的欧拉对数差在 $\Re s>\theta/2$ 局部一致收敛。要求增长界时，在 $\Re s\ge\theta$ 上对 $X<(q(2+|\Im s|))^{2/\eta}$ 的全部旧轮直接按地址个数上界，余轮用省幂式。$\Re s\ge2$ 本就绝对收敛。这给 $C_\theta=2/\eta$，并说明支持较小实部的代价。
