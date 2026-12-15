# 高二幂逆幂相位在密子集上不能集中

[推过 · 独立变体] HYBRID 第 3 节已给一般有理分母和多个固定素数的处理。这里单看二进逆幂，保留一个对任意短弧都可用的定量结论。

固定 $c,C>0$、非负整数 $k$ 与正整数 $r$。设 $J$ 为长度 $H\ge X^c$ 的整数区间，$p(y)=a+dy$，$a$ 偶、$d$ 奇。只取 $J$ 中的奇 $y$。令 $t\le C\log_2X$ 为正整数，$b_1,\ldots,b_r$ 中至少一个为奇数，$P$ 为任意次数不超过 $k$ 的实系数多项式。记
$$
 \Phi(y)=P(y)+\frac{[\sum_{j=1}^r b_j p(y)^{-j}]_{2^t}}{2^t}.
$$
存在只依固定参数的 $\epsilon>0$，一致地有
$$
 \left|\sum_{y\in J,\ y\text{ 奇}}e(\Phi(y))\right|
             \ll H 2^{-\epsilon t}.                                      \tag{1}
$$
这里 $e(u)=\exp(2\pi i u)$，$[\,]$ 中按有限环求逆。对任意 $D>0$，若 $t\ge C_D\log_2\log X$ 且 $C_D$ 充分大，则对每个 $\mathcal Y\subset J$ 中的奇数集合，$|\mathcal Y|\ge H/(\log X)^D$，以及每个相位中心 $\beta$，有
$$
 \sum_{y\in\mathcal Y}\|\Phi(y)-\beta\|^2
       \gg |\mathcal Y|(\log X)^{-2D-2}.                                \tag{2}
$$

**证明。** 取固定整数 $n>\max(k,2,5C/c)$，令 $\ell=\lceil t/(n+1/2)\rceil,\ s=t-n\ell$。可先假定 $t$ 充分大，故 $s\asymp_n t$ 且 $s\le\ell/2$。在 $y=y_0+2^\ell v$ 的列上，$p_0=a+dy_0$ 为奇数。由 $(n+1)\ell\ge t$，逆元的有限 Taylor 展开在次数 $n$ 截断。整个相位在 $v$ 上成为实多项式，最高项系数模 1 为
$$
 \frac{(-d)^n p_0^{-r-n}}{2^s}
 H_n(p_0),\qquad H_n(z)=\sum_{j=1}^r b_j\binom{j+n-1}{n}z^{r-j}.
$$
此处逆元模 $2^s$。$H_n$ 至少一个系数的二阶赋值不超过固定常数 $V=\max_j v_2\binom{j+n-1}{n}$。

坏列指 $2^u\mid H_n(p_0)$，其中 $u=\lceil s/2\rceil$。$r=1$ 时充分大的 $s$ 无坏列。若 $r>1$，令 $w=1+\lfloor(u-V-1)/(r-1)\rfloor$。若坏点占有至少 $r$ 个模 $2^w$ 不同类，取这 $r$ 点作 Lagrange 插值。每个插值分母的赋值至多 $(r-1)(w-1)$，故多项式的每个系数的赋值大于 $V$，矛盾。因 $w\le\ell$ 且 $d$ 奇，坏列的比例为 $O_r(2^{-w})$。

好列上最高次系数的既约分母为 $2^{s'}$，$s/2\le s'\le s$。列长度 $R\asymp H/2^\ell$，满足 $2^s/R\ll X^{-c/2}$。对相位多项式作 $n-1$ 次差，逐次 Cauchy，归一化指数和绝对值的 $2^{n-1}$ 次方至多为
$$
 O_n\!\left(R^{-(n-1)}\sum_{|h_i|<R}
 \min\left(1,\frac{1}{R\|n!\alpha_n h_1\cdots h_{n-1}\|}\right)\right)
$$
其中 $\alpha_n$ 为最高次系数，分母为零时最小值取 1。非零频率的每项 $\le 2^s/R$。零频率必有一个 $h_i$ 被 $2^{\lceil(s'-v_2(n!))/(n-1)\rceil}$ 整除，含零的情况也在其中。这些项的比例为 $O_n(2^{-c_n s}+1/R)$，其中 $c_n>0$。加上坏列并缩小 $\epsilon$ 得 (1)。整个估计没有 $H^{o(1)}$ 的额外损失。

取 $Q=\lceil(\log X)^{D+1}\rceil$。对 $1\le j<Q$，$j\Phi$ 的有限部分约去二幂后精度仍至少为 $t-\log_2Q$。用 (1)，加大 $C_D$，各非零 Fourier 项的和均为 $O(H/Q^2)$。Fejér 核 $Q^{-1}|\sum_{0\le i<Q}e(iu)|^2$ 在 $\|u\|\le 1/(2Q)$ 上至少为 $4Q/\pi^2$。故以任意 $\beta$ 为中心的这条短弧包含至多 $O(H/Q)$ 个 $y$。其数量小于 $|\mathcal Y|/2$，得 (2)。

**用途与边界。** 任意稠密度达到负对数幂的真实单位行子集都适用 (2)，包括在已知相位后选取的子集。它单独只排除高二幂部分造成的相位集中。有限多个固定素数的一般分母、低阶相容性和精确取整使用 HYBRID。
