# T13 · 被删格子的双侧预算与稀释检验

2026-12-09。**[猜想／证明草稿]** 记号沿用 T12。以下给出逐个大偶数的上筛估计，以及它对分格判据的推论。用到的长窗素数乘积进展估计、行列边际界标为 [依赖预印本: Cheng Huang，式 (11)、§7.1]。稀释部分另用 [依赖预印本: Droll，§10 及其权的支撑]。[T12 定义](T12-semiprime-covariance.md) · [Huang 原文](https://zenodo.org/records/24861575/files/goldbach-preprint-v1.0.pdf#page=15) · [Droll §10](https://doi.org/10.5281/zenodo.24664004)

## 1　固定一列，给真正的四素数计数作上界

设 $H=\#J,\ L=\log N,\ Q_N=\mathfrak S(N)H/L^2$，$J=[\lceil N/3\rceil,\lfloor2N/3\rfloor]\cap\mathbb Z$。先固定分格数 $b\ge4$，令 $N$ 充分大，起点可依赖 $b$。文中 $O$ 的主项常数可取与 $b$ 无关，$o_b$ 则先固定 $b$。给定 $i,j<b$，记

$$
k=b-j,\quad \delta=k/(3b),\qquad z=N^{\delta/20},\qquad D=N^{\delta/2}.
$$

令 $f_i(u)$ 为 $u\in J,\ (u,N)=1,\ u=rx$ 的指示，其中 $r,x$ 为素数，$r>N^{1/6}$ 在格 $i$，$r<x$。对固定 $b$，$r<N^{1/2-1/(3b)}$ 使得 $x>r$ 自动成立。按 $r$ 求和，素数上界与 Mertens 公式给

$$
m_i:=\sum_u f_i(u)\ll \frac H L\sum_{r\in i}\frac1r\ll \frac H{bL}.
\tag{1}
$$

这里及以下倒数和只取素数，各格指数至少 $1/6$。故倒数质量的主项至多 $2/b$，固定 $b$ 后可把余项也吸收到绝对常数中。即使某格没有实际表示，(1) 也适用。

对素数 $s$ 在格 $j$、$s\nmid N$，保留 $s\mid N-u$。若 $y=(N-u)/s$ 是所需素数，则 $y>z$。只将 $y$ 筛到 $z$ 得到其上界。对平方自由 $d\le D$，只用 $\ell\le z,\ell\nmid N$ 的因子。因 $z<s$，有

$$
d\mid y,\ s\mid N-u\ \Longleftrightarrow\ u\equiv N\pmod{sd},\qquad
sd\le N^{1/2-\delta/2}.
$$

在 $f_i$ 上该项主质量为 $m_i/((s-1)\varphi(d))$。式 (11) 以所有位置的物理质量作主项，已经计入去非单位的误差。这里 $\ell\mid N$ 自动不能除 $y$，且两个真素因子均超过 $z$。对 $s,d$ 求和的进展误差为 $O_{b,A}(N/L^A)$，任取固定 $A$。这是对同一个 $N$ 的模数平均。每个 $sd$ 只有一个大于 $z$ 的素因子 $s$，上筛权绝对值至多 1。即使用除数权计重，也在 (11) 的范围。单调的端点用定理中的区间最大值。[Huang 式 (11) 与证明](https://zenodo.org/records/24861575/files/goldbach-preprint-v1.0.pdf#page=15)

一维上筛的参数 $\log D/\log z=10$ 固定。局部密度为 $1/(\ell-1)$，删去 $\ell\mid N$ 只减小筛维数的上界常数，Mertens 乘积给

$$
\prod_{\ell\le z,\ \ell\nmid N}\left(1-\frac1{\ell-1}\right)
\ll \frac{\mathfrak S(N)}{\log z}.
$$

将上筛作用于这些非负项，合并 (1) 与 $\sum_{s\in j}1/(s-1)\ll1/b$，得到

$$
 H_{ij}\ll m_i\,\frac{\mathfrak S(N)}{\log z}\sum_{s\in j}\frac1{s-1}
       +O_{b,A}(N/L^A)
 \ll \frac{Q_N}{b(b-j)}+O_{b,A}(N/L^A).
\tag{2}
$$

交换两端还可把 $b-j$ 换成 $\max(b-i,b-j)$。上筛在这里有效，是因为目标是限制丢弃掉的真实表示能有多少。[线性筛函数及上下筛权](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)

## 2　有符号缺额离全表恒等式有多远

Huang §7.1 的逐小素因子边际界给 $A_i,B_i\ll Q_N/b$，包括最后一格。最后一行或列的真实质量至多 $A_b+B_b$。余下每列至多丢弃三格。对 (2) 求和，再取 $N$ 足够大以吸收固定 $b$ 的余项，得

$$
\sum_{(i,j)\notin\mathcal G_b}H_{ij}
\ll Q_N\left(\frac1b+\sum_{k=1}^{b-1}\frac{1}{bk}\right)
\ll Q_N\frac{\log(2b)}b .
\tag{3}
$$

对于独立预测，末行列仍至多 $A_b+B_b$。其余用每行被删的三列边际和 $\ll Q_N/b$ 以及 $\sum_i A_i/C\le1$，得到 $P_{\rm out}:=\sum_{\rm out} A_iB_j/C\ll Q_N/b$。两项均非负。精确恒等式 $D_b+D_b^{\rm out}=M_*-T_{11}$ 遂给

$$
-O\left(Q_N\frac{\log(2b)}b\right)\le D_b^{\rm out}\le O(Q_N/b),\qquad
D_b=M_*-T_{11}+O\left(Q_N\frac{\log(2b)}b\right).
\tag{4}
$$

由 $M_*\gg Q_N$，对任意 $\epsilon>0$，可先选 $b_0(\epsilon)$，对每个固定 $b\ge b_0$、所有 $N\ge N_0(b,\epsilon)$，有 $\lvert D_b/M_*-(1-T_{11}/M_*)\rvert\le\epsilon$。特别地，

$$
\lim_{b\to\infty}\ \limsup_{\substack{N\to\infty\\2\mid N}}D_b/M_*
=1-\liminf_{\substack{N\to\infty\\2\mid N}}T_{11}/M_* .
\tag{5}
$$

若逐点 $T_{11}\ge(1/2+\epsilon)M_*$，足够细格上的 (D) 就成立。若 $T_{11}=0$ 沿无穷多个目标出现，则在这些目标上 $D_b/M_*\ge1-\epsilon$。原 (D) 只量化一个合格的固定 $b$，(5) 讨论的是依次取的两个极限。T12 已用 $D_b^{\rm out}\le M_*/4$ 得到 (D) 推出 $T_{11}\ge M_*/4$ 的方向。[T12 §§1–2](T12-semiprime-covariance.md)

## 3　稀释完整端点

令 $w'(p)=w_N(p)/\log p$。在类型表中给真素数端点权 $w'$，给真实半素数端点权 1，两端相乘。Droll 的具体构造只在两个端点同为素数的互补边上修改 $\Lambda_1$，且每条这样的边两端权积为零。包括对角在内的样本删法与 T12 一致。记 $t=T_{11}$，对 $C'=C-t>0$ 精确有

$$
T'_{11}=0,\quad C'=C-t,\quad U'=U-t,\quad V'=V-t,\quad
H'_{ij}=H_{ij},\quad A'_i=A_i,\quad B'_j=B_j,
$$
$$
D'_b=D_b+\left(\frac1{C-t}-\frac1C\right)\sum_{\mathcal G_b}A_iB_j,\qquad
M'_*=\frac{(U-t)(V-t)}{C-t}.
\tag{6}
$$

还可在**无穷多个目标**上判定这次稀释的后果。任选一个固定正宽区间 $I\Subset(1/6,1/2)$，令 $d(I)=\int_I dt/[t(1-t)]$。仿 T12 §3，在 $X<N\le2X$ 对「第一端素数、第二端小因子在 $I$ 的真半素数」求和。固定物理子区间长 $\ell X$ 时，两端数目分别为 $(\ell+o(1))X/\log X$ 与 $(\ell\,d(I)+o(1))X/\log X$。矩形逼近的面积为 $1/2$，恢复指数格端点的误差趋零。第一端素数 $\asymp X$，第二端的两个素因子均为 $o(X)$，故没有非互素损失。只取这一格已给

$$
\sum_{\substack{X<N\le2X\\2\mid N}}T_{12}(N)\ \ge\
(d(I)+o(1))\frac{X^2}{2\log^2 X},\qquad
\sum_{\substack{X<N\le2X\\2\mid N}}Q_N\sim\frac{X^2}{2\log^2 X}.
$$

每个充分大的倍增段都有 $N$ 使 $T_{12}=T_{21}\ge d(I)Q_N/2$。对这些 $N$，$C'\le C\ll Q_N$，故 $M'_*=T_{12}^2/C'\gg Q_N$。又 $\sum A_i,\sum B_j\le C'$，§2 对 $P_{\rm out}$ 的上界仍适用。于是 $D'_b=M'_*-(D'_b)^{\rm out}\ge M'_* - O(Q_N/b)>M'_*/2$，只须先固定足够大的 $b$。这给出稀释版 (D) 无穷多个失败目标。没有逐目标假设某个未知的混合边际下界。[Droll 权的逐点支撑](../notes/08-mixed-level.md) · [T12 的矩形面积及奇异级数平均](T12-semiprime-covariance.md)

## 4　稀释四个素因子

另一种实验在真四元组上乘 $w'(r)w'(x)w'(s)w'(y)$，所得格数记 $\widetilde H_{ij}$。它与 (6) 的端点操作不同。若某因子 $p$ 被改变，则 $N^{1/6}<p<N^{5/6}$，且 $p,N-p$ 均素。在 $p\asymp P$ 的每个倍增档，对整数 $p$ 的两个线性式作二维上筛，得该档至多 $\ll\mathfrak S(N)P/\log^2 P$ 个。总共 $O(L)$ 档且 $\log P\asymp L$，故

$$
\sum_{\substack{p\ {\rm 被改}\\N^{1/6}<p<N^{5/6}}}\frac1p\ll \mathfrak S(N)/L.
$$

固定这样的 $p$ 在某一端，令该端为 $pm$。在长度 $\asymp N/p$ 的区间内，$m$ 是粗素数，$N-pm$ 也 $N^{1/6}$ 粗。对 $m,N-pm$ 两式上筛至 $(N/p)^{1/100}$，得到 $\ll Q_N/p$ 个。这里 $\log(N/p)\ge L/6$。上述两次上筛的局部计算相同，一般奇素数有两个禁类，除 $N$ 的素数有一个，额外的系数素数 $p\nmid N$ 至多改变因子 $(p-1)/(p-2)$。对长度 $T$ 的整区间，各平方自由模数的端点误差 $\ll 2^{\omega(d)}$，取固定小幂筛水平即可吸收。每个端点的有序分解 $r<x,s<y$ 唯一，且 $0\le w'\le2$。按四个位置取并，

$$
\sum_{i,j=1}^b \lvert\widetilde H_{ij}-H_{ij}\rvert
\ll Q_N\,\mathfrak S(N)/L=o(Q_N).
\tag{7}
$$

最后一步可用 Mertens 界 $\mathfrak S(N)\ll\log\log(3N)$，例如把素因子按 $\ell\le\log N$ 与 $\ell>\log N$ 分开。式 (7) 与 (6) 合起来说明四因子计数可以稳定，完整素数端点的配对却能全部消失。比较 (D) 时必须重算真实边际和分母。[二维上筛的一般形式，引理 3.2](https://doi.org/10.1112/jlms.12663) · [Droll §10](https://doi.org/10.5281/zenodo.24664004)
