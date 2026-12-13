# 交换一侧因子，能把所有尺度的标签分开

[负逆对偶](farey.md) · [异侧标记的三项比较](lines.md)

**最有用的变化**　两侧同时交换给出负逆元。只交换右侧，得到一个只由两枚素数标签决定的坐标。所有尺度都能用这同一坐标编码。把原坐标的质量误计成标签的部分，还能给出独立上界。以下用互素有序分拆、$t=6/7$、$w=ht$ 和 $g_L(U,V)=U$，记 $B=B_1(g_L,w)$。沿用前两页的定义。

## 1　两个坐标与一个精确恒等式

在 $a=du,\ b=pv,\ a+b=N$ 上，取 $\kappa_d(a)\kappa_p(b)>0$ 的有序素数标签。它们互异且 $d^2+p^2\le N$。在模 $N$ 单位中写

$$
x=u/p,\qquad z=-p/d=u/v,\qquad \sigma x=-x^{-1}.
$$

原位置、交换右侧、交换左侧、交换两侧分别得到 $x,z,\sigma z,\sigma x$。给格子 $(x,z)$ 记权 $W(x,z)=\kappa_d(a)\kappa_p(b)w^K$。每格至多一个四元组。若 $z=z'$，则 $N\mid dp'-d'p$ 而绝对值小于 $N$，互素性给出 $(d,p)=(d',p')$。再由 $u\equiv px,\ v\equiv-dx\bmod N$ 恢复正整数解。

甚至取负逆后，标签轨道仍互不重叠。若 $z=\sigma z'$，则

$$
N\mid dd'+pp',\qquad 0<dd'+pp'\le\sqrt{(d^2+p^2)(d'^2+p'^2)}\le N.
$$

只能向量相等且 $d^2+p^2=N$，此时为固定点。因而可按右标签 $p$ 同时给所有尺度分区。

令 $R(x)=\sum_z W(x,z)$，$C(z)=\sum_x W(x,z)$。负逆页用 $\gamma$ 对两侧各平均一次，故其质量 $J$ 满足 $4J=(I+\sigma)(R+C)$，其中 $(\sigma R)(x)=R(\sigma x)$。令 $A_p(Y)$ 为 $d,p\le Y$、$d^2+p^2\le N$ 的所有候选标签轨道 $\{z,\sigma z\}$ 之并，固定点只收一次。限定 $d,p\in\mathcal P_N,\ d\ne p$。对 $p\le Y$ 有

$$
 2J(A_p(Y))-R(A_p(Y))=C(A_p(Y))
 =\sum_{a+b=N} w^K\kappa_p(b)\sum_{d\le Y}\kappa_d(a)\ \le\ wB_p(g_L,w).
$$

内和只计素数。$Y=\sqrt N$ 时最后一步取等。这里的集合求和与三项比较用的是同一个 $N$。**负逆的真收益是同时分离不同的斜率，尚未说明它们各有多少质量。**

## 2　原位置落入标签区的质量很小

令 $A(Y)=\bigcup_p A_p(Y)$。对 $Y<\sqrt{N/2}$、$0<w\le1/2$，有

$$
R(A(Y))\ll w^2Y^2(1+\log Y)^2.
$$

证明从给定 $x=-p/d$ 反查所有落到它的原标签 $(r,s)$。写 $ru+sv=N$，$v\equiv-rx,\ u\equiv sx$。故

$$
dv=rp+kN,\quad du=-sp+\ell N,\quad r\ell+sk=d,\qquad k\ge0,\quad\ell\ge1 .
$$

- 若 $k=0$，则 $r=d,v=p$。可标记性强制 $s^2\le sp$，故 $s\le p$。由 $sp\equiv N\bmod d$，每对 $(d,p)$ 至多有 $Y/d+1$ 项。
- 若 $k\ge1$，按 $D/2<d\le D$ 分段。$(r,s,\ell,k)$ 一旦给定就决定素数 $d$，且 $r<d$，所以 $p\equiv-kN/r\bmod d$，候选数至多 $2Y/D+1$。四元组数至多 $(\sum_{r\le D}\lfloor D/r\rfloor)^2\ll D^2(1+\log D)^2$。逐段求和得所需计数界。
- 负逆点满足 $\sigma z_{d,p}=-z_{p,d}$，由左右对称 $R(-x)=R(x)$。每格 $\kappa_r(a)\kappa_s(b)w^K\le w^2$，因为 $K\ge\kappa_r(a)+\kappa_s(b)$ 且 $m w^{m-1}\le1$ 对正整数 $m$ 成立。

于是取任意固定 $0<\theta<1/2$，$Y=N^\theta$，得到直接面向第三项的上界

$$
D_-(g_L,w)
\le\sum_{p\le Y}\left(\frac Bp-\frac{2J(A_p(Y))}{w}\right)_+
 +O\!\left(wY^2(1+\log Y)^2\right)+B\sum_{p>Y}\frac1p .
$$

各素数和均限于 $\mathcal P_N$。最后两项合计为 $o(LB)$。[Mertens 第二定理](https://www.ma.imperial.ac.uk/~bin06/M34PM16-Analytic-Number-Theory/2014/m3pm16l13.pdf#page=2) 给出尾和 $O_\theta(1)$，并给出 $\sum_{n\le N}\Omega(n)\ll N\log\log N$，后者只须按素数幂倍数计数。将 $\varphi(N)/N$ 的乘积分在 $\log N$ 两侧，用同一定理处理小素数、大素因子个数至多 $\log N/\log\log N$，得 $\varphi(N)\gg N/\log\log N$。去掉 $K>C_0(\log\log N)^2$ 的少数样本及[左侧为素数的样本](https://www.math.auckland.ac.nz/class714/08-lect05.pdf#page=1)，取充分大常数 $C_0$，仍有 $\gg N/\log\log N$ 个样本满足 $U\ge1$。所以 $B\ge N^{1-o(1)}$。这里给出的是粗下界，离控制主项仍有距离。

## 3　跨尺度还有一个只控制差的工具

每个标签 $z$ 在原坐标上对应一个 Farey 区间 $I_z$。由 [Stern–Brocot 细分](../SOURCES.md#m4)，这些区间相离或嵌套。按中项把区间切为 $u<v$、$u>v$ 两个子区间，取单位点指示函数 $1_-,1_+$ 和点数 $m_-,m_+$。只取两边非空的列，归一化为

$$
h_z=\sqrt{\frac{m_-m_+}{m_-+m_+}}\left(\frac{1_-}{m_-}-\frac{1_+}{m_+}\right).
$$

不同列严格正交，因为大区间上的函数在小区间上为常数，小区间的函数和为零。对同一读数 $f(x)$，全尺度有 $\sum_z|\langle h_z,f\rangle|^2\le\|f\|_2^2$。对随标签改变的误差矩阵 $E$，把它分解成秩一奇异分量并对每个分量用 Cauchy 不等式就得 $\sum_z|\langle h_z,E_{\cdot z}\rangle|\le\sum_i s_i(E)$，其中 $s_i$ 为奇异值。

**否定边界。** 给每列加任意 $c_z1_{I_z}$，这些差完全不变。且同标签可以极度拥堵。例如 $N=2^m$ 时，$3u+5v=N$ 有 $N/30+O(1)$ 个奇数 $u,v>1$ 的解，均可标记 3 与 5，因为 $u$ 有奇素因子、$v$ 为奇数且不被 3 整除。全部落在同一标签 $z=-5/3$。不能由无碰撞编码直接推出第三项。下一步要找的是控制列均值的独立算术估计，或者让它与相邻尺度的差发生定量联系。
