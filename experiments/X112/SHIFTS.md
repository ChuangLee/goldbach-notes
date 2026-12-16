# [B] X112 · 预先指定稀疏位移，缺口迫出正比例异常

[推过] 长闭游给出的数在相对 $1+o(1)$ 内等于最坏一个盒子的归一化算子范数。确实，迹是奇异值的 $2k$ 次幂之和，全部盒、中心和奇异值的总个数为 $X^{O(1)}$，$k=(\log X)^2$。优点是每个变量只出现两次。一个偏高的整档即使权重趋零也会主导它。

可改成只共用一个 q 的两条边。对同一批地址，挑选位移的权限很大。**对每个 N，可以根据已知信息任意选择下述位置。即便选得最不利于发现缺口，缺口仍迫使正比例位置对同时过量。** 故上界只要在一种布置中对几乎所有位置对成立，例外可以随 N 变化。

## 1　读数

沿用 [GRID §3](GRID.md) 的盒 $Q_U,V_U$ 及 $S_N$。令 $X\le N\le2X$ 偶，$L=\log X,\ D=S_N/L$。略去 $a_U b_U<N/L^4$ 的盒，$a_U=|Q_U|,\ b_U=|V_U|$。$Y_U$ 为 v 原区间的整数数目。取
$$
 b'_U=\max(b_U,Y_U/(2L)),\qquad B'=\sum_U a_U b'_U.
$$
略去的总边数 $O(N/L^3)$。除 $O(1)$ 个顶档外，整个 v 区间在 U 以上，光是其中素数就有至少 $Y_U/(2L)$ 个。因此加垫只花 $O(N/L^2)$ 容量，$B'\asymp N/L$。设
$$
 f_{U,q}(v)=1_{v\in V_U}1_{\mathbb P}(N-qv),\qquad
 Z_N(h)=\frac1{D^2B'}\sum_U\frac{Y_U}{b'_U}
       \sum_{q\in Q_U,v\in\mathbb Z} f_{U,q}(v) f_{U,q}(v+h).
$$
这是 q、$N-qv$、$N-q(v+h)$ 的三素数读数，v 和 $v+h$ 都是粗数。设 $m_\ell=1$ 若 $\ell\mid N$，否则取 2，令
$$
 K_N(h)=\prod_{\ell}
 \left(1+\frac{m_\ell(\ell 1_{\ell\mid h}-1)}
 {(\ell-m_\ell)(\ell-1)}\right)\quad(h\ne0).
$$
在单位类 q 上取平均，v 需避开 $0,N/q$ 共 $m_\ell$ 类。若 $\ell\mid h$，第二点重复限制。否则两禁集交的平均大小为 $m_\ell(m_\ell-1)/(\ell-1)$。除以单点通过率的平方正好得此乘积。它只定标相关性，局部模型不承担实际计数的证明。

取
$$
 H=\lceil L^2\log L\rceil,\quad w=L/\log L,\quad M=\prod_{\ell\le w}\ell.
$$
为 $1\le i\le H$ 各选整数 $0\le r_i\le X^{.49}$ 且 $r_i\equiv i\bmod M$。若 N 的中央段缺口成立，则有绝对 $c>0$ 使至少 $cH^2$ 个有序对 $i\ne j$ 满足
$$
                    Z_N(r_i-r_j)>1.30K_N(r_i-r_j).                 \tag{1}
$$
可以取 $r_i=i$，也可以取 $r_i=i+Mi\lfloor X^{.48}/(HM)\rfloor$，此时全部非零位移都在幂长尺度。还允许逐点独立挪动 M 的倍数，所有布置共用同一结论。

## 2　机制

令 $E=\sum_{U,q,v}f_{U,q}(v)$。无表示时 GRID §3 给 $E/(DB')\ge1.20-o(1)$。固定 U、q，用 $\sum_i f(v+r_i)$ 的支撑长不超过 $Y_U+X^{.49}$ 作 Cauchy。再对各档及 q 用一次 Cauchy，得
$$
 \frac1{H^2}\sum_{i,j} Z_N(r_i-r_j)
 \ge (1-o(1))\left(\frac{E}{DB'}\right)^2.
$$
这里所有 $Y_U\gg\sqrt X$。固定 v 上筛 q 与 $N-qv$ 即得 $E\ll DB'$，所以对角贡献 $Z_N(0)/H\ll L/(DH)=o(1)$。

**对非零 h 的一致控制。** 有
$$
 Z_N(h)+K_N(h)\ll R(h)=\prod_{\ell\mid h}(1+C/\ell).
$$
先上筛 $v,v+h$ 至 U 以下的一小固定幂，再固定它们上筛 $q,N-qv,N-q(v+h)$ 至 U 以下的一小固定幂，均用 [Ford 定理 2.4](https://ford126.web.illinois.edu/sieve2023.pdf#page=18)。第一步通常删两类，$\ell\mid h$ 时删一类。第二步因 v、$v+h$ 粗，通常删三类，$\ell\mid N$ 可少两类，由 $S_N^2$ 支付，$\ell\mid h$ 至多少一类额外损失。2、3 可直接跳过。区间筛余项按每模数 $O(3^{\omega(d)})$，取足够小的固定幂即省幂。每档配对总数 $\ll Y_U U S_N^2R(h)/L^5$，乘上 $Y_U/b'_U\le2L$ 再求和即得。单边上界同理。

**所有布置共享小素数型。** 对 $0<|h|\le X$ 一致有 $\sum_{\ell\mid h,\ell>w}1/\ell=o(1)$，从 w 至 L 用 Mertens，超过 L 用素因子个数。故对 $h=r_i-r_j$，有 $R(h)\sim R(i-j)$，$K_N(h)=(1+o(1))K_N(i-j)$，零因子也完全一致。非对角位置对上
$$
 \mathbb E R(i-j)^2=O(1),\qquad \mathbb E K_N(i-j)=1+o(1).
$$
第一式将乘积展开，$\Pr(d\mid i-j)\ll1/d$，得到收敛欧拉积。第二式先截到固定小素数，按中国剩余定理各局部平均等于 1。尾部对数相对偏差的绝对值由 $O(\sum_{\ell>T}(\ell^{-2}+\ell^{-1}1_{\ell\mid i-j}))$ 控制，均值 $O(1/T)$，配合二阶界去截断。两式均对 N 一致。

因此 Z 的均值至少为 $1.20^2-o(1)$，二阶均值有界，$1.30K$ 的均值只有 $1.30+o(1)$。Cauchy 即给 (1)。

## 3　去留

[Matomäki–Radziwiłł–Tao，定理 1.3](https://arxiv.org/pdf/1707.01315#page=8) 控制长范围内几乎所有实际素数差的普通二点平均。这里实际差为 $qh$，还指定了同一模 q 的类和两个粗商，缺的正是携带这些条件的上界。相对 X102 TRACE 的邻近斜率，这里动的是粗商，保持同一 q，且可任意指定上述稀疏远距离。所需输入仍是开放问题。
