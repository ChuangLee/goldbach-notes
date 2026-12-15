# X53　均方趋零时，半区延拓仍可在两段不同素数的乘积上失败

[推过] 接 [HARMONIC](HARMONIC.md) 与 [DOUBLE](DOUBLE.md)。令 $B\to\infty$，$L=\log B,\ t=\log L$。
存在处处正的完全乘法函数 $f=f_B$，使
$$
 E=\sum_{n\le B}(f(n)-1)^2
 \sim B\,\frac{(\log t)^2}{4t}=o(B).
$$
还存在两个预先指定的不同素数区间 $P,Q$，其中每个乘积 $pq$ 均为 $B<pq\le2B$ 的奇平方自由合数，且
$$
 |P||Q|\asymp B/L^2,\qquad
 \frac{\sum_{p\in P,q\in Q}(f(pq)-1)^2}{E}\longrightarrow\infty . \tag{1}
$$
每个格子的贡献同阶，去掉其中任意 $o(B/L^2)$ 项后结论仍成立。$n\le2B$ 的全部素点权都小于 $\sqrt L$。因此，仅把半区假设换成 $E=o(B)$，即使只保留上半段奇平方自由合数，延拓的统一常数也不存在。

## 1　方向与定价

取 $w=w(t)\to\infty,\ w=o(\log t)$，例如 $w=\sqrt{\log t}$。令
$$
 A=\tfrac12\log t-\log\log t+w,\qquad
 \beta=A/t,\qquad D=A^2/t,\qquad \eta=e^{-w/2}.
$$
则 $A\sim\frac12\log t$，$D\sim(\log t)^2/(4t)$，且
$$
 \eta D e^A=o(1),\qquad \eta^2 D e^{2A}\sim e^w/4\to\infty .
$$

第一步只用 [HARMONIC 第 4 节](HARMONIC.md) 中使两种平均拉开差距的完全加性方向，取正指数
$$
 h(n)=n^{A/L}\exp(-\beta\Omega(n)).
$$
下节证明
$$
 \frac1B\sum_{n\le B}(h(n)-1)^2\sim D,\qquad
 \frac1{\lfloor X\rfloor}\sum_{n\le X} h(n)^2=(1+o(1))e^{-A}
 \quad (X\asymp\sqrt B). \tag{2}
$$
同一函数在整段近一，在平方根前缀的平方平均却只有 $e^{-A}$。

取
$$
 P=\{p\text{ 素}:1.02\sqrt B<p<1.07\sqrt B\},\qquad
 Q=\{q\text{ 素}:1.12\sqrt B<q<1.20\sqrt B\}.
$$
由素数定理，两段大小均为 $\asymp\sqrt B/L$。令 $f$ 的素点值与 $h$ 相同，仅在两段中改为
$$
 f(r)^2=\frac{\eta rD e^A}{|R|}\qquad(r\in R,\ R=P\text{ 或 }Q),
 \qquad f(r)>0 .
$$
取完全乘法延拓。改权的平方大小是 $\asymp\eta D e^A L$，趋于无穷且为 $o(L)$，其余 $r\le 2B$ 的素点权至多 $e^{A+O(A/L)}=o(\sqrt L)$。

下半区每个受影响的地址唯一写为 $rm$，$r\in P\cup Q$，$m\le B/r$。故这些地址的新平方和按 (2) 至多
$$
 \sum_{R=P,Q}\sum_{r\in R}
 \frac{\eta r D e^A}{|R|}\,(1+o(1))\frac B r e^{-A}
 \ll\eta D B.
$$
这些地址数为 $O(B/L)$，旧平方和为 $O(B/L)$，因为 $h(r)^2\ll e^A$。所以改前改后的平方误差之差为 $o(DB)$，得 $E\sim D B$。

上半区每个横跨两段的 $pq$ 都满足 $f(pq)^2\asymp(\eta D e^A L)^2\to\infty$。唯一分解保证不同格子互异，故
$$
 \sum_{p\in P,q\in Q}(f(pq)-1)^2
 \asymp B \eta^2 D^2 e^{2A},\qquad
 \frac{\sum_{p\in P,q\in Q}(f(pq)-1)^2}{E}
 \asymp e^w .
$$
这给出 (1)。同一构造也可只取一个 $p$ 和一个 $q$，此时去掉素点权上限的结论。若只要一个平方反例，可仅改 $p$ 一点，使 $f(p)^2=\eta pD e^A$，则 $p^2$ 一点即有上述量级。

## 2　直接核出基线的矩

用 $\mathbb E_X$ 表示 $1\le n\le X$ 的均匀平均。对 $X=B$ 或 $X\asymp\sqrt B$，$s=1,2$，下面证明
$$
 \mathbb E_X h(n)^s
 =\exp\left(sA\left(\frac{\log X}{L}-1\right)+\frac{s^2D}{2}+o(D)\right). \tag{3}
$$
取 $y=X^{1/(200A)}$，$\omega_y(n)=\sum_{p\le y}1_{p\mid n}$。对 $s=1,2,4$，令 $b=1-e^{-s\beta}$。需要的截断积是
$$
 \mathbb E_X e^{-s\beta\omega_y(n)}
 =\mathbb E_X\prod_{p\le y}(1-b1_{p\mid n}) .
$$
按 Bonferroni 用相邻的两个阶数夹逼，取最小偶数 $J\ge40A$ 及 $J+1$。可把 $b$ 看成独立抽取该素数的概率。每个平方自由乘积的平均整除误差为 $O(1/X)$，总取整误差 $\ll(1+y)^{J+1}/X\ll X^{-1/2}$。独立余项至多
$$
 \sum_{j>J}\frac{(b\sum_{p\le y}1/p)^j}{j!}
 \ll e^{-40A},
$$
其中 $b\sum1/p\le (4+o(1))A$。上述误差均为 $o(e^{-4A}D)$。故
$$
 \begin{aligned}
 \mathbb E_X e^{-s\beta\omega_y(n)}
 &=\prod_{p\le y}(1-b/p)+o(e^{-4A}D)\\
 &=\exp(-sA+s^2D/2+o(D)).
 \end{aligned} \tag{4}
$$
最后一步用 Mertens 估计 $\sum_{p\le y}1/p=t+O(1+\log A)$，
$b=s\beta-s^2\beta^2/2+O(\beta^3)$，以及 $\beta(1+\log A)=o(D)$。

还原重数及未读的大素数。令 $R=\Omega-\omega_y\ge0$。省掉的不同大素因子二阶矩 $\ll(1+\log A)^2$，因为素数倒数和 $O(1+\log A)$，不同素数同时整除的频率至多 $O(1/(pq))$。高次幂 $\sum_{p^a\mid n,\ a\ge2}1$ 的二阶矩 $O(1)$，异底数部分用 $(\sum_{p,a\ge2}p^{-a})^2$，同底数用 $\sum_{p,a\ge2}2a/p^a$ 即可。故
$$
 \mathbb E_X R^2\ll(1+\log A)^2.
$$
用 $1-e^{-s\beta R}\le s\beta R$、Cauchy 及 (4) 的 $2s$ 阶，$s=1,2$ 时由 $\omega_y$ 换为 $\Omega$ 的平均绝对代价为
$$
 \ll\beta(1+\log A)e^{-sA}=o(D e^{-sA}).
$$
最后把 $(n/X)^{sA/L}$ 插回，因 $1-(n/X)^{sA/L}\le(sA/L)\log(X/n)$，且 $\mathbb E_X\log^2(X/n)=O(1)$，同一 Cauchy 给平均代价 $O((A/L)e^{-sA})=o(D e^{-sA})$。乘上 $X^{sA/L}$ 即 (3)。

取 $X=B$，二阶与一阶均值分别为 $1+2D+o(D)$、$1+D/2+o(D)$，相减得 (2) 第一式。$X\asymp\sqrt B$ 时二阶指数为 $-A+o(1)$，给第二式。

## 3　尺度边界

这个族给出失败的上界。已验证的充分范围见 [HARMONIC 第 6 节](HARMONIC.md)，其中保留了由非负权回到全实权的符号处理。两者间的开放问题是能否在 $E/B$ 低于 $(\log t)^2/(4t)$ 的固定比例时排除这种双点放大。
