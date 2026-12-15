# X53　什么时候前半段的误差足以控制上半段

[B]　[推过，待独立复核]　这条问题从一组反例中抽出。记
$$
 L=\log B,\qquad t=\log L,\qquad E(f)=\sum_{n\le B}(f(n)-1)^2,\qquad
 \mathcal C=\{n\le2B:n\text{ 合数}\}.
$$
$B$ 为充分大的整数，$K>0$ 固定。对 $0<T\le K\log t$，定义
$$
 \mathcal A(B,T)=
  \sup_{\substack{f:\mathbb N\to\mathbb R\ {\rm 完全乘法}\\
                   0<E(f)\le BT^2/t}}
  \frac{\sum_{n\in\mathcal C}(f(n)-1)^2}{E(f)}.
$$
则一致有
$$
 \boxed{\qquad \mathcal A(B,T)\asymp_K 1+\frac{\exp(2T)}t.\qquad} \tag{1}
$$
只数 $B<n\le2B$ 的奇平方自由合数也成立。下界只需正值函数。故在 $T=\frac12\log t+O(1)$ 以内传递有界，超过这个中心一个趋于无穷的量就能造成任意大的放大。超过 $K\log t$ 的发散结论由单调性给出，双边估值只在所列范围内使用。

证明中最重要的区分是把对数位移的预算与异常素因子上的实测预算拆开。若两处都付完整的 $E$，只能对付 $T\le\frac12\log t-\log\log t+O(1)$。

## 1　把不受界的素点值拆开

先取正值函数 $f$，$\sigma^2=E(f)/B$，$T_0=\sigma\sqrt t\le T$，$z_p=\log f(p)$。以下和式的 $p$ 限于 $p\le B$。我们先推一个局部结论，常数绝对。只要 $\sigma$ 比一个绝对小常数小，就可以写
$$
 z_p=a\log p+r_p,\qquad
 a^2+U\ll\sigma^2,\qquad U=\sum_p\frac{\min(1,r_p^2)}p . \tag{2}
$$
固定充分小的绝对常数 $\delta>0$，令 $\mathcal R=\{p:|r_p|>\delta\}$，$b_p=r_p 1_{p\notin\mathcal R}$，
$$
 g(n)=a\log n+\sum_p b_p v_p(n),\qquad
 A_x=a\log x+\mu_x,\qquad
 \mu_x=\sum_{p\le x} b_p/(p-1).
$$
在 $\mathcal R$ 之外的整数（无这些素因子的整数）上，$n\le B$ 时 $\log f(n)=g(n)$。同时
$$
 \mathbb E_B g^2\ll\sigma^2,\qquad |A_B|\ll\sigma,\qquad |a|L\ll\sigma\sqrt t ,
 \tag{3}
$$
其中 $\mathbb E_x$ 表示 $[1,\lfloor x\rfloor]$ 均匀平均。下面证明这一步，避免给零点或极大值取不受控的线性近似。

### 1.1　三个基本估计

任意实系数 $b_p$，$\sum b_p^2/p\le U$，$d^2=a^2+U$。由 [HARMONIC §1](HARMONIC.md) 的均值公式及正向 Turán–Kubilius，
$$
 \mathbb E_x|g-A_x|^2\ll d^2\quad (x\ge1).
 \tag{4}
$$
尾部幂把 $\sum_{p^j\le x} b_p/p^j$ 补至 $\mu_x$ 的误差为 $O(\sqrt U)$，由几何级数和 Cauchy 即得。若 $|b_p|\le\delta\le1$，则还有
$$
 \mathbb E_x|g-A_x|^4\ll d^4+\delta^2 U\quad(x\ge1). \tag{5}
$$
给出一个直接验证。$\log(n/x)$ 所有固定阶绝对矩一致有界。处理不同素因子时，对 $p\le x^{1/8}$ 的 $1_{p\mid n}-1/p$ 展开四次方。与独立 Bernoulli 的差至多 $O(x^{-1}(\sum_{p\le x^{1/8}}|b_p|)^4)\ll U^2$，独立项为 $O(U^2+\delta^2U)$。更大素数每个数最多有八个，四次方由单项四次方之和控制，均值项由该段素数倒数和控制。额外幂次取绝对值，因所有同时整除概率至多相应最小公倍数的倒数，可用独立几何变量 $V_p$（$\mathbb P(V_p\ge j)=p^{-j}$）控制 $\sum |b_p|(V_p-1)_+$ 的四次矩。其均值 $\ll\sqrt U$，方差和 $\ll U$，中心四次矩的单项和 $\ll\delta^2 U$。有界小 $x$ 直接取常数。

记 $H_p=\sum_{B/p<q\le B,\ q\ {\rm 素}}1/q$。每个固定 $j\ge1$ 有
$$
                   \sum_{p\le B}\frac{H_p^j}p\ll_j 1. \tag{6}
$$
对 $p\le\sqrt B$ 用 $H_p\ll(\log p)/L$。其余按 $e^i\le B/p<e^{i+1}$ 分，每段素数倒数和 $\ll1/L$，$H_p\ll1+\log(L/(i+1))$。这是 [HARMONIC (9)](HARMONIC.md) 用过的可积尾。

### 1.2　沿连续幂只需控制一个小邻域

用 $f^\theta,\ 0\le\theta\le1$。每个地址的误差绝对值不增加。令 $a=a(\theta)$ 为
$$
 \sum_p \tanh(\theta z_p-a\log p)\,\log p/p=0
$$
的唯一实根。它连续，初值零。以下暂以 $r_p=\theta z_p-a\log p$、$d^2=a^2+U$ 记当前各量。我们只在 $d$ 充分小（按固定 $\delta$ 取）的邻域内工作。

先由 (4)，$|A_B|\ll d+\sigma$。确实带异常素因子的地址比例至多 $P=\sum_{p\in\mathcal R}1/p\le U/\delta^2$。其余地址中有正比例同时满足 $|f(n)^\theta-1|\le4\sigma$ 与 $|g(n)-A_B|\ll d$。所以 $\mathbb E_B g^2\ll d^2+\sigma^2$，$|a|L\ll\sigma+d\sqrt t$。

若 $p\in\mathcal R$，选择 $n=pm\le B$，$m$ 不含任何异常素因子。此时
$$
                 \theta\log f(pm)=r_p+a\log p+g(m).
$$
除去 $|\mu_B-\mu_{B/p}|>\delta/8$ 的 $p$，(4) 保证对有绝对正比例的 $m$，$|a\log p+g(m)|<\delta/2$，并且 $m$ 无异常因子。这里用 $|A_B|<\delta/8$。这些 $n$ 随 $p$ 不交，各使 $|f(n)^\theta-1|\gg\delta$。被除去的素数由 $|\mu_B-\mu_{B/p}|\le2\sqrt{U H_p}$ 和 (6) 控制。故对任意固定整数 $j\ge2$，
$$
 P\ll_\delta \sigma^2+O_{\delta,j}(U^j).
 \tag{7}
$$
更精确地，$\sigma^2$ 可换为这些带异常因子的整数对均方误差的实际贡献。

在不含异常素因子、$|g|\le1$ 的地址，$|g|\ll|f^\theta-1|$。在 $|g|>1$ 的地址用 (5) 及 $|A_B|\ll d+\sigma$，在其余含异常因子的地址用 (7)（取 $j=2$）。因此
$$
 \mathbb E_B g^2\le C_\delta(\sigma^2+d^4)+C\delta^2 U . \tag{8}
$$
$C$ 与 $\delta$ 无关。由 [HARMONIC (4)](HARMONIC.md) 的 Ruzsa 估计，有 $\lambda^2+\sum_p |b_p+(a-\lambda)\log p|^2/p\ll\mathbb E_Bg^2$。又由选取 $a$ 的方程，
$$
 \left|\sum_p b_p\log p/p\right|\ll
         L(\delta^2\sqrt U+\sqrt P).
$$
这是因为对好点 $|r-\tanh r|\ll\delta^2|r|$，其余点用 $|\tanh|\le1$。在 $\sum(\log p)^2/p\asymp L^2$ 的直线上投影，先得 $L^2|a-\lambda|^2\ll\mathbb E_B g^2+\delta^4U+P$，再得
$$
 d^2\ll\mathbb E_B g^2+\delta^4U+P .
$$
先选小 $\delta$ 吸收 (8) 的绝对常数项，再选小邻域吸收 $O_\delta(d^4)$。由连续性，从零不能走出该邻域，且全程 $d\ll\sigma$。在 $\theta=1$ 得 (2)–(3)。

## 2　每个素数区间都要用同一笔余量

令
$$
 R=B^{-1}\sum_{\substack{n\le B\\\exists p\in\mathcal R,\ p\mid n}}
 (f(n)-1)^2,\qquad 0\le R\le\sigma^2 .
$$
(7) 在终点给 $P\ll R+\sigma^4$。对**任意**素数子集 $I\subset[2,B]$，同时有
$$
 \left|\sum_{p\in I} b_p/(p-1)\right|
       \le\sqrt{(\sigma^2-R)t}+o_K(1). \tag{9}
$$

令 $Y_I=\sum_{p\in I}v_p(n)-\mathbb E_B\sum_{p\in I}v_p(n)$。按 [HARMONIC §3](HARMONIC.md) 协方差的同一展开，把 $W(x)$ 换为 $W_I(x)=\mathbb E_x\sum_{p\in I}v_p$。有
$$
 \mathbb E_B Y_I^2=\sum_{p\in I}1/p+O(1),\qquad
 \mathbb E_B gY_I=\sum_{p\in I} b_p/(p-1)+O(\sigma+|a|\sqrt t).
$$
具体地，$W_I(x)=\sum_{p\in I,p\le x}1/(p-1)+O(1/\log(2x))$，误差对所有 $I$ 一致。抽出 $p^j$ 时重数增量是 $j1_{p\in I}$。$W_I(B/p^j)-W_I(B)$ 的一次与二次绝对矩按 $1/p^j$ 求和皆 $O(1)$，由 (6) 及同一分段对 $1/\log(2B/p)$ 的估计得到，高次幂用平方根切分。$j\ge2$ 的额外重数贡献用几何级数。取系数 $1_{p\in I}$ 时直接求和，取 $b_p$ 时用 Cauchy。由 (5) 的证明还有 $\mathbb E_B Y_I^4\ll t^2$。

删去含异常素因子或 $|g|>\sigma^{1/4}$ 的地址，比例 $O(\sigma^{3/2})$。由 (3)、四阶矩及 Hölder，它们对 $\mathbb E_B gY_I$ 贡献 $O(\sigma\sqrt t\,\sigma^{3/8})$。其余点可换 $g$ 为 $f-1$，代价 $O(\sigma^{1/4}\sigma\sqrt t)$。两者在 $T_0\le K\log t$ 下均为 $o_K(1)$。最后一次 Cauchy 只用 $\sigma^2-R$，得 (9)。单独用无条件的总误差会丢掉这里的 $R$。

## 3　正常部分的指数矩

写 $h(n)=\exp g(n)$。要用两个估计
$$
 \mathbb E_x h^2\ll \exp(2A_x)\quad(1\le x\le2B),\qquad
 \mathbb E_{2B}(h-1)^2\ll \sigma^2. \tag{10}
$$
当 $\sigma\le c t^{-2}$ 时 (1) 上界已有 [HARMONIC §6](HARMONIC.md)。以下只需处理 $c t^{-2}<\sigma\le K\log t/\sqrt t$。常数 $c>0$ 固定。缩小 §1 的 $\delta$ 使 $e^{8\delta}<\sqrt2$。

先估 $Z_x=\sum_{p\le x}b_p(v_p(n)-1/(p-1))$，$b_p$ 在 $p>B$ 延为零。分为 $p\le y=x^{1/t^2}$ 的小段 $Z_s$ 与其余 $Z_m$。对 $1\le |s|\le 8$，
$$
 \mathbb E_x \exp(s Z_s)=1+O_K(\sigma^2). \tag{11}
$$
验证时把 $\prod_{p\le y} e^{s b_p v_p(n)}$ 展成除数和，局部系数 $c(p^i)=e^{s i b_p}-e^{s(i-1)b_p}$。空段直接成立。令 $\alpha=1/(10\log y)$，若 $y\ge2$，
$$
 \sum_{d:P^+(d)\le y}|c(d)|d^{-1+\alpha}
 \le\exp\Big(C\sum_{p\le y}|b_p|/p\Big)\le\exp(O(\sigma\sqrt t)).
$$
用到 $p^\alpha\le e^{1/10}$ 及 $e^{8\delta} e^{1/10}<2$。故以 $1/d$ 代替取整频率的总误差经中心化仍为 $O_K(e^{-t^2/10}t^{O_K(1)})$。所得 Euler 乘积恰为独立几何变量下的相同中心化指数矩，其对数由二阶展开为 $O(\sum b_p^2/p)=O(\sigma^2)$。得 (11)。

中段有 $\sum_{y<p\le x}1/p\ll1+\log t$，即使 $y<2$ 也成立。置 $Z_+=\sum_{y<p\le x}|b_p|v_p(n)$，$m=\sum_{y<p\le x}|b_p|/(p-1)\ll\sigma\sqrt{1+\log t}=o(1)$。所有非负幂矩由独立几何模型控制。因此
$$
 \mathbb E_x e^{8Z_+}\ll 1,\qquad
 \mathbb E_x Z_+^4 e^{4Z_+}\ll m^4+\sigma^2\ll\sigma^2.
$$
第二式可将几何分布的比值换成 $e^{4|b_p|}/p$，总乘数 $\exp(O(m))$，新均值 $O(m)$，方差和与各中心四次矩之和 $O(\sigma^2)$。由 (4) 有 $\mathbb E_x Z_m^2\ll\sigma^2$。在 $|Z_m|\le1$ 和其余部分分别估计，得
$$
 \mathbb E_x|e^{Z_m}-1|^j\ll\sigma^2,\quad j=2,4.
$$
小段同样的二、四阶界由 (11) 展开得到。令 $A=e^{Z_s}-1,B'=e^{Z_m}-1$，用 Cauchy 控制 $A B'$ 的二阶矩，得
$\mathbb E_x|e^{Z_x}-1|^2\ll\sigma^2$。由 (11) 和中段八阶指数矩还有 $\mathbb E_x e^{4Z_x}\ll1$。插回 $(n/x)^a$ 只付 $O(a^2)$ 的均方代价，因为 $\mathbb E_x |(n/x)^a-1|^4\ll a^4$。最后 $A_{2B}=A_B+a\log2=O(\sigma)$。这证明 (10)。

## 4　同一行允许任意多次异常

对 $p\in\mathcal R$ 定义 $c_p=f(p)^2e^{2A_{B/p}}/p$。由 (4) 和 $P\ll\sigma^2$，每个 $p$ 有绝对正比例的 $m\le B/p$ 无异常因子且 $|g(m)-A_{B/p}|\le1$。$pm$ 全部不交。只在这些点用 $f^2\le2(f-1)^2+2$，得
$$
                   W=\sum_{p\in\mathcal R}c_p\ll R+P\ll R+\sigma^4.
$$

对 $n\le2B,\ P^+(n)\le B$，令 $d=p_1\cdots p_k$ 为全部异常素因子之积，含重数。$k=0$ 用 (10)。$k\ge1$ 时整数总个数至多 $2BP$，只需控制 $f^2$。固定 $d$，用 (10) 对余因子求和并除以 $2B$，得到
$$
 \ll \prod_{i=1}^k c_{p_i}\,
        \exp\left(2A_{2B/d}-2\sum_{i=1}^k A_{B/p_i}\right).
$$
$k=1$ 的指数有界，因相差至多一个二倍区间且 $|a|\ll\sigma$。若 $k\ge2$，把 $p_1$ 取为最大者。其余 $p_i\le\sqrt{2B}$，各自的 $|\mu_B-\mu_{B/p_i}|\ll\sigma$。精确差为
$$
 A_{2B/d}-\sum_i A_{B/p_i}
 =-(k-1)A_B+a\log2+\mu_{2B/d}-\mu_{B/p_1}
   +\sum_{i=2}^k(\mu_B-\mu_{B/p_i}).
$$
剩下的**一个**区间按 (9) 付费，故差至多 $\sqrt{(\sigma^2-R)t}+O(k\sigma)+o_K(1)$。按有序序列扩大求和，$We^{O(\sigma)}=o(1)$，得上半与下半合在一起的误差除以 $B$ 至多
$$
 C_K\left(\sigma^2+(R+\sigma^4)^2 e^{2\sqrt{(\sigma^2-R)t}}\right).
$$
设 $x=R/\sigma^2$，用 $2\sqrt{1-x}\le2-x$ 及 $\sup_{0\le x\le1}x^2e^{-xT_0}\ll(1+T_0)^{-2}$。又 $\sigma^4\ll(1+T_0)^{-2}$，故第二项除以 $\sigma^2$ 至多
$$
 C_K\,\sigma^2 e^{2T_0}/(1+T_0)^2\le C_K e^{2T}/t .
$$

这给正值函数的上界。非负函数逐素点从正值逼近，对固定 $B$ 取极限（可将 $T$ 临时放大任意小量）。一般实函数先用 $|f|$。按 [HARMONIC §6](HARMONIC.md) 的符号论证，负号素数倒数和 $\ll\sigma^2$，故 $2B$ 前带负号素因子的地址至多 $O(B\sigma^2)$。在这些地址上 $|f-1|^2\le2(|f|-1)^2+8$ 即可。若 $|f|$ 前半段完全等于一则其全部相关乘积也等于一。

## 5　下界的最后一笔预算

任意 $T>0$ 时只改一枚 $B/2<p\le2B/3$ 的素数为 $1+\min(1,T\sqrt{B/t}/2)$，读 $3p$ 已达常数量级。剩余只需处理 $T\ge\tfrac12\log t$。取 $A=T-C$，$C$ 为充分大的固定常数，$\beta=A/t,D=A^2/t$。按 [SQUAREFREE](SQUAREFREE.md) 使用两段 $P,Q$，基线 $h(n)=n^{A/L}e^{-\beta\Omega(n)}$，此次取 $\eta=1/A$，在 $r\in R'\in\{P,Q\}$ 处改为
$$
                       f(r)^2=\eta rD e^A/|R'| .
$$
需要把基线的误差预算算到 $o(D/A)$。记 $Z=A\log(n/B)/L-\beta(\Omega(n)-t)$。均匀测度下 $\mathbb E_B|\Omega-t|^6\ll t^3$，可重复 (5) 的分法，截到 $B^{1/12}$，独立中心六次矩中每枚素数至少出现两次，额外幂的六次矩有界。故 $\mathbb E_B |Z|^6\ll D^3$。[SQUAREFREE §2](SQUAREFREE.md) 的 Bonferroni 乘积直接给 $\mathbb E_B e^{4Z}\ll1$，此处只需上界，截断阶 $40A$ 仍然可用。由 $|(e^Z-1)^2-Z^2|\ll |Z|^3(1+e^{2Z})$ 及 Cauchy，
$$
 \mathbb E_B(h-1)^2=\mathbb E_B Z^2+O(D^{3/2})
 =D(1+O(1/t))+O(D^{3/2})=D+o(D/A).
$$
最后用 $\operatorname{Var}_B\Omega=t+O(1)$ 与 $\mathbb E_B\Omega=t+O(1)$。在 $X\asymp\sqrt B$ 仍有 $\mathbb E_X h^2\ll e^{-A}$，同样只需上界。以上估计对 $A=\frac12\log t-O(1)$ 至 $K\log t$ 一致。

低段所有改动合计至多 $O(\eta D B+B/L)$ 的额外平方误差，每个整数最多遇一枚改过的素数。取 $C$ 足够大，$E(f)/B\le T^2/t$。高段横跨两组的奇平方自由乘积均有 $f(pq)\to\infty$，平方误差和 $\gg B\eta^2D^2 e^{2A}$。除以 $E(f)$ 得 $\gg_K e^{2T}/t$。这就封闭了 (1) 的两边。
