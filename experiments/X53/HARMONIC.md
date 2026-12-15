# X53　半区平方误差、调和测度与合数延拓

[推过] $B$ 为充分大的正整数，$L=\log B,\ t=\log L$，$f:\mathbb N\to\mathbb R$ 完全乘法。允许 $f$ 随 $B$ 变，允许零值、负值和无界值。记
$$
 e=f-1,\qquad E=\sum_{n\le B}e(n)^2,\qquad
 \sigma^2=E/B\le L^{-8},\qquad
 C_f=\operatorname{Cov}_{n\le B}(f(n),\Omega(n)).
$$
协方差取 $[1,B]$ 上均匀概率，$\Omega$ 按重数数素因子。令 $P^+(1)=1$。有绝对常数使
$$
 \boxed{\ \sum_{\substack{n\le 2B\\P^+(n)\le B}} e(n)^2\ll E.\ } \tag{1}
$$
所以在 $[1,2B]$ 任取合数集合 $H$ 和 $|b_n|\le1$，
$$
 \left|\sum_{n\in H} b_n e(n)\right|\ll\sqrt{|H|E}.
$$
在 $[1,B]$ 改为调和测度，唯一需要另付的方向可由原表测得，
$$
 \boxed{\ \sum_{n\le B}\frac{|e(n)-C_f(1-\log n/L)|^2}{n}\ll L\sigma^2.\ } \tag{2}
$$
省去这一项的最优统一价格为
$$
 \boxed{\ \sup_{0<E\le B L^{-8}}
 \frac{B}{E L}\sum_{n\le B}\frac{e(n)^2}{n}
 =\frac{t}{3}+O(1).\ } \tag{3}
$$
上确界取满足条件的完全乘法函数。正值函数已达下界。原提议只给 $O(1)$ 的价格，失效方向为 $\Omega(n)-t\log n/L$。

## 1　两种平均，引用的精确形式

记 $\overline{h}_X=\lfloor X\rfloor^{-1}\sum_{n\le X}h(n)$，
$$
 \|h\|_U^2=\overline{|h|^2}_B,\qquad
 \|h\|_H^2=L^{-1}\sum_{n\le B}|h(n)|^2/n,\qquad
 b_X(h)^2=\sum_{p^a\le X}|h(p^a)|^2/p^a.
$$
下文只在实加性函数上用 Ruzsa 逆 Turán–Kubilius。所需形式是
$$
 \operatorname{Var}_{n\le B}h(n)
 \asymp\min_{\lambda\in\mathbb R}
 \left\{b_B(h-\lambda\log)^2+\lambda^2\right\}. \tag{4}
$$
[Hildebrand，Recent progress in probabilistic number theory，§2，印本 96–97 页](https://www.numdam.org/article/AST_1987__147-148__95_0.pdf#page=3) 明列均匀方差、全部素数幂与此双向式，参考文献 [16] 归 Ruzsa。另核 [Mangerel，Additive functions in short intervals, gaps and a conjecture of Erdős，§3，引理 3.1–3.3，印本 1037–1038 页](https://link.springer.com/content/pdf/10.1007/s11139-022-00623-y.pdf#page=15)。后者按
$$
 A_h(X)=\sum_{p^a\le X}(1-1/p)h(p^a)/p^a
$$
中心化。若按该版本引用，对实完全加性 $h$，取引理 3.3 的最小化参数 $\lambda$ 及 $r=h-\lambda\log$。由引理 3.1，$|\bar r_B-A_r(B)|\ll b_B(r)/\sqrt L$。对于 $\log$ 本身有 $\bar{\log}_B-A_{\log}(B)=O(1)$，因为高素数幂贡献 $O(1)$ 且 $\sum_{p\le B}(\log p)/p=L+O(1)$。为避免此处 $O(|\lambda|)$ 的常数影响吸收，也可直接用较弱的
$$
 b_B(r)^2+\lambda^2
 \ll\|h\|_U^2+b_B(h)^2/L.
$$
如下节推导，先得到 $b_B(h)^2\ll t(\|h\|_U^2+b_B(h)^2/L)$，便可吸收。全文只需上式右侧的未中心化二阶矩。Ruzsa 原章按上述两个已读来源引用。

对实完全加性 $h$，有 $b_X(h)^2\asymp\sum_{p\le X} h(p)^2/p$，由 $h(p^a)=a h(p)$ 和几何级数即得。Turán–Kubilius 正向给出 $\operatorname{Var}_{n\le X}h(n)\ll b_X(h)^2$。另有精确均值式
$$
 \overline h_X=\sum_{p^a\le X}h(p)\frac{\lfloor X/p^a\rfloor}{\lfloor X\rfloor}
 =\sum_{p^a\le X} h(p)/p^a+O(b_X(h)).
$$
误差由 Cauchy 和素数幂个数 $O(X)$ 得到，常数统一。

## 2　加性部分先独立做完

令 $g$ 实完全加性，$V=\|g\|_U^2$。用 (4) 取 $r=g-\lambda\log$，得 $b_B(r)^2+\lambda^2\ll V$。由均值式及 Cauchy，
$$
 |\overline r_B|\ll\sqrt{tV},\qquad
 |\lambda|L\ll\sqrt{tV},\qquad
 S_g=\sum_{p\le B} g(p)^2/p\ll t V. \tag{5}
$$
第二步用 $\bar{\log}_B=L+O(1)$，第三步用 $\sum_{p\le B}(\log p)^2/p\ll L^2$。若使用上节的较弱引理，只需先把前三个上界里的 $V$ 换成 $V+b_B(g)^2/L$，再用 $b_B(g)^2\asymp S_g$ 吸收。

**去掉对数测度下的一个方向。** 均值式与素数倒数和给出对 $1\le y\le B$
$$
 |\overline r_y-\overline r_B|^2
 \ll V\left(1+\log\frac{L}{\log(2y)}\right).
$$
具体地，对 $y<p^a\le B$ 的和用 Cauchy，素数幂倒数和至多 $O(1)+\log(L/\log(2y))$。再由正向方差界，每个 $[1,y]$ 上 $r-\bar r_B$ 的均方也有此上界。分部求和，利用
$\int_0^1\log(1/u)\,du=1$，得到
$$
 \|r-\bar r_B\|_H^2\ll V,\qquad
 \|g-\lambda(\log n-L)\|_H^2\ll V. \tag{6}
$$
最后一步用 $\bar r_B+\lambda L=\bar g_B+O(|\lambda|)=O(\sqrt V)$。

**向上延长一倍。** 现在把 $g$ 在 $p>B$ 的素数值改为零，并依完全加性延拓，$r$ 仍定义为 $g-\lambda\log$。旧素数幂的贡献总和仍 $O(V)$。新素数的总贡献
$$
 \lambda^2\sum_{B<p\le 2B}(\log p)^2/p\ll\lambda^2 L\ll tV/L.
$$
所以 $b_{2B}(r)^2\ll V$，上面的均值比较同样给 $\bar r_{2B}-\bar r_B=O(\sqrt V)$。再用正向方差界，及 $\overline{(\log n-L)^2}_{2B}=O(1)$，
$$
 \overline{g^2}_{2B}\ll V. \tag{7}
$$

## 3　用原始协方差读出被减掉的方向

对任一实完全加性 $h$，
$$
 \operatorname{Cov}_B(h,\Omega)=\bar h_B+O(b_B(h)). \tag{8}
$$
证明如下。令 $W(x)=\bar\Omega_x$。按 $p^a\mid n$ 展开 $h$，并用 $\Omega(p^a m)=a+\Omega(m)$，得到完全精确的差
$$
 \operatorname{Cov}_B(h,\Omega)-\bar h_B
 =\sum_{p^a\le B}h(p)\frac{\lfloor B/p^a\rfloor}{B}
 \big(a-1+W(B/p^a)-W(B)\big).
$$
由 $W(x)=\sum_{p^a\le x}\lfloor x/p^a\rfloor/\lfloor x\rfloor$、素数幂计数和 Mertens 定理，
$W(x)=\log\log x+c_\Omega+O(1/\log x)$，$x\ge3$。令 $\Delta(q)=W(B/q)-W(B)$。对 $j=1,2$ 都有
$$
 \sum_{p^a\le B}\frac{(a-1)^j+|\Delta(p^a)|^j}{p^a}\ll1. \tag{9}
$$
其中 $a-1$ 的部分由几何级数。$q\le\sqrt B$ 时 $|\Delta(q)|\ll(\log q)/L$。$q>\sqrt B$ 中的高次幂倒数总和 $O(B^{-1/4})$，可直接用 $|\Delta|\ll 1+t$。剩余素数按 $e^i\le B/p<e^{i+1}$ 切段，每段倒数和 $O(1/L)$，差至多 $O(1+\log(L/(i+1)))$，两个幂次都可积。于是 (8) 由 $j=2$ 的 Cauchy 得到。对 $h=\Omega$ 直接用 $j=1$，还得
$$
 \operatorname{Var}_B\Omega=t+O(1).
$$

对 (5) 中的 $r$ 应用 (8)，用 $\operatorname{Var}_B\log n=O(1)$ 及 $|\lambda|\sqrt t\ll \sqrt V$，
$$
 C_g=\operatorname{Cov}_B(g,\Omega)=-\lambda L+O(\sqrt V).
$$
所以 (6) 给出
$$
 \boxed{\ \|g-C_g(1-\log n/L)\|_H^2\ll\|g\|_U^2.\ } \tag{10}
$$

## 4　调和算子平方范数的主项

取 $g_0(n)=\Omega(n)-t\log n/L$。由 (9) 和上一节的方差结论，
$$
 \|g_0\|_U^2=t+O(1),\qquad \|g_0\|_H^2=t^2/3+O(t). \tag{11}
$$
第二式可直接展开 $g_0=(\Omega-t)+t(1-\log n/L)$。由 $W$ 的估计，$\overline{\Omega-t}_y\ll 1+\left|\log(L/\log(2y))\right|$，写绝对值时指平均数的绝对值。按 (9) 同一证明有 $\operatorname{Var}_{n\le y}\Omega\ll 1+t$。分部求和得到 $\|\Omega-t\|_H^2\ll 1+t$，以及
$$
 \left|L^{-1}\sum_{n\le B}\frac{(\Omega(n)-t)(1-\log n/L)}{n}\right|\ll1 .
$$
最后 $\|1-\log n/L\|_H^2=1/3+O(1/L)$。

把 $g=a g_0+h$ 按均匀内积正交分解。$h$ 仍完全加性。由于 $h\perp g_0$，
$$
 |C_h|=\left|\langle h,t\log n/L-\bar\Omega_B\rangle_U\right|\ll\|h\|_U.
$$
由 (10) 得 $\|h\|_H\le C\|h\|_U$。三角不等式后在两个坐标上用 Cauchy，
$$
 \|g\|_H^2
 \le\left(\frac{\|g_0\|_H^2}{\|g_0\|_U^2}+C^2\right)
 \left(a^2\|g_0\|_U^2+\|h\|_U^2\right)
 \le (t/3+O(1))\|g\|_U^2. \tag{12}
$$
单取 $g_0$ 已达主项。这里正交分解把误差从 $O(\sqrt t)$ 降到 $O(1)$。

## 5　允许任意实素点值的乘法线性化

令 $u_p=f(p)-1$ 对 $p\le B$，对更大的 $p$ 置 $u_p=0$，定义
$$
 S=\sum_{p\le B}u_p^2/p,\qquad g(n)=\sum_p v_p(n)u_p.
$$
对数只用在下述正均值上。素点自身可以是零或负数。

先设 $S=o(t^{-3})$。在所列假设下，这由附录的箱平均直接给出。下节还给出不依赖箱平均的连续幂证明。

**一条非负生成式同时控制全部余项。** 若 $S=0$，结论直接成立。否则取 $z=c/\sqrt{tS}\ge1$，$c>0$ 为充分小的绝对常数。对 $P^+(n)\le B$，展开乘积后去掉常数和一次项，
$$
 |R(n)|^2=|f(n)-1-g(n)|^2
 \le z^{-4}\prod_{p\le B}(1+z|u_p|)^{2v_p(n)} .
$$
右边除去 $z^{-4}$ 后有非负约数展开，因为每个局部序列是非减几何数列。故任取 $X\ge1$，
$$
 \frac1{\lfloor X\rfloor}\sum_{\substack{n\le X\\P^+(n)\le B}} |R(n)|^2
 \le z^{-4}\prod_{p\le B}
 \frac{1-1/p}{1-(1+z|u_p|)^2/p}
 \ll t^2 S^2. \tag{14}
$$
确实 $(1+z|u_p|)/\sqrt p\le1/\sqrt2+c/\sqrt t$ 一致小于一。乘积对数至多常数乘
$z\sum |u_p|/p+z^2 S\ll z\sqrt{tS}+z^2 S\ll1$。这里 (14) 的分母是全部整数个数，非线性部分只在所需的光滑集合上取值。

**吸收。** 在 $X=B$ 代入 (5)、(14)，得
$$
 S\ll t\|g\|_U^2\ll t\sigma^2+t^3 S^2.
$$
用 (13) 吸收，$S\ll t\sigma^2$，所以在 $X=B,2B$ 的均方根余量至多 $O(t^2\sigma^2)$。分部求和后 $\|R\|_H\ll t^2\sigma^2$ 同样成立。
将 (7) 和 (14) 结合即得 (1)。在 (10) 中换回 $e$，协方差变化至多 $O(\sqrt t\|R\|_U)$，得 (2)。在 (12) 中换回 $e$，由 $t^3\sigma=o(1)$ 可得 (3) 的上界。以上证明实际只需要 (13) 给 $t^3 S=o(1)$，所列假设 $E/B\le L^{-8}$ 足够。

## 6　沿连续幂到达真实权，放宽小量条件

存在绝对 $c_0>0$，使 (1) 在 $\sigma^2\le c_0 t^{-4}$ 下仍成立，(2) 在 $\sigma^2\le c_0 t^{-5}$ 下仍成立，(3) 的上确界也可放大到 $0<E\le c_0 B t^{-6}$。上一节的线性化无需预先知道所有前缀。原先只用二、三元箱平均的证明放在附录。

**严格正的情形。** $0\le\theta\le1$ 时，改用 $f^\theta$。每个整数都有 $|f(n)^\theta-1|\le|f(n)-1|$，而 $S_\theta=\sum_{p\le B}(f(p)^\theta-1)^2/p$ 连续且 $S_0=0$。在 $S_\theta\le c_1/t^3$ 内，式 (14) 的 $z\ge1$，故由 (5) 和 (14) 得到
$$
 S_\theta\le C t\sigma^2+C t^3 S_\theta^2.
$$
先取 $C c_1\le1/4$，再取 $C c_0\le c_1/4$。若首次触及边界，右端至多 $c_1/(2t^3)$，矛盾。因此在整个路径上 $S_\theta\ll t\sigma^2$。若非负 $f$ 有零素点，先把有限个 $p\le B$ 的零值改为正数，再依完全乘法延拓，在固定 $B$ 上取极限。为容许逼近时的误差，预先把 $c_0$ 再减半。

**任意实数值。** 先对 $|f|$ 应用上一步。取完全乘法 $s$，令 $f(p)<0$ 时 $s(p)=-1$，其余含零值时都置 $+1$。$s(n)<0$ 蕴含 $f(n)\le0$，故这些 $n\le B$ 至多 $E$ 个。令 $\mathcal P_-=\{p\le B:s(p)<0\}$，$P=\sum_{p\in\mathcal P_-}1/p$，$\omega_-(n)$ 为其中整除 $n$ 的不同素数数目。由 [Granville–Soundararajan，The spectrum of multiplicative functions，推论 1，第 3 页](https://arxiv.org/pdf/math/9909190#page=3)，所有 $s$ 在足够长的前缀上均值一致大于 $-0.9$。更短前缀至少有 $s(1)=1$，所以每个前缀均有绝对正比例的正号。每个 $p\in\mathcal P_-$ 因此给出 $\gg B/p$ 个 $m\le B/p$ 使 $s(pm)<0$。两次计数后由 Cauchy 得
$$
 BP\ll\sum_{\substack{n\le B\\s(n)<0}}\omega_-(n)
 \le\sqrt E\left(\sum_{n\le B}\omega_-(n)^2\right)^{1/2}
 \le B\sigma\sqrt{P+P^2}.
$$
所以 $P\ll\sigma^2$ 且 $S_f\le2S_{|f|}+8P\ll t\sigma^2$。再用 (14)，均匀与调和两个均方根余量均为 $O(t^2\sigma^2)$。

式 (1) 只需此余量为 $O(\sigma)$。式 (2) 还需乘 $\sqrt t$ 后为 $O(\sigma)$，式 (3) 只需 $t^3\sigma\ll1$。这些恰给本节第一段的三个范围。对非负权只需连续幂这一步。

**尺度边界。** 对任意固定 $A\ge2$，在 (1) 中把 $2B$ 换成 $AB$，保留 $P^+(n)\le B$，证明不变，常数可依赖 $A$。若要求覆盖 $3B$ 内全部合数，任取 $B<p\le3B/2$ 的素数，只改 $f(p)$，则 $E=0$ 而 $f(2p)$ 任意。若去掉 (1) 的所有小量条件，取素数 $p$ 使 $B<p^2\le2B$，只改 $f(p)=M$。原能量为 $\lfloor B/p\rfloor(M-1)^2$，而上半合数 $p^2$ 一点新增 $(M^2-1)^2$。取 $M/B^{1/4}\to\infty$ 即无绝对常数。

## 7　[推过] 严格正值反例族

取 $\alpha=L^{-5}$，
$$
 f_B(n)=\exp\big(\alpha(\log n/L-\Omega(n)/t)\big)
       =\exp(-\alpha g_0(n)/t).
$$
它是处处正的完全乘法函数。对 $n\le B$ 指数绝对值 $O(\alpha L/t)$，故 $e(n)^2=(\alpha/t)^2g_0(n)^2(1+O(\alpha L/t))$，包括零点。由 (11)，
$$
 \frac EB=\frac{\alpha^2}{t}(1+O(1/t)),\qquad
 \frac1L\sum_{n\le B}\frac{e(n)^2}{n}
 =\alpha^2(1/3+O(1/t)).
$$
这给 (3) 的下界。也可取任意更小的正常数 $\alpha$，因此仅收紧小误差门槛无法消除额外的 $\log\log B$。

## 附录　直接由二、三元箱平均给出的第一步

**先使 $S$ 足够小。** 令 $F(x)=\bar f_{B^x}$，$0\le x\le1$。对 $j=2,3$，$x_i\ge0$，$\sum x_i=1$，在 $n_i\le B^{x_i}$ 的箱上平均 $f(\prod n_i)-1$。设 $c(n)$ 是该箱中乘积为 $n$ 的次数，$\tau_j(n)$ 数正整数有序 $j$ 因子分解。由次乘性与约数和，
$$
 \sum_n c(n)^2\le\sum_{\mathbf n\text{ 在箱内}}\tau_j(\prod n_i)
 \le\prod_i\sum_{n_i\le B^{x_i}}\tau_j(n_i)
 \ll B L^{j(j-1)} .
$$
箱大小至少 $B/2^j$。Cauchy 给
$$
 \prod_i F(x_i)=1+O(\sigma L^3).
$$
令箱指数为 $x,(1-x)/2,(1-x)/2$，得到所有 $F(x)>0$。记 $v(x)=\log F(x)$。二元与三元关系给 $v(x)+v(1-x)=O(\sigma L^3)$，且在 $x\le1/2$ 有 $2v(x)=v(2x)+O(\sigma L^3)$。对另一半先反射，再用此式。取上确界可得 $\|v\|_\infty\ll\sigma L^3$。因此全部前缀均值为 $1+O(\sigma L^3)$，包括极短前缀。

对每个 $p\le B$，$f(p)\bar f_{B/p}$ 是 $p$ 倍数上的平均数。由 $\bar f_{B/p}=1+O(\sigma L^3)$，再用 Jensen，
$$
 S\ll\sum_{p\le B}\frac1{p\lfloor B/p\rfloor}\sum_{m\le B/p}|e(pm)|^2
      +t\sigma^2 L^6
 \ll \sigma^2(L+tL^6)=o(t^{-3}). \tag{13}
$$
末步按每个整数最多 $O(L)$ 个不同素因子计。
