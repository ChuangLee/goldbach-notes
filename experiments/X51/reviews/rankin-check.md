# [B] X51　按最大素因子分层，检验奇异因子与星权

[推过] 主机提出的 Rankin 分段成立。最接近的现有结论是 [Ford 定理 1、引理 1](https://www.ford126.web.illinois.edu/wwwpapers/HR_shift.pdf#page=3) 和 [Fan 定理 1.1](https://arxiv.org/pdf/2508.06005#page=3)，具体代入见第 1 节。[前例记录](rankin-prior.json) 区分哪些部分已有。

* 原小素因子数及 [graph-transfer](graph-transfer.md) 的加权度，在 $o(SN/L^2)$ 的逐行绝对误差下，阶数 $2H+\omega(H^{1/3})$ 足够。第 2、3 节还给出同一批真实表的反向界。
* 若统一要求 $o(N/L^2)$，在同一多项式接口上，超过 $2H$ 的附加阶数一阶常数为 $(3/2)^{2/3}H^{1/3}(\log H)^{2/3}$。临界等号处的次项另计。
* 允许改动保留哪些边，可以把加权星改成原图一个简单子图的普通星，且在 $o(SN/L^2)$ 尺度，只需 $2H-(2\sqrt 2-\epsilon)\sqrt{H\log H}$ 阶。这个结论使用全部大团的素因子标记。
* 只给无标签原图仍有一个夹住小素因子数的局部统计，见第 5 节。仅给原图普通星数时不适用。允许任意图预处理时，[graph-attack 第 1 节](graph-attack.md) 的极大匹配已可直接计数。

## 1　逐层界与参数

令 $N$ 为大偶数，$L=\log N,\ H=\log L,\ T=N/L^2$，$S=S(N)$ 按 [X50 第 1 节](../../X50/RESULTS.md) 包含 $2C_2$。取 $V=\{N-p:N/4<p\le N/3,\ p\text{ 素}\}$，$M=|V|$，$G_0$ 为其中素数数目。各行 $n\in V$ 为奇数且 $(n,N)=1$。固定 $B>0$，令 $R=\sqrt N/L^B$，$D(n)=\#\{q\mid n:q\text{ 素},\ q\le R\}$，$V_j=\{n\in V:D(n)=j\}$。所有素因子数均数不同素因子。记

$$
 h_j(\lambda)=\lambda^j/j!,\quad \lambda_N=H-\log S+C.
$$

可取绝对常数 $C$ 足够大，充分大起点允许依赖 $B$。对一切 $j\ge0$ 一致有

$$
 |V_j|\ll ST h_j(\lambda_N),\qquad
 \#\{n\in V:\omega(n)=j+1\}\ll ST h_j(\lambda_N).       \tag{1}
$$

第一式的自给推导如下。令 $Q=P^+(n), b=n/Q$。按 $h=1,2,4,\ldots$ 分 $h\le L/\log Q<2h$，置 $y=N^{1/h}$，$\sigma=h/(8L)$，有 $Q\le y$、$b\ge 2N^{1-1/h}/3$，且 $0<\sigma\le 1/(8\log 3)<1/8$。对一个固定 $b$，只考虑分段非空者，其 $\log(2N/b)\ge\log Q>L/(2h)$。由 [X50 第 4 节](../../X50/RESULTS.md) 的两线性式上筛，对 $Q,N-bQ$ 同素者有

$$
 \ll \frac{SN}{\varphi(b)\log^2(2N/b)}\ll \frac{ST h^2}{\varphi(b)} .
$$

很小的 $N/b$ 直接用平凡上界。$b$ 不要求平方自由。由下界 $1\ll b^\sigma e^{-h/8}$，其中 $h=1$ 也只损失常数。$b$ 的素因子均不超过 $y$。对 $q$ 为素数的局部和，

$$
 \sum_{\substack{q\le y\\q\nmid N}}\ \sum_{e\ge1}
 \frac{q^{e\sigma}}{\varphi(q^e)}
 \le \sum_{\substack{q\le N\\q\nmid N}}\frac1q
 +O\left(1+\sigma\sum_{q\le y}\frac{\log q}{q}\right)
 \le H-\log S+C_0 .
$$

这里 $e\ge2$ 的和绝对有界，$q^\sigma\le e^{1/8}$，$\log S=\sum_{q\mid N}1/q+O(1)$。若再要求 $q>R$，局部和合计 $O(1)$，因为 $\log R\sim L/2$。$b$ 中大于 $R$ 的因子连重数至多一枚，否则 $Q>R$ 且 $n>R^3>N$。$b$ 中不同小因子数为 $j$ 或 $j-1$，后者只在 $Q\le R$ 且 $Q\nmid b$ 时出现。故按 $b$ 求和的该段上界为

$$
 \ll ST h^2 e^{-h/8}
 \left[h_j(H-\log S+C_0)+h_{j-1}(H-\log S+C_0)\right],
$$

约定 $h_{-1}=0$。用 $h_{j-1}(u)\le h_j(u+1)$，再对 $h$ 求和即得第一式。$j=0$ 中的合数另由两线性式筛得 $\ll_B ST H/L$，见 [graph-transfer §2.3](graph-transfer.md)。

**已有定理的范围。** [Ford，作者版 2025-03-19，第 3–6 页](https://www.ford126.web.illinois.edu/wwwpapers/HR_shift.pdf#page=3) 的定理 1 取集合 $V$、$x=N,s=1,\lambda_{\rm F}=2,B_{\rm F}=C' S$、$g(r)=1_{(r,N)=1}/\varphi(r)$。上筛给式 (2.3)，$g(q^e)\le2/q^e$，$\sum_{q\le N}g(q)=H-\log S+O(1)$，直接得到 (1) 第二式。其引理 1 已有按剩余长度分段、Rankin 倾斜和 Euler 积控制，定理证明还处理最大因子的重复。

由 Ford 还可短推第一式。大于 $R$ 的不同因子有 0、1、2 枚，前两项已可吸收。恰有两枚时 $j\ge\lambda_N$ 用 $h_{j+1}\le h_j$。较低层时写 $n=a u v$，$R<u<v$ 素，$a\le L^{2B}$，$u\le\sqrt N$。固定 $a,u$ 筛 $v,N-auv$，全段总量

$$
 \ll ST\sum_{a\le L^{2B}}\frac1{\varphi(a)}
                  \sum_{R<u\le\sqrt N}\frac1{u-1}
 \ll_B ST H^2/L.
$$

这里 $u$ 为素数，$\log(N/(au))\gg L$，$u\nmid a$，且 $\sum_{a\le t}1/\varphi(a)\ll\log(2t)$ 由 $a/\varphi(a)=\sum_{d\mid a}\mu^2(d)/\varphi(d)$ 即得。低层 $h_j\ge1$。

[Fan v3 第 3 页定理 1.1](https://arxiv.org/pdf/2508.06005#page=3) 的第一式直接给截断结果在任意固定 $j\le A H$ 的版本。取 $x=N$、$f(n)=1_{(n,N)=1}$、计数素集 $E=\{q\le R\}$，对 $q\le N/4,\ q\nmid N$ 的筛去类为 $\{N\bmod q\}$，其余为空。于是 $M_f(x,E)=H-\log S+O(1)$，$M_f(x,E^c)=O(1)$，$M_\nu(x)=H-\log S+O(1)$。该定理覆盖的变量 $f,E$ 很广，$\omega$ 的倍数上限固定。全层上界可用 Ford 或上面的直接分段。

## 2　真实表同时达到低层容量

[推过] 任取固定 $A>0$。令 $X\to\infty$，$l=\log X,\ h=\log l$。存在偶数 $W\le \exp(O(l^{1/3}))$，$W/\varphi(W)\asymp h$，使 $N\in[1.28X,1.3393X]$ 的 $W$ 倍数中，除去 $o(X/W)$ 个以外，同时满足

$$
 S(N)\asymp H,\qquad
 |V_j|\gg_A ST\,h_j(\lambda_-)\quad(0\le j\le A H),\qquad
 \lambda_-=H-\log H-C_A .                 \tag{2}
$$

$j=0$ 可只计素数，$j>0$ 可只计一枚大素数乘 $j$ 枚不同小素数的平方自由合数。由 (1) 将参数换成 $\lambda_N$ 只改常数，因为二者差 $O_A(1)$ 且 $j=O_A(H)$。特别地，$j=1$ 已排除对所有真实表统一删除 $S$。

### 2.1　小因子表

使用 [graph-check §5.1、5.3](graph-check.md) 的同一主弧模数 $Z=\exp(\kappa\sqrt l)$，$W=\prod_{p\le l^{1/3},\ p\ne P_*}p$，可能的例外实原始特征记为 $\chi$，导子 $r$，实零点 $\beta_*$，$P_*$ 为 $r$ 的最大素因子。无例外时忽略这三者及全部相关限制。所用输入为 [Montgomery–Vaughan 第 11 章定理 16](https://personal.science.psu.edu/rcv4/568s20/568chapter11.pdf#page=33)、[Freiberg 引理 2.1](https://arxiv.org/pdf/1005.4703#page=2)、[Tao 次弧命题 18](https://terrytao.wordpress.com/2015/03/30/254a-notes-8-the-hardy-littlewood-circle-method-and-vinogradovs-theorem/)。原证明中 $\kappa$ 足够小，模数 $q\le Z$、尺度 $X^{.4}\le t\le 2X$ 的素数定理误差为 $O(t e^{-c_0\sqrt l})$，$5\kappa<c_0$。

固定足够小的 $\epsilon=\epsilon(A)>0$。令 $\mathcal P$ 为 $(l^2,X^\epsilon]$ 内不整除 $r$ 的素数，$\mathcal B_j$ 为其中 $j$ 枚不同素数的积 $b\le X^{1/4}$，$\mathcal B_0=\{1\}$。置

$$
 U=\sum_{p\in\mathcal P}\frac1p=h-\log h+O_A(1),\qquad
 B_j=\sum_{b\in\mathcal B_j}\frac1b\asymp_A \frac{U^j}{j!}.
$$

最后一式对 $0\le j\le 2Ah$ 一致。独立按 $1/(pU)$ 抽 $j$ 枚，碰撞概率 $O_A(\sum_{p>l^2}1/p^2)=o(1)$。积的对数均值至多 $j(\epsilon l+O(1))/U$，选 $\epsilon$ 使此值 $\le l/16$，Markov 即给所需下界。$\sum_{p\mid r,\ p>l^2}1/p=o(1)$ 保证未损主项。对每个所考察的 $N$，

$$
 \sum_{\substack{b\in\mathcal B_j\\ (b,N)>1}}
               \frac{2^{\omega((b,N))}}{b}=o_A(B_j).            \tag{3}
$$

确实，给每一命中 $p\mid N$ 的抽样加倍并标记一次可能的命中，额外因子至多
$2j u(1+u)^{j-1}$，其中 $u=U^{-1}\sum_{p\in\mathcal P,p\mid N}1/p\ll 1/(lU)$。上界可直接放开互异和积条件。

### 2.2　圆法所需的改动

沿用同页 $I=[.38X,.40X], J=[.88X,.96X]$。把第二串替换成

$$
 B(\theta)=\sum_{b\in\mathcal B_j}\sum_{bt\in J}\Lambda(t)e(bt\theta).
$$

每处系数不超过 $\sum_{b\mid n}\Lambda(n/b)=\log n$，因此次弧平方和 $\ll X^3 l^2 Z^{-1/4}$。由 $j=O_A(h)$、$B_j\gg_A l^{-C'_A}$，对所有这些 $j$ 同时要求误差 $o(X B_j)$，不合格的 $N$ 仍只有 $o(X/W)$ 个。例如对每层取阈值 $X B_j/l$ 再并集。

主弧 $\theta=a/q+\beta$，$(a,q)=1,\ q\le Z,\ |\beta|\le Z/X$。固定 $b$ 后用
$q'=q/(q,b),\ a'=ab/(q,b)$。令 $V_{J,\nu}(\beta)=\int_J v^{\nu-1}e(v\beta)\,dv$。新串的第 $b$ 项主项为

$$
 \frac{\mu(q') V_{J,1}(\beta)}{b\varphi(q')}
 -
 \frac{1_{r\mid q'}G(a';q')V_{J,\beta_*}(\beta)}
      {b^{\beta_*}\varphi(q')},
 \qquad G(a;q)=\sum_{u\bmod q}^{*}\chi(u)e(au/q).
$$

这是在区间 $J/b$ 上应用同一素数定理，余误 $\ll q X b^{-1}(1+X|\beta|)e^{-c_0\sqrt l}$。每个积分连同 $b$ 的幂均 $\ll b^{-1}\min(X,|\beta|^{-1})$，因 $t\asymp X/b\gg1$。于是替换积的误差合计 $o(X B_j)$。

普通主项的局部系数乘积来自

$$
 \sum_{q\le Z}\frac{\mu(q)\mu(q')c_q(N)}
                     {\varphi(q)\varphi(q')}.
$$

这是 Ramanujan 和 $c_q$。对 $(b,N)=1$，完整级数等于 $S(N)\prod_{p\mid b}(p-1)/(p-2)$。因为每个 $p\mid b$ 处的增量从 $-1/(p-1)^2$ 改为 $1/(p-1)$。截尾取 Rankin 指数 $1/4$，界为
$O(Z^{-1/4}\exp(O(l^{1/4})))$，证明同 graph-check，乘积中例外素因子集合改成 $p\mid bN$ 即可。若 $(b,N)>1$，只用完整绝对值之和 $\ll S(N)2^{\omega((b,N))}$，由 (3) 吸收。普通积分的重合长度为 $.02X$，延长误差合计 $\ll X S(N) B_j/Z$。

若出现例外，由 $(b,r)=1$ 有 $r\mid q$ 当且仅当 $r\mid q'$。任一含例外因子的非零项都可写 $q=rd$，$d$ 平方自由且与 $r$ 互素，$q'=rd'$，$d'=d/(d,b)$。这是由 $G(a;q)=\mu(d)\chi(d)\overline{\chi}(a)\tau(\chi)$、$|\tau(\chi)|=\sqrt r$ 及第一串的 $\mu(q)$ 或 $G(a;q)$ 得到。$a'$ 只给特征引入一个与 $a$ 无关的单位因子。对 $a$ 求和后，交叉项的分子至多 $r|c_d(N)|$，两项皆例外时至多 $r|c_r(N)c_d(N)|$，分母为 $\varphi(r)^2\varphi(d)\varphi(d')$。刚才的绝对值估计及 (3) 因而把全部例外项控制在

$$
 O\left(X S(N) B_j\left[
 \frac r{\varphi(r)^2}
 +\frac r{\varphi(r)}\frac{|c_r(N)|}{\varphi(r)}
 \right]\right).
$$

只删 $P_*\mid N$ 的 $o(X/W)$ 个目标。其余目标上 $|c_r(N)|/\varphi(r)\le1/(P_*-1)$、$r/\varphi(r)\ll\log P_*$、$P_*\to\infty$，故此项为 $o(X S(N) B_j)$。

综上，卷积下界为 $\gg X S(N)B_j$。高次素数幂的贡献至多 $X^{3/4}l^{O(1)}$，可先固定 $b$ 对任一端用 $\ll\sqrt X l^{O(1)}$，再对 $b\le X^{1/4}$ 求和。真实 $t\gg X^{3/4}$ 大于 $R$，$b$ 的全部素因子小于 $R$，故每个补数只被计一次，且 $D(bt)=j$。去两端对数权得 (2)。


## 3　实际星形读数的多项式门槛

[推过] 对 $U_v=D(v)$ 或 graph-transfer 第 2 节加权度

$$
 X_v=\frac1M\sum_{u\ne v}\ \sum_{\substack{q\mid(v,u),\ q\le R\\q\text{ 素}}}(q-1)
$$

考虑所有实多项式 $F(0)=1,\ \deg F\le k$ 的逐行绝对误差
$\mathcal E(F;U)=\sum_{v\text{ 合}}|F(U_v)|$。多项式可以依赖 $N$。若在实际取值上非负，则这也就是估计 $\sum_v F(U_v)$ 的总误差。若只要求总和并允许逐行正负抵消，以下反向界不适用。更不涉及已知 $N$ 后任意计算总数的接口。

取 $B$ 为充分大的固定常数。以下两条的“必要”均指沿第 2 节的真表族。对最坏预算随 $H$ 的平滑包络，可直接取这一子列。

1. $\mathcal E=o(ST)$ 的充分门槛是 $(k-2H)/H^{1/3}\to\infty$。若沿 (2) 所给目标有界于上，则不可能。
2. 令 $a_*=(3/2)^{2/3}$，$b(H)=H^{1/3}(\log H)^{2/3}$。对 $\mathcal E=o(T)$，任一固定 $a>a_*$ 的 $k\ge 2H+a b(H)$ 足够，任一固定 $a<a_*$ 的 $k\le 2H+a b(H)$ 在 (2) 上都不够。因而仅有 $k-2H=\omega(H^{1/3})$ 不能保证此误差尺度。

### 3.1　上界及 BV 转移

用 [airy-check 第 2、4 节](airy-check.md) 的整数点非负多项式。记 $\lambda=H+C$ 或 $\lambda_N$，$K=2\lfloor k/2\rfloor$，$m=\lceil\lambda\rceil$，$\ell=K-2m\ge0$，并设

$$
 C_m(t)=\sum_{i=0}^m\binom mi (-1)^i(t)_{\underline i}\lambda^{-i},
 \qquad
 F(x)=\binom{x-1}{\ell}\frac{C_m(x-\ell-1)^2}{C_m(-\ell-1)^2}.
$$

只需 $K\le 3H$，读数有多则截短。$F(0)=1$，$\ell$ 偶，$F(j)\ge0$ 于每个整数 $j\ge0$。当 $\Delta=K-2\lambda\to+\infty$ 且 $\Delta=o(\lambda)$ 时，其加权尾为

$$
 \sum_{j\ge1}h_j(\lambda)F(j)
 =(1+o(1))e^{-I(K)},\quad
 I(K)=\int_0^\Delta \operatorname{arcosh}\left(1+\frac{v}{2\lambda}\right)dv
 =\frac{2\Delta^{3/2}}{3\sqrt\lambda}(1+O(\Delta/\lambda)).
 \tag{4}
$$

由 (1) 加上 $D=0$ 的合数贡献，整数度误差 $\ll ST(e^{-I(K)}+H/L)$。取 $S\ll H$ 即给出两条充分性。若 $k$ 很大，只用 $o(H)$ 的超额部分，保持所需极限。

真实加权度上 $F$ 可能在相邻整数间变号。以下直接控制绝对差。由 [graph-transfer §2.2](graph-transfer.md)，给定任意固定 $D_0$，$B$ 取得足够大时

$$
 X_v\ll\omega(v),\qquad
 \sum_v|X_v-D(v)|\ll_{D_0} N L^{-D_0}.               \tag{5}
$$

这里需核查新 $F$ 的导数。对复数 $|z|\le x+1,\ x\ge0$，因 $m+\ell=O(H)$、$\lambda\asymp H$，
$|C_m(z-\ell-1)|\le (1+(x+\ell+m+2)/\lambda)^m\le e^{O(H+x)}$。分母 $C_m(-\ell-1)\ge1$。绝对值取在广义二项式各因子上，$\left|\binom{z-1}{\ell}\right|\le (x+\ell+2)^\ell/\ell!\le e^{O(H+x)}$，最后用 $\ell^\ell/\ell!\le e^\ell$，$\ell=0$ 直接取 1。Cauchy 估计给 $|F'(x)|\le L^{C_1}C_2^x$。再用 $\sum_{n\le N}c^{\omega(n)}\ll_c NL^{c-1}$ 和 (5) 的 Cauchy 转移得
$\sum_v|F(X_v)-F(D(v))|\ll NL^{-4}$。常数 $C_1,C_2$ 以及所需 $D_0$ 不随 $B$ 增长。$\mathcal E$ 的变化亦不超过这个总差。若求互异叶星矩，由同一复圆界控制幂系数，再用原文的剔重估计，损失 $N^{1/2+o(1)}$。

### 3.2　把 Bessel 对偶截到 $32\lambda$ 并置于同一张真实表

取 (2) 的 $A=40$，$\lambda=\lambda_-$，$J=\lceil32\lambda\rceil$，$k\le3\lambda$。由 [airy-check 第 5 节](airy-check.md) 的 Bessel–Fejér 证书，有 $|z_j|\le h_j(\lambda)$，$\sum_{j\ge0}z_j P(j)=0$ 对 $\deg P\le k$ 成立。若 $s=(k-2\lambda)/\lambda^{1/3}\le C$，则 $|z_0|\gg_C1$。若 $s\to+\infty,\ k=O(\lambda)$，则 $|z_0|\gg s^{-3/4}e^{-I(K)}$。

这里需要比原 $J=\lceil\lambda^2\rceil$ 更短的支撑。对 $j>J$，用 $0,\ldots,k$ 的 Lagrange 基 $L_i$，

$$
 \frac{|L_i(j)|}{h_i(\lambda)}
 \le\frac{j^k}{\lambda^i(k-i)!}
 \le e^\lambda (j/\lambda)^k .
$$

因而丢掉全部 $j>J$ 后，给 $z_i$ 加 $\sum_{j>J} z_j L_i(j)$，各格相对于容量的增量至多

$$
 \epsilon_0=e^\lambda\sum_{j>J}h_j(\lambda)(j/\lambda)^k
 \ll e^{-50\lambda}.
$$

首项用 $j!\ge(j/e)^j$，对数系数至多 $1+32(1-\log32)+3\log32<-60$，相邻比至多 $e^{3/32}/32$。除以 $1+\epsilon_0$ 后证书仍合法。故任意归一 $F$ 均满足

$$
 \sum_{j=1}^{J} h_j(\lambda)|F(j)|
 \gg
 \begin{cases}
 1,&s\le C,\\
 s^{-3/4}e^{-I(K)},&s\to+\infty,\ k\le 3\lambda .
 \end{cases}                                                   \tag{6}
$$

第一行常数依赖 $C$。在 (2) 这批表上直接将 (6) 乘以常数倍 $ST$，已给 $D$ 的下界。$H-\lambda=O(\log H)=o(H^{1/3})$ 不影响第一条判据。第二条若 $0<a<a_*$，将次数预算向上取到 $2H+a b(H)$，则 $I(K)=((2/3)a^{3/2}+o(1))\log H$ 且 $s^{-3/4}=H^{-o(1)}$。因 $S\asymp H$，误差除以 $T$ 甚至趋于无穷。$a\le0$ 可放宽到任一较小的正 $a$。

### 3.3　下界也允许未知系数与近整数扰动

取 (5) 的 $D_0\ge300$，把 $|X_v-D(v)|>L^{-2}$ 的行去掉，至多 $O(NL^{-298})$ 行。对所有 $j\le32\lambda+1$，$h_j(\lambda)\ge L^{-130}$，例如用 $j!\le j^j$。故 (2) 仍保留一固定正比例。若 $\mathcal E(F;X)>ST$，所需下界本已成立。否则每个 $j=1,\ldots,k$ 可挑到 $x_j=X_v$，$|x_j-j|\le L^{-2}$ 且 $|F(x_j)|\ll1/h_j(\lambda)\ll L^5$。添 $x_0=0$。在区间 $[0,J+1]$ 上对这 $k+1$ 个点插值求导，$k>0$ 时

$$
 \sup|F'|
 \ll L^5 k(34H)^{k-1}
     (1-2L^{-2})^{-k}\sum_{i=0}^k\frac1{i!(k-i)!}
 \ll L^{30}.
$$

最后由 $\sum=2^k/k!$、$k\le3\lambda$，$k=0$ 则导数为零。好行的总插值误差由 (5) 至多 $O(NL^{-270})$。结合 (6) 即得 $X$ 的下界。无需对竞争多项式预先限制系数。只用到了逐行绝对误差很小这一目标条件。

## 4　换一种保留边的方法，阶数可以降到 $2H$ 以下

[推过] 本节换用 **有公因子标记的图**。先给出可观测的整数度，再把它实现为简单子图的度数的一半。对每个素数 $q$ 令 $A_q=\#\{v:q\mid v\}$。当 $A_q\ge2$，从全部公因子边中读出 $q$ 标记即可恢复这一团的成员和大小。定义

$$
 u_0=\lceil4L+4\rceil,\qquad
 K_v=\#\{q\mid v:q\text{ 素},\ A_q\ge u_0\}.
$$

它等于权 $\sum_{q\mid(v,u),\ A_q\ge u_0}1/(A_q-1)$ 的总和。这种权本身可能有重复叶代价。可按素数递增逐团选择一条尚未使用其任何边的 Hamilton 圈。每个顶点只属于 $<L$ 个团，前面消耗不到 $2L$ 条关联边，故当前团中可用边的最小度至少 $A_q-1-2L\ge A_q/2$。由 [Dirac 定理](https://mathweb.ucsd.edu/~gmckinley/154_sp23/files/Lec7_slide1.pdf#page=1) 可行。保留这些圈构成简单无向子图，其度恰为 $2K_v$。互异叶普通星数 $\sum_v\binom{2K_v}{j}$ 正好张成次数至多 $k$ 的 $K_v$ 多项式和。

### 4.1　实际层的代价

取足够大的固定 $B_1$，置 $Y=N/L^{B_1}$。所有含 $q\le Y$ 且 $A_q<u_0$ 的行合计 $\le u_0\pi(Y)\ll NL^{-B_1}$。称其为例外。其余合数若 $K_v=j$，只有以下两种可能。

* 全部素因子均被保留，故 $j=\omega(v)\ge1$，由 (1) 数量 $\ll ST h_{j-1}(\lambda_N)$。
* 漏了一枚 $Q>Y$，此时 $v=bQ$，$1<b\le L^{B_1}$，$j=\omega(b)\ge1$。固定 $b$ 筛 $Q,N-bQ$，再对素数幂展开 $1/\varphi(b)$，数量至多 $O(ST h_j(\tau))$，$\tau=\log H+C_{B_1}$。

所有素数的 $K_v=0$。$\tau/\lambda_N\to0$，所以 $h_j(\tau)/h_{j-1}(\lambda_N)=\tau(\tau/\lambda_N)^{j-1}/j\le\tau$。除例外外，合数层总容量可用

$$
 O_{B_1}\big(ST(\log H) h_{j-1}(\lambda_N)\big),\qquad j\ge1.       \tag{7}
$$

这是位置错开一格的容量，不能用多付常数的办法把 $h_{j-1}$ 与 $h_j$ 在小 $j$ 上双向替换。

### 4.2　对负一点评价

令 $\lambda=H+C$，$H_i=\sum_{r=0}^i h_r(\lambda)$，$C_i$ 用第 3 节的归一化。由 Charlier 正交式

$$
 \sum_{t\ge0} h_t C_i(t)C_j(t)=1_{i=j}e^\lambda/h_i,
 \qquad C_i(-1)=H_i/h_i.
$$

取 $m=\lfloor\lambda-c\sqrt{\lambda\log\lambda}\rfloor$，$0<c<\sqrt2$ 固定。令
$J_m=\{m-\lfloor\sqrt{\lambda/\log\lambda}\rfloor,\ldots,m\}$。在这个短带做负一点评价，

$$
 B_m(t)=\frac{\sum_{i\in J_m} h_i C_i(-1)C_i(t)}
                {\sum_{i\in J_m} h_i C_i(-1)^2},\qquad
 F_*(x)=B_m(x-1)^2.
$$

于是 $F_*(0)=1$，实线上非负，次数 $\le2m$，且

$$
 \sum_{j\ge1}h_{j-1} F_*(j)
 =\left[\sum_{i\in J_m} e^{-\lambda}\frac{H_i^2}{h_i}\right]^{-1}
 \ll_c \lambda^{-1+c^2/2}(\log\lambda)^{3/2}.                   \tag{8}
$$

为核对右端，Stirling 对整带给 $e^{-\lambda}h_i\asymp_c\lambda^{-1/2-c^2/2}$。令 $d=\lfloor\sqrt{\lambda/\log\lambda}\rfloor$。前 $d$ 个比值 $h_{i-t}/h_i=\prod_{r=0}^{t-1}(i-r)/\lambda$ 对 $0\le t\le d$ 均 $\gg_c1$，故 $H_i/h_i\gg_c d$。带长也有 $d$，代入得式 (8)。只用一项时所得较弱的条件为 $c<1$。

$B_m$ 是 $C_i(t)/C_i(-1)$ 的凸组合。对整数 $x\ge0$，$|C_i(x-1)|\le(1+(x+i)/\lambda)^i\le e^{x+O(H)}$。例外行上用 $K_v\le\omega(v)$ 和 Cauchy 以及 $\sum_{n\le N} e^{4\omega(n)}\ll N L^{e^4-1}$，取 $B_1$ 足够大便将其总代价压到 $o(T)$。由 (7)、(8) 得

$$
 \sum_v F_*(K_v)=G_0+o(ST).
$$

所以任何固定 $0<\epsilon<2\sqrt2$，$k\ge2H-(2\sqrt2-\epsilon)\sqrt{H\log H}$ 充分。此处的相反方向见第 8 节。若 $S$ 有界，同式也给 $o(T)$。改用更大的阶数和整数点权可处理无界 $S$，见第 6 节。

## 5　不给边上的算术标记

[推过] 对原简单图的每个开邻域 $H_v$，令 $K'_v$ 为其 Lovász $\vartheta$ 数求至绝对精度 $1/4$ 后就近取整，空图取 0。由 [夹逼定理 11.9](https://www.cs.cmu.edu/afs/cs.cmu.edu/academic/class/15859-f11/www/notes/lecture11.pdf#page=6) 及按素因子覆盖邻域，

$$
 \alpha(H_v)\le K'_v\le \bar\chi(H_v)\le\omega(v).
$$

也可直接取独立数。这里的夹逼只用两端为整数。以下说明 $B$ 足够大时，对任意先定的 $A_0>0$，除去 $O_{A_0}(NL^{-A_0})$ 行外有 $D(v)\le\alpha(H_v)$。

令 $z=L^8$。对每个 $q\le R$、$q\nmid N$ 的素数，在 $p\equiv N\bmod q$ 的素数窗上筛余因子 $(N-p)/q$，要求没有 $\le z$ 的素因子。奇 $t\le z,\ t\nmid qN$ 时局部密度 $1/(t-1)$。$t=q$ 时排除 $p\equiv N\bmod q^2$，相对密度 $1/q$。$t\mid N$ 或 $t=2$ 时无须筛。由 [graph-prior 的维一基本引理](graph-prior.json) 取固定充分大 $s$、筛级 $z^s$，下界为

$$
 \gg\frac{N}{qL\log z}
 \quad\text{扣除}\quad
 O\left(\sum_{d\le z^s} E(qd)\right),
$$

$E$ 为单位类素数窗的最大误差。$qd$ 重复至多 $O(L)$ 次。先任取固定大对数节省，再取 $B$ 使 $R z^s$ 仍在 BV 水平内。故不足主下界一半的 $q$ 有 $\sum_{\rm bad}1/q\ll L^{-A_0}$，可令指数再大任意常数。含它们的顶点至多 $O(NL^{-A_0})$。

其余 $v$ 的每个 $q\mid v,\ q\le R$，逐一挑 $y_q=q a_q$ 在上述候选中。删去 $y_q=v$，另要求 $a_q$ 与 $v$ 和此前所有 $a_t$ 互素。须避开的不同素因子共有 $O(L^2)$ 枚，小于等于 $z$ 的已筛去。大素因子每枚至多再禁 $N/(qz)$ 个候选，故可选够。每个 $y_q$ 是邻居，且彼此互素，得到所需独立集。

好行 $D(v)\le K'_v\le D(v)+2$，由 (1) 和 $h_{j-i}(\lambda)\le h_j(\lambda+O(1))$ 对 $i=0,1,2$ 的固定平移，仍有第 3 节所需的上界。例外行以同一指数矩方法支付。故第 3 节两条充分性对 $K'_v$ 的无权矩也成立。它读的是邻域内部的边，不能由普通星总数换基得到。若原图完整可见，直接数孤点本已足够。这里给出一种从邻域恢复因子数量级的途径。

## 6　新子图在 $o(T)$ 尺度上的改进

[推过] 第 4 节的 $K_v$ 还可把第 3 节中 $o(T)$ 的充分系数从 $(3/2)^{2/3}$ 降到 $(1/2)^{2/3}$。固定 $a>(1/2)^{2/3}$，取 $K=2H+a b(H)+O(1)$ 为偶数，$\lambda=H+C,\ m=\lceil\lambda\rceil,\ \ell=K-2m$。令 $d=\lfloor\sqrt{\lambda/(\ell+1)}\rfloor$，$J_m=\{m-d,\ldots,m\}$。取

$$
 B_{m,\ell}(t)=
 \frac{\sum_{i\in J_m}h_i C_i(-\ell-1)C_i(t)}
      {\sum_{i\in J_m}h_i C_i(-\ell-1)^2},\qquad
 F_{**}(x)=\binom{x-1}{\ell}B_{m,\ell}(x-\ell-1)^2 .
$$

非负整数上 $F_{**}\ge0$，$F_{**}(0)=1$。按 $t=j-\ell-1$ 移位后，$h_{j-1}\binom{j-1}{\ell}=(\lambda^\ell/\ell!)h_t$，故

$$
 \sum_{j\ge1}h_{j-1}F_{**}(j)=
 \frac{\lambda^\ell e^\lambda}
      {\ell!\sum_{i\in J_m}h_i C_i(-\ell-1)^2}
 \ll\frac{\ell+1}{\lambda}e^{-I(K)} .                         \tag{9}
$$

下面核对这个改进因子，不靠鞍点误差对下标同时一致。

**先取单项 $m$。** 用概率分布 $\mathbb P(t)=e^{-\lambda}h_m h_t C_m(t)^2$，正交式保证总和为 1。由 (4) 中未移位容量的确切权和，第 $m$ 单项代价与 (4) 之比为 $1/(\lambda\,\mathbb E[1/(t+\ell+1)])$。设 $\psi_i=e^{-\lambda/2}\sqrt{h_i}\,C_i$，这是按 $h_t$ 正交归一的多项式。三项递推

$$
 t\psi_i=(\lambda+i)\psi_i-\sqrt{\lambda(i+1)}\psi_{i+1}
                      -\sqrt{\lambda i}\psi_{i-1}
$$

由生成式对参数求导得到。取 $u_i=(1-|i-m|/d)_+$，$P=\sum_i u_i\psi_i$。Cauchy 给

$$
 1=|\langle\psi_m,P\rangle|^2
 \le \mathbb E[1/(t+\ell+1)]
 \left[\sum_{i\ge0}(\sqrt\lambda\,u_i-\sqrt{i+1}\,u_{i+1})^2
           +(\ell+1)\sum_i u_i^2\right].
$$

方括号至多常数倍 $\lambda/d+d^3/\lambda+(\ell+1)d\ll\sqrt{\lambda(\ell+1)}$。故单项代价 $\ll\sqrt{(\ell+1)/\lambda}\,e^{-I(K)}$。

**再求整带。** $0\le r\le d$ 时 $h_{m-r}/h_m\gg1$。按 [airy-check 式 (2) 的分母](airy-check.md) 前的积分表示，$C_{m-r}(-\ell-1)/C_m(-\ell-1)$ 是在密度正比于 $v^\ell e^{-\lambda v}(1+v)^m,\ v>0$ 下的 $\mathbb E_v[(1+v)^{-r}]$。对 $v^{\ell+1}e^{-\lambda v}(1+v)^m$ 作分部积分得

$$
 \lambda\mathbb E_v[v^2/(1+v)]
 =\ell+1+(m-\lambda)\mathbb E_v[v/(1+v)]\le\ell+2 .
$$

再由 Cauchy 得 $\mathbb E_v v\ll\sqrt{(\ell+1)/\lambda}$。Jensen 给上述比值 $\ge(1+\mathbb E_v v)^{-r}\gg1$。因此整带分母至少为单项乘常数倍 $d$，证得 (9)。

例外行的支付同第 4 节，凸组合再乘的二项式因子仍为 $e^{O(H+x)}$。由 (7)、(9) 和 $S\ll H$，总误差除以 $T$ 是

$$
 O\!\left(S(\log H)\frac{\ell+1}{\lambda} e^{-I(K)}\right)+o(1)
 \ll H^{1/3-(2/3)a^{3/2}+o(1)}+o(1)=o(1).
$$

第 3 节的必要性使用原小素因子数各层的下界，换成大团计数后需要重新匹配对应层。第 8 节另给两侧的必要性。

## 7　复核入口与下一步

正文证明依赖 [graph-transfer 的 BV 和素数上筛](graph-transfer.md)、[graph-check 的例外特征处理](graph-check.md)、[airy-check 的整数权和与对偶](airy-check.md)。先用下列命令重放已有有限记录，正文渐近量词由推导给出。

~~~sh
python3 -B experiments/X51/reviews/graph-transfer.py --check
python3 -B experiments/X51/reviews/airy-check.py 19/2 27 --finite 91
python3 -B -c 'import json; d=json.load(open("experiments/X51/reviews/graph-check.json")); exec(d["python"]); assert replay()==d["results"]'
~~~

以下独立核对 (8)、(9) 的离散正交计算。只在 $t=0,\ldots,2m$ 求差分，再用 $\sum_{t\ge0}h_t\binom tr=e^\lambda h_r$ 恢复无穷加权和的 $e^\lambda$ 系数。所有运算均为有理数。

~~~sh
python3 -B - <<'PY'
from fractions import Fraction as F
from math import comb, factorial
for a,m,l,d in [(9,9,0,3),(12,12,4,2),(19,16,0,2),(21,21,8,3)]:
    h=lambda i:F(a**i,factorial(i))
    def C(i,t):
        v=out=F(1)
        for j in range(1,i+1):
            v*=F(-(i-j+1)*(t-j+1),j*a)
            out+=v
        return out
    band=range(m-d,m+1)
    den=sum(h(i)*C(i,-l-1)**2 for i in band)
    def pol(t):
        return sum(h(i)*C(i,-l-1)*C(i,t) for i in band)/den
    assert pol(-l-1)==1
    row=[pol(t)**2 for t in range(2*m+1)]
    val=F(0)
    for j in range(2*m+1):
        val+=h(j)*row[0]
        row=[b-c for c,b in zip(row,row[1:])]
    assert val*h(l)==h(l)/den
    print(a,m,l,d,'PASS')
PY
~~~

下一步最有区分力的是按第 2 节的同一批表，分别采集全部小素因子、大团、开邻域独立数三个统计量。比较每个补数是否实际发生了层号前移，并保留未前移的短余因子数量。只给普通星矩时，[graph-attack §5](graph-attack.md) 对稳定多项式的障碍仍在。


## 8　新子图两侧的一阶常数均可反证

[推过] 第 4、6 节的两个充分系数在 $K_v$ 的逐行绝对误差接口上均为最坏一阶临界系数。证明使用第 2 节的一个调整和两次最大模原理，无须假定估计多项式在实轴上非负。

### 8.1　下移一格的真实容量

在第 2 节取 $A=40$，把 $W$ 中的 3 删除，只取 $3\nmid N$ 的倍数，仍有固定正比例。将 $\mathcal P$ 下端改为 $l^{B_1+2}$，仅改变 $U$ 中的有界常数。对 $j\ge1$，每个已计的 $bQ$ 的全部因子均 $\le Y=N/L^{B_1}$。去掉第 4 节的小团例外后都有 $K_v=j+1$。令 $B_1\ge300$，可预先加大，例外总量远小于任一所需层。对 $j=0$ 改取单一 $b=3$，用 $p+3Q=N$ 计数。此时 $3\nmid N$，所以普通主项乘 2。若 $3\mid r$，稍作处理如下。

例外部分仍对 $q=rd$ 估计。若 $3\mid r$，则 $q'=q/(q,3)$ 不含 3 时第二串无例外项。第一串非例外、第二串例外要求 $\mu(q)\ne0$ 且 $3r\mid q$，不可能。第一串例外时 $q=rd$，$(r,d)=1$ 且 $d$ 平方自由，故 $3$ 在 $q$ 中恰一次，$q'=q/3$，只能有交叉项。其分母较原式至多损失因子 2，分子仍由 Gauss 和估计。因此第 2 节结论继续适用。若 $3\nmid r$，原推导直接适用。$Q> .88X/3$ 超过窗长，在该表中不可能出现第二个不同倍数，故 $A_Q=1$。小团例外以外 $A_3\ge u_0$，从而 $K_v=1$。因此对同一批 $S\asymp H$ 的真实表，

$$
 \#\{v\text{ 合}:K_v=j+1\}\gg ST\,h_j(\lambda),\quad
 0\le j\le J=\lceil32\lambda\rceil,\qquad
 \lambda=H-\log H-O_{B_1}(1).                           \tag{10}
$$

### 8.2　转成负一点评价

令 $F(0)=1,\ \deg F\le k\le3\lambda$，$G(x)=F(x+1)$，
$E=\sum_{j\ge0} h_j(\lambda)|G(j)|$。前 $k+1$ 点插值及第 3.2 节同一尾估计给 $E\le(1+e^{-49\lambda})\sum_{j\le J} h_j|G(j)|$。故实际合数代价至少为常数倍 $ST E$。

对下降阶乘展开得到整函数

$$
 A(z)=\sum_{j\ge0}(-1)^j h_j G(j)z^j=e^{-\lambda z}P(z),
 \qquad \deg P\le k,\qquad 1=G(-1)=\lambda\int_0^\infty A(t)\,dt.
$$

最后一式对 $G(x)=(x)_{\underline i}$ 逐项核验，右端为 $(-1)^ii!$。单位圆上 $|A|\le E$。外域对 $z^{-k}e^{-\lambda/z}P(z)$ 用最大模原理，在实轴给出

$$
 |A(t)|\le E
 \begin{cases}
 1,&0\le t\le1,\\
 t^k e^{-\lambda(t-1/t)},&t\ge1.
 \end{cases}
$$

于是 $1\le\lambda E(1+\mathcal I)$，其中

$$
 \mathcal I=\int_0^\infty
        \exp((k+1)u-2\lambda\sinh u)\,du.                   \tag{11}
$$

若 $k\le 2H+a b(H)$，固定 $a<(1/2)^{2/3}$，可放宽到略大且仍低于此值的正系数 $a'$ 并取整。令 $\eta=\operatorname{arcosh}((k+1)/(2\lambda))$，则指数在 $\eta$ 达到 $I(k+1)$。在 $u\ge\eta/2$，二阶导数至多 $-2\lambda\sinh(\eta/2)$，故该段积分 $\ll e^{I(k+1)}/\sqrt{\lambda\eta}$。其余段粗估为 $\le\eta e^{I(k+1)}$。$\eta=H^{-1/3+o(1)}$，
$e^{I(k+1)}=H^{(2/3)(a')^{3/2}+o(1)}$，所以 $\mathcal I=o(1)$。得 $E\ge(1-o(1))/\lambda$。因 $S\asymp H$，实际误差不可能 $o(T)$。配第 6 节即证正侧系数。

### 8.3　删弧后再用最大模

若 $0<k<2\lambda$，取 $a=k/\lambda-1\in(-1,1)$。在复平面删去闭圆弧 $\Gamma_a=\{|z|=1,\ \Re z\le a\}$，定义

$$
 D_a(z)=\sqrt{z^2-2az+1},\qquad
 \Phi_a(z)=\frac{1+z+D_a(z)}{\sqrt{2(1+a)}},
$$

根支在无穷远满足 $D_a(z)\sim z$，正实轴上为正。支切连接两个根，$\Phi_a$ 在域内无零点，因为 $D_a=-(1+z)$ 经平方只能有 $z=0$，而 $D_a(0)=1$。考虑

$$
 \frac{P(z)}{\Phi_a(z)^k}
 \exp\!\left[-\frac\lambda2
       \big(z+z^{-1}-(1+z^{-1})D_a(z)\big)\right].
$$

$0$ 和 $\infty$ 都可去。弧的两侧 $|\Phi_a|=1$，$(1+z^{-1})D_a(z)$ 纯虚，故两侧边界模均不超过 $E$。端点取连续极限。最大模原理推出正轴上 $|P(t)|\le E e^{U_a(t)}$，其中

$$
 U_a(t)=\frac\lambda2\big(t+t^{-1}-(1+t^{-1})D_a(t)\big)
                       +k\log\Phi_a(t).
$$

把下标换成 $u\in[a,1)$ 并求导，有

$$
 \partial_u U_u(t)=
 \frac{1+t}{2D_u(t)}
 \left(\lambda-\frac{k}{1+u}\right)
 \ge\frac12\left(\lambda-\frac{k}{1+u}\right).
$$

$D_u(t)\le1+t$，括号非负。积分到 1，$t=1$ 处的奇性可积。$U_1(t)$ 在 $t\le1$ 等于 $\lambda t$，在 $t\ge1$ 等于 $\lambda/t+k\log t$。故第 8.2 节对 $|A(t)|$ 的两段上界同时多出因子 $e^{-D}$，

$$
 D=\frac{2\lambda-k}{2}-\frac k2\log\frac{2\lambda}k
   =\frac{(2\lambda-k)^2}{8\lambda}
        \left(1+O\left(\frac{2\lambda-k}{\lambda}\right)\right)
 \quad(k\sim2\lambda).
$$

当 $k\le2H-c\sqrt{H\log H}$，固定 $c>2\sqrt2$，可把预算放宽到右端取整。此时 (11) 中 $\mathcal I\le1/(2\lambda-k-1)=o(1)$，所以

$$
 E\ \ge\ \frac{e^D}{\lambda(1+\mathcal I)}
       \ =\ H^{c^2/8-1+o(1)} .
$$

由 (10)，$o(ST)$ 不可能。配第 4 节即得负侧系数 $2\sqrt2$。两侧临界点的更低阶修正均未判定。

