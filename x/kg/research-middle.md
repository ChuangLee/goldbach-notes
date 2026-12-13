# X18 · 平方根周围的有符号除数和

[B] [推过 · 待审]。[主稿](research-short.md) 的中央余项。以下是可独立挑错的论证草稿。特别需要复核三处一致性，即 (M3) 的筛权是否对同一个权成立，(M5) 的短边是否一直短，以及 (M7) 的素数代价是否付了两次。

### M0　目标与切片

沿用主稿 $p\in I=(N/4,N/3]$、$n=N-p$、$L=\log N$、$\ell=\log(N/n)$、$t_d=L/2-\log d$，$\mathfrak S=\mathfrak S(N)$。希望得到

$$
 \sum_{p\in I}|R_H(N-p)|\ll
 \frac{\mathfrak S N}{L}(H/L)^{1/100},\qquad 1\le H\le 10^{-3}L. \tag{M0}
$$

$\log p$ 留给主稿再乘。$(n,N)=1$ 且只数平方自由 $n$。把 $B_H$ 的尺度连续减半，最后 $h_0\in[1,2)$。精确地，$R_H=R_{h_0}+\sum_{h=h_0,2h_0,\ldots,H/2}(B_h-B_{2h})$，比值不足 2 时和为空。每段绝对值由至多两个下式的绝对值之和控制

$$
 Z(n)=\sum_{d\mid n}\mu(d)W(t_d,\ell),\qquad
 |\partial_t^i\partial_\ell^j W|\ll_{i,j} h^{1-i},\quad
 \operatorname{supp}_t W\subset[h,4h]. \tag{M1}
$$

两种 $W$ 为 $t$ 或 $t-\ell$ 乘 $\chi(t/h)-\chi(t/(2h))$。末段 $R_{h_0}$ 直接用主稿的双侧余项，支撑可放宽到 $[-5,5]$，导数有界。以下证明每段 $\ll(\mathfrak S N/L)(h/L)^{1/100}$，再取几何和。隐常数只用固定阶光滑界和绝对常数。

### M1　最小素因子先付费

若最小素因子 $q\le e^{h/8}$，写 $n=qv,\ a=\log q$。否则令 $q=1,\ v=n,\ a=h$。有 $v\asymp V=N/q$，$v$ 平方自由，没有小于 $e^{a/8}$ 的素因子。因 $q>1$ 时 $q\nmid v$，

$$
 Z(n)=\sum_{d\mid v}\mu(d)F_q(t_d,\ell),\qquad
 F_q(t,\ell)=
 \begin{cases}
 W(t,\ell)-W(t-\log q,\ell)&q>1,\\
 W(t,\ell)&q=1 .
 \end{cases}
$$

从这里起 $|\partial_t^i\partial_\ell^j F_q|\ll_{i,j} a h^{-i}$。**这一步把高度从 $h$ 换成了 $a$**。普通切片支撑 $h\le t\le(4+1/8)h$。末段 $q=1$。只需对每个 $q$ 付出

$$
 \ll \frac{\mathfrak S V}{L}(a/h)^{1/4}(h/L)^{1/100}.
 \tag{M2}
$$

因为 $q=1$ 单独计，另有 $\sum_{q\le e^{h/8},\ q\ {\rm prime}}q^{-1}(\log q/h)^{1/4}\ll1$。从最小因子分层后再放宽集合，绝对值始终放在整串除数和外。

### M2　两种短除数二次矩

令 $F$ 是 $\log d$ 的光滑函数，支撑在长 $O(h)$ 的区间，$d\le D$，$|F|\ll a,\ |F'|\ll a/h$。设 $Z_F(u)=\sum_{d\mid u}\mu(d)F(\log d)$。以下用到

$$
 \begin{aligned}
 \sum_{u\le U}|Z_F(u)|^2 &\ll U a^2/h+a^2 D^2,\\
 \sum_{\substack{u\le U\\ N-qu\ {\rm prime}>N/5}} |Z_F(u)|^2
 &\ll \mathfrak S U a^2/h^2
 \quad(D^2\le U e^{-h},\ 1\le h\le 10^{-3}L).
 \end{aligned} \tag{M3}
$$

其中 $q=1$ 或素数。$F$ 还可依赖固定个数、各在长 $O(1)$ 区间内的参数，最后对这些参数取上确界。要求参数的混合一阶导数也满足同样两界，有共同支撑外包。逐变量用 $\sup |f|^2\ll\int(|f|^2+|f'|^2)$ 即可，允许把参数区间扩至固定正长度。这样处理下面的 $\ell$、$\log P-j$、$\log(u/U)$，没有为逐个整数重新调权。

**二次矩的乘积模型**。先让“$r\mid u$”对不同素数 $r$ 独立，概率为 $g(r)=1/r+O(1/r^2)$，$0<g(r)<1$。对平方自由数作积性延拓。二次矩展开，主核为 $g([d,e])$，按 $(d,e)$ 对角化后为

$$
 \sum_{k\ {\rm sf}}g(k)\prod_{r\mid k}(1-g(r))
 \left|\sum_{(m,k)=1}\mu(m)g(m)F(\log k+\log m)\right|^2 .
$$

内和 $\ll (a/h) C(k)(1+\max(0,b-\log k))^{-2}$，其中 $b$ 是对数支撑的左端，$C(k)=\prod_{r\mid k}(1+C/\sqrt r)$。理由是 $\sum_{m\le x,(m,k)=1}\mu(m)g(m)\ll C(k)(1+\log x)^{-4}$。把该级数除以 $1/\zeta(1+s)$，$r\nmid k$ 的修正局部因子在系数绝对值乘 $m^{1/2}$ 后为 $1+O(r^{-3/2})$，$r\mid k$ 为 $1+O(r^{-1/2})$。与经典素数定理的 $\mu(m)/m$ 估计卷积，再对 $F$ 分部求和即得。每个单位对数段的 $\sum_{k\ {\rm sf}}g(k)C(k)^2\ll1$，由展开 $\prod_{r\mid k}(1+O(r^{-1/2}))$ 并对倍数求和。故模型二次矩 $\ll a^2/h$。取 $g(r)=1/r$ 回到整数时，每个 $[d,e]$ 只有 $O(1)$ 舍入误差，得第一式。可比较 [Granville、Koukoulopoulos、Maynard 的光滑筛权](https://arxiv.org/abs/1606.06781)。

**加上素数条件**。下面给一个对所有局部禁类同时有效的上界，避免让筛权依赖正在求和的 $u$。记 $W_0(b)=\prod_{r\mid b}(1-1/r)^{-1}$，则 $W_0(N)\ll\mathfrak S$。只筛 $3\le r\le z=\exp(h/32)$、$r\nmid Nq$ 的 $N-qu$。极小 $h$ 时可把空积作为 1，调整绝对常数。

按 $(z^{2^{-j-1}},z^{2^{-j}}]$ 分组，$j=0,1,\ldots$。每组的无命中指示用截至 $2(j+1)$ 项阶数的偶数阶 Bonferroni 和上界，再把各组相乘。每一组的上界非负。每个展开模数至多 $z^8$，系数绝对值至多 1。若组内各素数的命中事件独立、概率 $\gamma_r$ 为 0 或 $1/(r-1)$，该上界的期望 $\ll\prod(1-\gamma_r)$。每组概率和有界，单组真乘积有绝对正下界，超额至多 $C^{2j+3}/(2j+3)!$，所以各组相对损失的乘积有界。这个构造沿用 [Brun 分组筛](https://ford126.web.illinois.edu/sieve2023.pdf) 的做法。

展开 $Z_F^2$ 与这个固定上界的乘积，CRT 把主项变成 $U$ 乘以独立均匀素数剩余类的期望，舍入总额 $\ll a^2D^2z^8\ll Ua^2/h^2$。在期望中给定所有 $1_{r\mid u}$，禁类概率恰为 0 或 $1/(r-1)$。故筛权的条件期望

$$
 \ll W_0(N)W_0(q)W_{0,z}(u)/h ,
 \qquad W_{0,z}(u)=\prod_{r\mid u,\ r\le z}(1-1/r)^{-1}.
$$

$W_0(q)\le2$，$W_{0,z}$ 的期望有界。以 $W_{0,z}$ 作密度再归一化，各素数仍独立且新概率为 $1/r+O(1/r^2)$。应用刚才的模型二次矩得到第二式。此处只用一个 $W_0(N)$。

### M3　支撑稀少的代价

以下 $u$ 平方自由，$u\asymp U$，$\log U\gg L$，没有 $<e^{a/8}$ 的素因子。以 $W_0(u)^2/U$ 计质量。若 $u$ 必须有因子 $b$ 满足

$$
 |\log b-r|\le 8h,\qquad \log(u/b)\ge L/4,\qquad r\le L/2,
$$

则质量 $\ll a^{-1}\min(1,(h/a)T^{-3/50})$，其中 $T=\max(1,r/h)$，隐常数吸收固定小 $T$。若还要求所有素因子 $\le e^{j+1}$，$j\ge 1$，则同时有上界 $O(a^{-1}e^{-cL/j})$。取几何平均得

$$
 \text{质量}\ll a^{-1}(h/a)^{1/2} T^{-3/100}e^{-c' L/j}. \tag{M4}
$$

这里 $c,c'>0$ 可以很小。下面给不依赖固定平移素数定理的证明。只借 [Ford 的除数区间问题与 Koukoulopoulos 的移位版](https://arxiv.org/abs/0905.0163) 的问题意识。

- 对非负、支撑于平方自由数的积性函数 $f$，若 $f(p)\le C$，则 $\sum_{m\le x}f(m)\ll_C \frac{x}{\log x}\prod_{p\le x}(1+f(p)/p)$。用 $\log m=\sum_{p\mid m}\log p$ 和 Chebyshev 界先估 $\sum f(m)\log m$，$m\le\sqrt x$ 部分由 $\sqrt x\sum f(m)/m$ 处理。取 $f$ 为粗数指示乘 $W_0^2$ 得基线 $O(1/a)$。光滑限制下再乘 $m^{1/(j+1)}$，只准 $p\le e^{j+1}$。因 $\sum_{p\le e^{j+1}}(p^{1/(j+1)}-1)/p\ll1$，再除掉 $U^{1/(j+1)}$ 便得指数上界。若允许的素数区间为空，$u\asymp U$ 无项。
- 设 $r\ge 32h$，记 $K$ 为 $u$ 中在 $(e^h,e^{r/4}]$ 内的素因子个数。若 $K\ge(3/2)\log T$，用 $(3/2)^K$ 加权，质量 $\ll a^{-1}T^{1/2-(3/2)\log(3/2)}$。
- 若 $K<(3/2)\log T$，用 $(3/4)^K$ 加权，按 $u=bc$ 枚举。$b,c$ 各自的对数都超过 $r/4$。在每个长度为 1 的 $\log b$ 区间，前述积性平均分别给 $b,c$ 各一个 $a^{-1}T^{-1/4}$，因为这一整段素数的倒数和为 $\log T+O(1)$。去掉互素限制只会增大这个非负乘积上界。合并 $O(h)$ 个区间后质量 $\ll(h/a^2)T^{-1/2-(3/2)\log(3/4)}$。两个 $T$ 指数都小于 $-3/50$。

### M4　能抽出大素因子的情形

设 $P=P^+(v)>e^{16h}$，写 $v=Pu$，$e^j<P\le e^{j+1}$，$U=N/(qe^j)$，$r=L/2-j$。则 $u\asymp U$。在 $Z$ 内将 $P\nmid d$ 的项以 $b=u/d$ 翻面，$P\mid d$ 的项直接写 $d=Pb$。由平方自由性，恰得

$$
 Z=\mu(u)\sum_{b\mid u}\mu(b) F_q(L/2-\log u+\log b,\ell)
 -\sum_{b\mid u}\mu(b)F_q(L/2-\log P-\log b,\ell). \tag{M5}
$$

两项共同满足 $|\log b-r|\le 8h$。更精确地，第一项 $\log b=\log u-\log d=r-\log q+\log(u/U)+t_d$，其中 $0\le-\log(u/U)\le1+\log(3/2)$。第二项 $\log b=r-(\log P-j)-t_d$。可统一取 $D_b=\exp(r+7h)$，包括末段。于是

$$
 D_b^2/U=\exp(-j+14h+\log q)\ll e^{-h}
 \quad (j\ge16h-1).
$$

若 $r<-7h$ 根本无项。故 $\log U\ge L/3$、$\log(u/b)\ge L/4$ 对充分大 $N$ 成立。用 (M3) 第一式对两个和分别估二次矩，先把 $\ell$ 和两个对数位移作有界参数，得到均方 $\ll a^2/h$。这里格外重要的是翻面后不再把 $N-Pqu$ 的素性放入 $u$ 的二次矩。

对固定 $u$，$P,N-quP$ 同时为素数的个数，由二线性式上界筛至 $e^{j/100}$ 得

$$
 \ll W_0(N)W_0(q)W_0(u)\, e^j/j^2 .
$$

若 $(N,qu)>1$ 原问题无项。其余情形奇素数通常去两类，整除 $Nqu$ 时只去一类。可以用 (M3) 的分组，局部概率改为 $1/p$ 或 $2/p$，CRT 余项 $\sum_{d\le e^{8j/100}}2^{\omega(d)}\ll e^{j/5}$。应用上界时保留 $u$ 的支撑和 $P^+(u)\le e^{j+1}$，随后放宽 $P$。

以 (M4) 和二次矩作 Cauchy，这档的贡献

$$
 \ll \frac{\mathfrak S V}{j^2}
 (a/h)^{1/4} T^{-3/200} e^{-c'' L/j}. \tag{M6}
$$

对 $j\le L/4$，$T\gg L/h$，且 $\sum j^{-2}e^{-c''L/j}\ll 1/L$。对 $j>L/4$，$j^{-2}\ll L^{-2}$，而 $\sum_{-7h\le r\le L/4}\max(1,r/h)^{-3/200}\ll L(h/L)^{3/200}$。后一步处理 $P$ 接近 $\sqrt N$ 的边界。合并得到 (M2)，可把 $3/200$ 放松到 $1/100$。

### M5　所有素因子都小的情形

剩下 $P^+(v)\le e^{16h}$。末段 $h\in[1,2)$ 时，平方自由 $v$ 因素因子集合有限而有绝对上界，充分大的 $N$ 无项。普通切片 $D=\sqrt N e^{-h}$，$D^2/V\le e^{-15h/8}$。直接用 (M3) 第二式，得到在 $N-qv$ 为素数时 $Z^2$ 的总和 $\ll \mathfrak S V a^2/h^2$。还需一个独立的支撑计数

$$
 \#\{v\asymp V:\ P^-(v)\ge e^{a/8},\
 P^+(v)\le e^{16h},\ \mu^2(v)=1,\ N-qv\in I\cap\mathbb P\}
 \ll \frac{\mathfrak S V}{a L}(h/a)^{1/2}e^{-c L/h} . \tag{M7}
$$

先忽略光滑性。对 $v$ 筛到 $e^{a/8}$，对 $N-qv$ 筛到 $V^{1/100}$，同一分组上界筛给 $\ll\mathfrak S V/(aL)$。若要求光滑，则逐个乘入 $v$ 的素因子直到首次超过 $V^{1/4}$，因 $e^{16h}\le V^{1/4}$，得到 $v=tw$，$V^{1/4}<t\le V^{1/2}$。固定 $t$，同样两个筛条件落在 $w,N-qtw$ 上，代价 $\ll\mathfrak S W_0(t)V/(taL)$。这两次计数中的局部重合只来自 $Nqt$ 的素因子，若 $(N,qt)>1$ 则原行无项。区间长度至少为常数倍 $V^{1/2}$，余项可吸收。对 $t$ 求和，

$$
 \sum_t W_0(t)/t
 \le V^{-1/(64h)}
 \prod_{e^{a/8}\le p\le e^{16h}}
 (1+ W_0(p)p^{-1+1/(16h)})
 \ll (h/a)e^{-c_0 L/h}.
$$

取两界的几何平均即得 (M7)。最后与素数条件下的二次矩作 Cauchy，得

$$
 \ll \frac{\mathfrak S V}{L}
 (a/h)^{1/4}(L/h)^{1/2}e^{-c_1 L/h},
$$

也在 (M2) 内。两次放进素数条件各收一个 $\mathfrak S$，开平方后共收一次。至此 (M0) 的草稿闭合。

### 反面检查与复用

- 若先把每个除数取绝对值，(M3) 的 $a^2/h$ 消失。若不先抽最小素因子，$a=h$ 却没有粗数条件，(M4) 的 $1/a$ 也消失。两步不能分给两套不同的表。
- 若 $N-p$ 非平方自由，(M5) 的 $\mu(u/d)=\mu(u)\mu(d)$ 会失败。主稿在展开前乘了 $\mu^2(n)$，只舍弃真素数幂。本稿的符号为 Möbius，换成 Liouville 后要重算。
- 若把素数端换成无结构的非负权，固定 $u$ 后的双素数上界以及 (M7) 都要重新提供。只有普通的 Type I 边际并不授予它们。
- [离线核对](../rev/gen/X18/check.py) 检查有限代数、独立剩余类模型和指数预算。它不验证渐近误差、隐常数、符号条件或哥德巴赫猜想。
