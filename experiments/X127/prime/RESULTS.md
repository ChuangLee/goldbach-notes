# [B] X127 · 一个空行会压低多少段余类内积

[推过，用 Dirichlet GRH] 固定偶数 $N$。用同一份真素数表 $P(n)=1_{n\text{ 素}}\log n$，支撑在 $1\le n<N$。写 $G(N)=\sum P(n)P(N-n)$。取 $K\le\sqrt N$，在同一区间扣掉 Heath-Brown 的截断 Ramanujan 近似
$$
 B_K(n)=\sum_{r\le K}\frac{\mu(r)}{\varphi(r)}c_r(n),\qquad f=P-B_K.
$$
只看余类和 $F_q(a)=\sum_{n\equiv a\bmod q}f(n)$。记 $C_q=\sum_{a\bmod q}F_q(a)F_q(N-a)$，$U_q=\sum_{a\bmod q}F_q(a)^2$。对所有整数 $Q,H$ 满足 $N/K\le Q<N$、$1\le H\le Q$，有
$$
 \frac1H\sum_{Q<q\le Q+H} C_q
 =G(N)-N\mathfrak S(N)
 + O_\epsilon\!\left(N^\epsilon\left(K\sqrt N+N/\sqrt K+\frac{N^2}{QH}\right)\right).\tag{1}
$$
其中 $\mathfrak S(N)=\sum_{r\ge1}\mu(r)^2 c_r(N)/\varphi(r)^2$。

取固定 $0<\eta<1/4$，$K=\lfloor N^{1/2-\eta}\rfloor$，$Q\ge N/K$，$H\ge N^{1+\eta}/Q$，保留 $H\le Q<N$。若一行无表示，**每个**这样的模数段都有平均内积 $-N\mathfrak S(N)+o(N)$，同时
$$
 \frac1H\sum U_q=N\left[\log (N/K)-1-\gamma-\sum_p\frac{\log p}{p(p-1)}\right]+o(N).\tag{2}
$$
每个模数段至少有一个 $q$ 给 $C_q/U_q\le -(1-o(1))\mathfrak S(N)/\log(N/K)$，忽略 $U_q=0$ 项。平方总量再准也只用上了 (2)。反射下奇、偶两个投影的能量分别是 $(U_q-C_q)/2$ 和 $(U_q+C_q)/2$，被迫相差的正是这个次项。不同模数段的平均都重读同一条整数等式，不能把区间数乘进独立证据量。

## 1　换补除数

先留出 $n+m=N$。余者写成 $n+m-N=\pm kq$，$1\le k\le N/Q\le K$。设 $T(\alpha)=\sum f(n)e(n\alpha)$。固定符号和 $k$ 的和等于
$$
 \int_0^1 T(\alpha)^2 e(-N\alpha)
     \sum_{Q<q\le Q+H}e(\mp kq\alpha)\,d\alpha .
$$
以各个 $b/k$ 为心切成 $k$ 段。令 $\beta=\alpha-b/k$，内核至多 $\min(H,1/(2k|\beta|))$。下节给出
$$
 \frac1k\sum_{b\bmod k}\int_{-D}^D
 |T(b/k+\beta)|^2d\beta\ll ND\log^C(2N),
 \qquad 1/N\le D\le1.\tag{3}
$$
中心 $|\beta|\le1/N$ 用 $H$，因 $kH\le N$，总计 $O(N\log^C(2N))$。向外各二倍段同量级。加完所有 $k$，除以 $H$，得到 (1) 的末项。换成 $n-m=\pm kq$ 和 $|T|^2$ 同法处理 (2)。

## 2　(3) 的两边

写 $V(\beta)=\sum_{1\le n<N}e(n\beta)$。对 $k\le K$，若 $b/k$ 化简后的分母为 $s$，$P$ 和 $B_K$ 在这里的共同主项都是 $\mu(s)V(\beta)/\varphi(s)$。

**真素数。** 扣主项后，用模 $k$ 加法 Parseval，再用单位类乘法特征正交。左侧化成对 $\chi\bmod k$ 的平均
$$
 \int_{-D}^D\left|\sum_{n<N}(\Lambda(n)\chi(n)-1_{\chi=\chi_0})e(n\beta)\right|^2d\beta.
$$
非单位类素数幂总质量 $O(\log^2 N)$，把 $P$ 换成 $\Lambda$ 的差总质量 $O(\sqrt N\log^2 N)$，均符合 (3)。诱导到本原特征再删少数素因子同样处理。[Goldston–Vaughan，Lemma 2 及 pp. 13–14](https://personal.science.psu.edu/rcv4/personal/Publications/MONHOOE.pdf#page=13) 用 Gallagher 和 (4.4)，短和长 $1/(2D)$，中部为 $\ll ND\log^2(2kN)$，两端由 (4.2) 给 $\ll ND\log^4(2kN)$。$1/(2D)<1$ 时直接用 Parseval。

**截断表。** 把 $r$ 切成 $r\asymp R$。除掉恰好 $a/r+b/k=0\pmod 1$ 的主项。每个剩余频率系数 $\ll\log(2N)/R$。既约分数间距 $\gg R^{-2}$，每个 $b,\beta$ 除最近一项外，几何和绝对值加权相加 $\ll R\log^2(2N)$，够用因 $R^2\le N$。最近项的平方用该组所有剩余项的平方和控制。

固定 $r$，对所有 $a,b$，满足 $0<\|a/r+b/k\|\le t$ 的对数至多 $2tkr$，把 $a$ 放到全部余类后由等距和等重直接数出。距离 $\le 2D$ 的项各自积分 $|V|^2\ll N$，乘系数平方、加 $r$、除 $k$ 共 $\ll ND\log^2(2N)$。距离 $\asymp t>2D$ 的项各自积分 $\ll D/t^2$，同算共 $\ll(D/t)\log^2(2N)$。加完所有段即得 (3)。

## 3　留下的两条对角线

$B_K(n)=\sum_{d\le K,d\mid n}u_d$，$u_d=d\sum_{d\mid r,r\le K}\mu(r)\mu(r/d)/\varphi(r)\ll\log^2(2N)$。对 $P(n)B_K(N-n)$ 用 GRH 逐 $d$ 求 $n\equiv N\pmod d$，误差 $O(K\sqrt N\log^4(2N))$。主项在 $r$ 的单位类上平均 $c_r(N-a)$，得 $\mu(r)c_r(N)/\varphi(r)$。对 $B_K(n)B_K(N-n)$ 用两除数计数，误差 $O(K^2\log^4(2N))$，主项按周期平均，用 Ramanujan 和正交。两者主项均为 $N\sum_{r\le K}\mu^2(r)c_r(N)/\varphi^2(r)$。尾项用 $r^{1/2}$ 增权，素因子在 $p\nmid N$ 处为 $1+O(p^{-3/2})$，在 $p\mid N$ 处为 $1+O(p^{-1/2})$，合计 $\ll_\epsilon N^\epsilon$。

平方对角同算，把 $c_r(N)$ 换成 $\varphi(r)$。用 [Vaughan，(1.17) 与 Theorem 3(ii)](https://personal.science.psu.edu/rcv4/personal/Publications/newvm001.pdf#page=5) 的 $\sum_{r\le K}\mu^2(r)/\varphi(r)=\log K+\gamma+\sum_p\log p/(p(p-1))+O(1/\sqrt K)$ 和 $\sum P^2=N\log N-N+o(N)$ 得 (2)。

较短推法只到 $Q>N^{2/3+\epsilon}$。限 $H\asymp Q$，把模数段换成固定光滑权 $w(q/Q)$。换补除数后对 $w((n+m-N)/(kQ))$ Fourier 反演，逐特征 GRH 分部求和给平方损耗 $(1+|t|N/(kQ))^2$。截断表用同样的分部求和，零频模型误差可逐 $b$ 按分数间距给 $O(K\log^C(2N))$。加完 $k$ 后误差 $\ll N^3Q^{-3}\log^C(2N)$。式 (3) 把短和均方放回去，才可同时缩短模数段。

## 4　旧定理到哪一步

[推过] 把 (1) 的 $\mathfrak S$ 换成截断和 $\mathfrak S_K$，去掉 $N/\sqrt K$。在 $2\le K\le\log^A N$、$N/K\le Q<N$ 且 $N/\log^B N\le H\le Q$ 时，误差 $o(N)$ **无条件**。[Vaughan 的 §5](https://personal.science.psu.edu/rcv4/personal/Publications/newvm001.pdf#page=10) 对 $m+n>N$ 把外变量换为 $N-m$，对另一侧也这样做。余下至多 $K$ 个同余区间各有前缀差 $\ll N\exp(-c\sqrt{\log N})$（Theorem 2 对大前缀，小于 $\sqrt N$ 的前缀直接估）。外权总变动以 $\sum |f|\ll N\log^C N$ 计。两条对角线用 Siegel–Walfisz。同一论证给 (2)，条件另加 $K\to\infty$。

[依赖预印本: Droll，Lemma 2.3、Lemma 3.1、Prop. 2.5](https://hexagonmath.org/pdf/2611.01394v1#page=7) 反射对角与偶数 $\mathfrak S_K\ge1$ 已有。步窗均方扣的是随模变化的 $u_k$。本文 §2 换到共同 $B_K$，再把有号读数集中到任意短模数段。[OC-0105](https://gist.github.com/cyanseek/bff7a46ba6d24ee47862e1c73bdc187b#file-oc0105-log-displacement-md) 在二幂目标的两扇窗、素模长段、对数权下已把零位移单列。其余换元、条件和阅读范围见 [来源](sources.json)。

## 5　尖截断重放

[数值] 用 NumPy 运行 `python3 -B experiments/X127/prime/sharp.py`。读 [sharp.json](sharp.json)。取 $\eta=1/8$、$Q=\lceil N/K\rceil$ 和 $H=\lceil N^{1+\eta}/Q\rceil$，在 $(Q,2Q]$ 滑过全部长 $H$ 的整数块。$D=\sum f(n)f(N-n)$。六个偶数共 18775 块，$|\overline C-D|/N$ 最大为 0.016559（向上取整）。同一份数表先用线性卷积，再逐余类直接抽验全段两头与内部共四处，两法的 $C_q/N,U_q/N$ 差均小于 $10^{-8}$。

- $N=1021020$，$D/N-(G/N-\mathfrak S)$ 为 0.21745。换成 $\mathfrak S_K$ 后只有 0.01152。这里的主要误差来自截断奇异级数。
- $N=2^{20}$ 固定 $(5794,11588]$，整段 $(\overline C-D)/N$ 为 0.000175。只把 $K=181$ 换成 1，违反 $Q\ge N/K$，该值变为 43.481。

## 6　只从一个余类取模数

[推过] 在 $(Q,2Q]$ 里取连续 $J$ 个公差为 $d$ 的模数，$dN/Q\le K$ 时 (1) 仍成立，把均值分母及右端的 $H$ 换成 $J$。§1 的频率格换成 $b/(kd)$，至多一段有常数倍的端点问题，因 $dJ\le2Q$。§4 对数幂范围同样转移，只要 $J\ge N/\log^B N$。

[推过，无条件] **只按取样个数收费会出错。** 让 $p$ 沿奇素数增长，$N=2^p p$，$K=p-1$，$Q=\lceil N/K\rceil$。全段由 §4 有 $(\overline C-D)/N=o(1)$。改取同段内 $p\mid q$ 的 $J\sim Q/p$ 个模数，得到
$$
 \frac{\overline C_{p\mid q}-D}{N}\ \longrightarrow\
 \frac32\log 2\prod_{\ell>2,\ \ell\ {\rm prime}}
 \left(1-\frac1{\ell(\ell-1)^2}\right)\approx0.935456. \tag{4}
$$

固定 $k\le N/Q<p$，令 $u=kp$。区间 $I\subset[1,N)$ 内的 $f$ 在模 $u$ 的类 $a$ 上的和是
$$
 \frac{|I|}{u}W_u(a)+O_A(N\log^{-A}N),\quad
 W_u(a)=\frac{k}{\varphi(k)}1_{(a,k)=1}\frac{-c_p(a)}{p-1}.
$$
这是 Siegel–Walfisz 加 [Vaughan (1.8)、(1.11)](https://personal.science.psu.edu/rcv4/personal/Publications/newvm001.pdf#page=3)。模 $u$ 的单位类密度展开后，分母整除 $k$ 的项全被 $B_K$ 消掉，余下恰是 $pr,\ r\mid k$。这里 $u=O(\log^2 N)$，$A$ 任意。按周期求 $W_u(a)W_u(N-a)$ 的均值，因 $p\mid N$ 得
$$
 \frac1{p-1}\sum_{r\mid k}\kappa(r),\qquad
 \kappa(r)=\mu^2(r)c_r(2)/\varphi(r)^2.
$$
先固定 $n$，在 $m=N-n\pm kq$ 上用类和，再按 $n$ 的类分部求和，区间交长的变差为 $O(N)$。总共只加对数幂个误差项。每个符号下的带面积为 $k\int_Q^{2Q}(N-kt)_+\,dt$。两端的 $1/u$ 和周期求和给一个 $1/u$，故
$$
 \overline C_{p\mid q}-D=
 \frac{2}{pJ(p-1)}
 \int_Q^{2Q}\sum_{k\ge1}(N-kt)_+\sum_{r\mid k}\kappa(r)\,dt + o(N).
$$
固定 $r$ 对 $k=rj$ 求和，得 $N^2/(2rt)+O(N)$。$\sum|\kappa(r)|$ 收敛，且 $pJ(p-1)\sim N$，即得 (4)。保持原模数集合，把共同截断升至 $p(p-1)$，即恢复 $o(N)$。

[数值] [dyadic 与 restored](sharp.json) 中 $p=17$，$N=2228224$，$Q=139264$，全段 $-0.00001737$，只取 8192 个 17 的倍数变为 $0.851490$，将 $K$ 从 16 升至 272 后同一批倍数变为 $-0.00000526$。各次均按当时的 $B_K$ 重算 $D$。另存 $N=2p^a$ 的六次迁移。

## 7　同一目标，几乎每个单独的模数

[推过，用 Dirichlet GRH，依赖预印本 Zhou 等] 固定 $N^{5/16}\le K\le N^{1/2-\eta}$，$\eta>0$ 固定，$D=\sum f(n)f(N-n)$，$D_0=\sum f(n)^2$。给定 $(Q,2Q]$ 的**任意**非空模数子集 $A$，$1\le Q<N$，
$$
 \frac{1}{|A|}\sum_{q\in A}
 \frac{|C_q-D|^2+|U_q-D_0|^2}{N^2}
 \ll_\epsilon \frac{N^{11/8+\epsilon}}{Q|A|}.\tag{5}
$$
所以 $Q|A|\ge N^{11/8+\delta}$ 时，空行使 $A$ 中除去 $o(|A|)$ 个模数后，每个 $C_q=-N\mathfrak S(N)+o(N)$。可以只取素模，$Q\ge N^{11/16+\delta}$ 足够。每个 $N$ 可有不同的坏模数。

用 [Zhou 等，§2.2、Prop. 6.2](https://hexagonmath.org/pdf/2612.01454v1#page=25)，取 $Y=4N$，$M=\lfloor\sqrt Y\rfloor$。按 [X48 §5 式 (9)](../../../x/kg/research-X48-application.md) 的既约分数间距估计，光滑权下 $\widehat{\psi(\cdot/Y)B_M}$ 与各 Farey 格的单个主项一致到 $O(\sqrt N\log^C N)$。这里临时把 $B_M$ 定义到 $[1,Y]$。故 $\widehat{\psi(\cdot/Y)(\Lambda-B_M)}$ 的四次矩 $\ll_\epsilon N^{19/8+\epsilon}$。与 $V$ 卷积只付 $\|V\|_1\ll\log N$ 的范数因子，因 $\psi$ 在 $[0,1/2]$ 为 1，恰好截到 $[1,N)$。删素数幂只改 $O(\sqrt N\log^2 N)$。

换 $M$ 为 $K$，再用式 (9) 的非选定频率绝对值上界。选定项若分母 $r>K$，其四次矩总计至多 $\sum_{r>K}\varphi(r)^{-3}\int|V|^4\ll_\epsilon N^{3+\epsilon}/K^2$。因此 $\int|T|^4\ll_\epsilon N^{19/8+\epsilon}$。

套 [Vaughan，§7 p.23，(7.12) 前](https://personal.science.psu.edu/rcv4/personal/Publications/vrprapg.pdf#page=23) 的 Cauchy 与 Bessel 估计。对 $C_q-D$ 用 $T^2e(-N\alpha)$，对 $U_q-D_0$ 用 $|T|^2$，都只加 $q$ 的非零倍数上的 Fourier 系数。每个 $q$ 至多 $2N/Q$ 项，每个非零频率至多 $O_\epsilon(N^\epsilon)$ 次。平方总和至多 $N^{1+\epsilon}Q^{-1}\int |T|^4$，即得 (5)。

[数值] [single](sharp.json) 取 $N=2^{20}, K=181$，在 $(32768,65536]$ 的 3030 个素模上，$(C_q-D)/N$ 的均方根 0.04990，最大绝对值 0.19281。把实际全部非零位移的平方和代入最后一步，由于每个位移至多出现一次，均方根上界仍为 1.5400。

[灵感] 下一题只问能否独立上界反射奇投影的**次项**。任一模数段能把它压到 (2) 的半数再加 $(1-\delta)N/2$，即可排除空行。只改善总平方或缩短区间不支付这一步。
