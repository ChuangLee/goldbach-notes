# 07 · 数域一致 ABC 对二元哥德巴赫的杠杆

**就排除单个哥德巴赫例外而言，ABC 基本无用。** [用 ABC] 有一条逐个 $N$ 都适用的结论。任给一组**预先固定**的不同素数 $p_1,\ldots,p_s$，在充分大的 $N$ 处，$N-p_i$ 中至多两个是强幂数（powerful number，每个素因子的指数都至少为 2）。这个结论有带 $\operatorname{rad}N$ 的定量版。它允许所有余数都是无平方因子的合数。事实上，对任意这样的固定素数表，同时出现后一种情形的偶数有正密度，这一点无条件成立。见 §2。

例外集另有一条可证明的结构限制。若一个二进区间上有至少 $X^\alpha$ 个例外（固定 $\alpha>0$），这些例外之间的比值生成的乘法群秩至少为 $c_\alpha\log X$。它来自 Droll 的**任意阶**能量下界和经典 $S$-单位方程计数。单个例外满足这两套约束。见 §3。

核对日期为 2026-12-08。RH、Dirichlet GRH 和公告版 ABC 遵照工程设定作为定理使用。[用 ABC] 标出依赖 ABC 的结论。Vojta、有效子空间定理等是公告的独立条目，分别标出所用条目。下文自行拼合的推导按工程章程列作**推导草稿**，给出步骤，尚待独立验收。

## 1　原始公告到底说了什么

原帖发布于 2026-12-07 23:21:05 UTC。作者在第一项写的是 “abc (over number fields, uniform, optimal to first order, Szpiro, …)”，第四项是 “Vojta (Bombieri-Lang, …)”。从帖中的作者域名下载原包，SHA-256 为 **8320c39d8c43ba74d4ba5d3b2e3bb87a6340764d1c2e5d923d3f99f848636796**。逐件核得 41 个 Lean 文件、41 个顶层命题组合，每个的末尾定理都是 `theorem statement : Statement := sorry`。一个文件可以陈述多个合取项。这里核实了陈述和量词，原包只提供陈述。文末附录按原文件逐字列出涉及的声明，并给出定义行号。[作者原帖](https://x.com/__alpoge__/status/2130080183470411888) · [作者原包](https://alpo.ge/statements_only.tar.gz) · [Waterloo 逐文件索引](https://www.math.uwaterloo.ca/~mrubinst/alpoge_41_statements/)

### 1.1　$\mathbb Q$、同次数数域、任意次数数域

对正整数记 $\operatorname{rad}m=\prod_{\ell\mid m,\ \ell\ {\rm prime}}\ell$，空积为 1。令 $T_0(u)=u,\ T_{j+1}(u)=2^{T_j(u)}$，$\epsilon_n=1/(n+1)$，各下标 $n,t$ 为非负整数。对数域 $F$ 写 $d=[F:\mathbb Q]$、$\delta_F=\log|D_F|/d$、$L_d=1+\log d$。对 $x\in F\setminus\{0,1\}$，$h(x)$ 是绝对对数高度，$R_F(x)=d^{-1}\sum_{\mathfrak p}\log N\mathfrak p$，求和条件是 $x$ 或 $x-1$ 在 $\mathfrak p$ 不是单位。对互素正整数 $a+b=c$，$x=a/c$ 时 $h(x)=\log c,\ R_{\mathbb Q}(x)=\log\operatorname{rad}(abc)$。

| 原文件中的形式 | [用 ABC] 按原量词展开的不等式 |
|---|---|
| 有理整数，`NaturalInequalityAt` | 对每个 $n$，所有互素正整数 $a,b$ 同时满足 $c\le T_3(12n+90)\operatorname{rad}(abc)^{1+\epsilon_n}$。对任意 $\epsilon>0$，选 $\epsilon_n\le\epsilon$ 即有显式 $K_\epsilon=T_3(12n+90)$。 |
| 数域，`SharpInequalityAt` | 对每个 $d,n$，同时覆盖所有次数 $d$ 的 $F$ 及其中所有 $x$，$h(x)\le(1+\epsilon_n)(R_F(x)+\delta_F)+C(d,n)$。文件分别给 $C=T_3(((d+3)!)^{80(d+1)}(n+2)^{d+1})$ 和更小的 $C=T_2(((d+3)!)^{160}(n+2)^2)$。 |
| 相对版，`RelativeAt` | 对任意扩张 $F/k$，$r=[F:k]$，置 $M=((r+3)!)^{160}(n+2)^2$。有 $h(x)\le(1+\epsilon_n)(R_F(x)+\delta_F)+T_2(M)(\delta_k+L_{[k:\mathbb Q]}^{2^M})$。取 $k=\mathbb Q$ 得上行较小常数。 |
| 任意次数，`SlopeOneExplicit` | 置 $b_t=2^{\,2^{13}(t+2)}$、$c_t=T_2(2^{16}(t+2))$。同一组常数对所有 $F$ 给 $h(x)\le(1+\epsilon_t)R_F(x)+b_t\delta_F+c_t L_d^{b_t}$。`AbcInequalityFields` 末项另给 $h(x)\le(1+\epsilon_t)R_F(x)+c_t(\delta_F+L_d^{b_t})$。 |
| 任意次数，`SlopeTwoExplicit` | $h(x)\le(2+\epsilon_t)(R_F(x)+\delta_F)+2^{(4096(t+1))^{864}}L_d^{2^{60}}$。 |

所以“有效”在这些 ABC 式中都达到了**写出常数**的程度。“一阶最优”的根基、根判别式系数可同时取 $1+\epsilon_n$，此时加法常数依赖次数。次数可无界而各参数有统一公式时，要保留表中的次数项。把两种好处合起来，删去次数项并保留两个 $1+\epsilon$，会改变陈述。[原包，三份 AbcInequality 文件](https://alpo.ge/statements_only.tar.gz)

### 1.2　Vojta 的量词及显式性

**[公告另项，Vojta]** 取数域 $k$ 上光滑、整、固有（proper）的代数簇 $V$，典范除子 $K_V$、约化正常交叉除子 $D$、大除子 $A$。取 $\epsilon>0$。用绝对归一化的高度及一次截断计数，文件断言对 $P\in V(F)\setminus Z,\ F/k$ 有

$$
 h_{K_V}(P)+h_D(P)
 \ \le\ N^{(1)}_{D,S}(P)+\epsilon h_A(P)+\mathrm{err}(F).
$$

- 给定相对次数上限 $r$，有真闭集 $Z$。对每个有限的位集 $S$（可含无穷位）和所选 Weil 函数有常数 $C$。对**所有** $[F:k]\le r$ 及所有上述 $P$，可取 $\mathrm{err}(F)=\delta_F+C$。
- 不限次数，存在真闭集 $Z$ 和整数 $B$，均可先于 $S$ 和 $F$ 选取。给定 $S$ 和 Weil 函数后可取 $\mathrm{err}(F)=C(\log(2[F:\mathbb Q]))^B(1+\delta_F)$。两种情形的 $Z$ 均含声明所列除子的支撑。
- 显式合取项另给定描述簇和除子的数据 $\Delta$（大小 $g$）及局部高度的模数 $M_0$。置 $G(g)=T_5(10^{16}(g+1)^5)$、$U(b,j)=T_3((j+2)^{\,2^{\,2\cdot10^{15}(b+1)^5}})$、$j=\lfloor\epsilon^{-1}\rfloor$，以及 $W=(8+\epsilon)\log M_0+2(\log 2+\sum_{v\in S}\log Nv)$（无穷位的 $\log Nv=0$）。有界次数取 $B=U(g+r[k:\mathbb Q],j)$、$C=B+W$。任意次数取 $B=U(g,j)$、$C=2^B(B+W)$。要避开的集合是 $\Delta.\mathrm{exceptional}(\max(G(g),B))$。文件对合法 Weil 函数断言模数存在。把 $S$、除子、数据大小或次数上限随 $N$ 改动时，原来的常数及例外集不能直接沿用。[原包，VojtaConjecture.lean 322–359、375–388 行](https://alpo.ge/statements_only.tar.gz)

## 2　直接研究余数 $b=N-p$

### 2.1　单个余数，何时真有约束

设 $N\ge4$ 偶，$R=\operatorname{rad}N$。若 $p\mid N$，余数为 $p(N/p-1)$，原始三元组须写成 $1+(N/p-1)=N/p$。余数为素数恰在 $N=2p$，此时 $p+p$ 已解原问题。另有 $p=N-1$ 时余数为 1，讨论“全为合数”时应限 $p\le N-2$。以下取 $p\nmid N,\ b=N-p\ge2$，三数两两互素。

**[用 ABC]** 对每个这样的 $p$ 单独有

$$
 \operatorname{rad} b\ \ge\ { (N/K_\epsilon)^{1/(1+\epsilon)}\over pR},
 \qquad
 {b\over\operatorname{rad} b}
 \ \le\ K_\epsilon^{1/(1+\epsilon)}\,pR\,N^{\epsilon/(1+\epsilon)}. \tag{1}
$$

第一式是 $N\le K_\epsilon(p\,\operatorname{rad} b\,R)^{1+\epsilon}$ 移项，第二式用 $b\le N$。两种不同的“幂”条件由此得到具体门槛。

- **[用 ABC]** 若 $u^j\mid b,\ j\ge2$，则 $u^{j-1}\le b/\operatorname{rad}b$，可代入 (1)。若 $b$ 的**每个**素因子指数都 $\ge j$，则 $\operatorname{rad}b\le N^{1/j}$，故 $pR\ge K_\epsilon^{-1/(1+\epsilon)}N^{1/(1+\epsilon)-1/j}$。因此 $p\le N^\alpha,\ R\le N^\beta,\ \alpha+\beta+1/j<1$ 时，选取足够小的 $\epsilon>0$ 即可对充分大的 $N$ 排除这样的 $b$。例如 $N=2^m$ 且 $p$ 为固定奇素数，$\operatorname{rad}(2^m-p)\gg_{p,\eta}(2^m)^{1-\eta}$ 对每个 $\eta>0$ 成立。
- **[初等]** 在中央窗口 $p\ge N/3$ 时，$pR\operatorname{rad}b\ge4p\ge N$，连最有利的 $K=1,\epsilon=0$ 也自动满足。只要 $b$ 无平方因子，任何位置都有 $p\,\operatorname{rad}b=pb\ge p+b=N$。这同时涵盖素数和两个不同大素数的乘积。合数有因子 $\le\sqrt N$ 只控制**最小**素因子。该因子出现一次时，整个根基可以等于 $b$。
- **[用 ABC]** 若互素 $a+b=N$ 的三个数全由 $S$ 中的素数构成，则 $N\le K_\epsilon(\prod_{\ell\in S}\ell)^{1+\epsilon}$。若三者都 $y$-光滑，则 $\log N\le\log K_\epsilon+(1+\epsilon)\vartheta(y)$。由素数定理，沿高度趋于无穷的原始解有 $\liminf P^+(abN)/\log N\ge1$，其中 $P^+$ 是最大素因子，$\vartheta(y)=\sum_{\ell\le y,\,\ell\ {\rm prime}}\log\ell$。这个下界限制**整个三元组**的最大素因子，不能由 $b$ 有一个小因子触发。任一个中央素数已使该检验通过。若只知道 $a,b$ 是 $y$-光滑，所得上界为 $\log N\le\log K_\epsilon+(1+\epsilon)(\vartheta(y)+\log R)$。这也解释了为什么不能把 ABC 当成给定 $N$ 的光滑分拆数渐近式。[Lagarias–Soundararajan](https://arxiv.org/abs/0911.4147)

就**全部**位移而言，初等计数已经给出 $\#\{p<N:N-p\text{ 为强幂数}\}\ll\sqrt N$。每个强幂数可写为 $u^2v^3$，其中 $v$ 无平方因子，把 $\sqrt{N/v^3}$ 对 $v$ 求和即可。[用 ABC] 式 (1) 有时还能对**指定的** $p$ 排除强幂余数。

**[已知定理+出处]** 若问的是解的**个数**，固定 $S$ 有更直接的无条件回答。在 $\mathbb Q_{>0}^{\times}$ 的 $S$-单位群 $U_S$ 中数 $a,b$，把方程写成 $(1/N)a+(1/N)b=1$。两项均正，解自动非退化。令 $S$ 只记有限素数，坐标群 $U_S^2$ 的秩是 $2|S|$。§3 的单位方程定理给有序解数 $\le\exp(12^6(2|S|+1))$，甚至无需假设 $N$ 是 $S$-单位。若只知道每个合数余项各自有一个小素因子，余下的素因子和 $p$ 都可变，无法选取这里所需的共同小 $S$。[Evertse–Schlickewei–Schmidt](https://arxiv.org/abs/math/0409604)

### 2.2　一组固定余数，根基乘积的下界

**[用 ABC] [已知定理的直接推论，推导草稿]** 固定非空的不同素数集合 $P=\{p_1,\dots,p_s\}$。对任意 $\eta>0$ 和所有 $N>2\max P$，有

$$
 \operatorname{rad}\!\left(N\prod_{p\in P}(N-p)\right)
     \gg_{P,\eta}N^{s-\eta},
 \qquad
 \prod_{p\in P}\frac{N-p}{\operatorname{rad}(N-p)}
     \ll_{P,\eta} R\,N^\eta . \tag{2}
$$

**[用 ABC]** Granville 的推论 1 给出，对固定无重根 $g\in\mathbb Z[X]$ 及 $g(m)\ne0$，$\operatorname{rad}|g(m)|\gg_{g,\eta}|m|^{\deg g-1-\eta}$。取 $g(X)=X\prod_{p\in P}(X-p)$ 得第一式。利用 $\operatorname{rad}(N\prod(N-p))\le R\prod\operatorname{rad}(N-p)$ 与 $\prod(N-p)\le N^s$ 得第二式。各余数即使有公共素因子也成立。所得上界只含 $R$ 的**一次方**，逐个相乘 (1) 会引入 $R^s$。[Granville，Corollary 1 及 Theorem 7](https://dms.umontreal.ca/~andrew/PDF/polysq3.pdf#page=5)

**[用 ABC] 固定 $P$ 时的有效性。** 对给定正有理 $\eta$，还可原则上计算 (2) 的常数。Granville 用一个次数 $d_0$ 的有理 Belyĭ 映射把 $\{0,\infty\}\cup P$ 送进 $\{0,1,\infty\}$。枚举有理函数并检验分歧值和有限点像，存在性保证搜索终止。把映射写作互素齐次整形式 $A/C$，令 $B=C-A$。$ABC$ 的不同线性因子在代数闭包上有 $d_0+2$ 个，其中 $s+2$ 个来自 $YX\prod_{p\in P}(X-pY)$。在 $(N,1)$ 处，其余因子的乘积（清除固定分母后）为 $O_P(N^{d_0-s})$，数值的公共因子由固定结式控制，且最大坐标 $\gg_P N^{d_0}$。对约成原始的 $A+B=C$ 用 §1.1 的显式整数界，得到指数 $s-d_0\epsilon/(1+\epsilon)$，取 $d_0\epsilon<\eta$。系数、高度比较和有限个零值均可逐项计算。这个有效性只针对给定素数表。[Granville，§§2–3、引理 1–2](https://dms.umontreal.ca/~andrew/PDF/polysq3.pdf#page=7)

**[用 ABC]** 因此若其中 $b_0$ 个余数满足 $(N-p)/\operatorname{rad}(N-p)\ge N^\sigma$（$\sigma>0$），则 $b_0\sigma\le \log R/\log N+\eta+O_{P,\eta}(1/\log N)$。强幂数给出的单个因子至少为 $(N/2)^{1/2}$，三个就超过 (2) 的上界（取 $\eta<1/2$）。更一般地，由同一多项式估计或 Granville 定理 7，在趋于无穷的任意固定长度区间内最终至多有两个强幂数。若 $N$ 本身也是强幂数，则 $R\le\sqrt N$，同一论证允许至多一个强幂余数。这些估计对每个充分大的 $N$ 成立，包括假想例外。常数依赖预选的 $P$。[Granville](https://dms.umontreal.ca/~andrew/PDF/polysq3.pdf#page=6)

**[公告另项，Vojta] [用 ABC]（(2) 的两种独立推法）** 在 $\mathbb P^1$ 取点 $t=N$，边界 $D=\{\infty,0,p_1,\ldots,p_s\}$，$A$ 取次数 1。由于 $\deg(K+D)=s$，左侧为 $s\log N+O_P(1)$。把无穷位及标记点碰撞的有限个坏素数收入 $S$，一次截断计数至多为 $\log\operatorname{rad}(N\prod(N-p_i))+O_P(1)$。真闭例外集在这条曲线上只有有限个点。代入 §1.2 又得 (2)。对单个可变的分拆，改用 $t=p/N,\ D=\{0,1,\infty\}$，则有 $(1-\epsilon)h\le R_{\mathbb Q}+O(1)$，重新选取 $\epsilon$ 即回到 (1) 的高度—根基形式。把所有 $p<N$ 列成一个随 $N$ 改变的边界，既失去固定常数，也仍只截断重数。

**[无条件，推导草稿]** 对任意固定 $P$，使**所有** $N-p$ 同时为无平方因子合数的偶数 $N$，在全体正整数中有自然密度

$$
 d(P)=\frac{2-\mathbf1_{2\in P}}4\prod_{\ell>2\ {\rm prime}}
       \left(1-\frac{\nu_\ell}{\ell^2}\right)>0,\qquad
 \nu_\ell=\#\{p\bmod\ell^2:p\in P\}.
$$

在模 4 的两个偶数类中，只有 $2\in P$ 时须剔除类 2。对奇素数 $\ell$，剩余类 0 始终可用，因为素数 $p$ 都不是 $\ell^2$ 的倍数。中国剩余定理给出截到 $\ell\le z$ 的乘积，$\nu_\ell\le s$ 保证无穷乘积为正。在 $N\le X$ 中，某个正余数被 $\ell>z$ 的平方整除的个数至多为 $O_s(X/z+\sqrt X)$，直接对 $z<\ell\le\sqrt X$ 加 $s(X/\ell^2+1)$ 即得。先令 $X\to\infty$ 再令 $z\to\infty$，得到各余数同时无平方因子的密度。再删去有余数为素数或 1 的 $N$，至多删去 $s(\pi(X)+1)=o(X)$ 个，密度不变。这个构造中的其他素数仍可给出哥德巴赫表示。

**[已知定理+出处]** 对真正随 $N$ 增长的全体位移，定量陈氏定理给 $\#\{p<N:\ p\ \text{素},\ 1\le\Omega(N-p)\le2\}\gg N/\log^2N$（充分大偶数，$\Omega$ 按重数计素因子，$\omega$ 只计不同素因子）。若 $N$ 是例外，删去至多 $\sqrt N$ 个 $N-p=l^2$、至多一个余数 1 及至多 $\omega(N)$ 个 $p\mid N$，仍有 $\gg N/\log^2N$ 个 $p$ 使 $N-p=uv,\ u\ne v$ 为素数。对这些余数，(1) 的根基检验全部自动通过。即使只要求找到 $N=p+\text{无平方因子数}$，Dudek 已经无条件处理了每个 $N>2$（允许 1）。[Bordignon–Johnston–Starichkova，定理 3](https://arxiv.org/abs/2207.09452) · [Dudek](https://arxiv.org/abs/1410.7459)

## 3　例外集的大加性能量能否与乘法结构冲突

**[已知定理+出处，工程 GRH]** 令 $\mathcal E$ 为没有两素数表示的偶数 $N\ge4$ 的集合，表示允许相等素数。写 $E(X)=\#(\mathcal E\cap[4,X])$，$\theta_0=29/225$，$A\subseteq\mathcal E\cap[X,2X]$，$m=|A|$。Droll 定理 1.1 给 $E(X)\ll_\eta X^{\theta_0+\eta}$。定理 1.2 进一步给出，对每个固定整数 $k\ge1$ 和 $\eta>0$，$X\ge X_0(k,\eta)$ 时

$$
 E_k(A)=\#\{(a,b)\in A^k\times A^k:\textstyle\sum_{i=1}^k a_i=\sum_{i=1}^k b_i\}
 \ \ge\ m^{2k}X^{-\theta_0-\eta}. \tag{3}
$$

这是有序计数，包含置换及重复项。当 $m^k\le X^{\theta_0+\eta}$ 时，光是 $a_i=b_i$ 的 $m^k$ 个解就够。特别是 $k=2$ 时，所有 $A$ 都有 $2m^2-m$ 个置换解，切勿直接把 (3) 的右侧当作非退化四元组数。[Droll，§1 定理 1.1–1.2](../refs/droll-exceptional-0129.txt)

**[已知定理+出处，下列拼合为推导草稿]** 设 $A\subset u\Gamma$，其中 $\Gamma\subset\mathbb Q_{>0}^{\times}$ 的秩为 $r$，群和陪集均可随 $X$ 变化。Evertse–Schlickewei–Schmidt 对 $d$ 项单位方程的非退化解数给出上界 $\exp((6d)^{3d}(\rho+1))$，$\rho$ 为**坐标乘积群**的秩。对非置换的 $a+b=c+e$，除以 $e$ 得 $a/e+b/e-c/e=1$。正数条件使任何零子和都意味着两边有相等项，从而是置换解。这里 $d=3,\rho\le3r$。每种比值至多有 $m$ 个尺度。因此

$$
 E_2(A)\ \le\ 2m^2-m+m\exp(18^9(3r+1)).
$$

同理，对 $2k$ 个带符号的项分块，使每块和为零而没有真零子和。每块至少两个位置，故至多 $k$ 块。每块选一个基准项（至多 $m$ 种），除以它，余下至多 $2k-1$ 个比值落在 $\Gamma$。两项块只有一种比值，较大的块用上述单位方程界。分块方式仅依赖 $k$。于是存在只依赖 $k$ 的 $C_k$，使

$$
 E_k(A)\le e^{C_k(r+1)}m^k,\qquad
 m^k\le e^{C_k(r+1)}X^{\theta_0+\eta}\quad(m>0,\ A\subseteq\mathcal E).
 \tag{4}
$$

若 $m\ge X^\alpha$，选固定 $k,\eta$ 使 $k\alpha>\theta_0+\eta$，即得 $r\gg_\alpha\log X$。等价地，对 $r=o(\log X)$ 的例外子集，$m=X^{o(1)}$（非空时）。对一个固定有限 $S$，甚至直接数整数 $S$-单位的非负指数就有 $m\le(1+\log_2(2X))^{|S|}$。这进而限制了**一批**例外能共同占用的乘法群。(4) 在 $m=1$ 时总是相容。整个推导无需 ABC 或新公告的有效子空间定理。[Evertse–Schlickewei–Schmidt，定理 1.1](https://arxiv.org/abs/math/0409604) · [Droll，定理 1.2](../refs/droll-exceptional-0129.txt)

**为什么 $2^j p$ 不提供这个秩上界。** 单个整数的不同素因子数 $\le2$，并不限制一组整数的共同素数支撑。对 $m$ 个不同奇素数 $p$，$4p$ 之间的比值生成的群秩为 $m-1$，固定 $p_0$ 后，其余 $p/p_0$ 在各自的 $p$ 处赋值为 1，彼此乘法独立。即便每个四元组单独只动用至多五个素数，不同四元组所用的群也不同，不能共用一次单位方程计数。四项关系约去 4 就是 $p_1+p_2=p_3+p_4$。若 $j$ 固定而 $p$ 增长，$\operatorname{rad}(2^jp)=2p\asymp 2^jp$（$j\ge1$，渐近常数依赖 $j$）。反过来当 $j$ 很大、$p$ 很小时，(1) 确实约束小素数位移的重复因子 [用 ABC]，也仍允许无平方因子的合数。

**[无条件，形状检验]** 取 $H=\lfloor X^{\theta_0}\rfloor$。由素数定理，$[X,2X]$ 有 $\gg X/\log X$ 个 $4p$，分成长度至多 $H$ 的区间，至少一段含 $\gg H/\log X$ 个。对这段中**任意子集** $B$，其 $k$ 项和至多取 $kH+1$ 个值，由 Cauchy 得 $E_k(B)\ge |B|^{2k}/(kH+1)$。对任意固定 $k,\eta$ 及充分大 $X$，它满足 (3) 的下界。这个集合的构造只用了乘法形状，已能满足 Droll 对所有子集的能量要求。至于实验所提的 $2p$，Droll 的表示允许两个素数相等，所以 $2p=p+p$ 直接排除了整族。

**[数值证据]** E1 在 $4\le N\le10^8$ 的全部偶数上测得正表示数。最后一个二进区间的最低 $r/HL$ 是 $0.992934$，对应 $69\,071\,966=2\cdot1181\cdot29243$，该区间最低的五项均有至少两个不同奇素因子。E3 的 17 个模数中，7 个 $2p$ 是按族预选的，另有 6 个 $210p$。其单位群窗口还删去了 $p+p$。两实验都没有把假想反例限制到低秩群。[E1 §D 低尾表](../experiments/E1-structure-residual/RESULTS.md) · [E3 取样与归一化](../experiments/E3-character-energy/RESULTS.md)

**公告中作用于加性关系的加强项**

- **[公告另项，Vojta]** 把四元组除以共同 gcd 后投影到 $H=\{x_1+x_2=x_3+x_4\}\simeq\mathbb P^2$。四条坐标线在 $H$ 上为正常交叉，$K_H+D\sim\mathcal O(1)$。取 $A=\mathcal O(1)$，对真闭集以外的原始正坐标点，所得是 $(1-\eta)\log\max x_i\le\log\operatorname{rad}(\prod x_i)+O_\eta(1)$。坐标边界、置换线、共同尺度及可能的其他例外子簇须另处理。四个不同的同量级素数给右侧约四倍于左侧所需的对数高度。它限制的是小根基点，没给通常四元组的计数上界。
- **[公告另项，有效子空间定理、四项幂方程]** 前者对指定局部线性型及指定位集 $S$，在原文的小乘积条件和高度门槛成立时，把点放进有界高度的超平面。门槛含 $\sum_{\mathfrak p\in S}\log N\mathfrak p$。例如在有理数上取 $x_i\le2X$ 的坐标，只要 $S$ 已含一个 $\ell\asymp X$，原文高度门槛中的大系数乘 $\log\ell$ 就超过这些点的射影对数高度。取递增的 $S$ 包含各 $N_i$ 的大素因子，或仅指出四点已经满足一个线性等式，都不能验证那些条件。后者管 $\sum c_i x_i^j=0,\ j\ge7,\ j\ne8$，要求各 $c_i\ne0$ 并排除两项抵消，界中计入系数高度和坏素处。Droll 的加性方程中每个变量的幂次都是 1。把 $N_i$ 放进可变系数，或开 $j$ 次根放进新数域，都要计入相应系数或域判别式。[原包，EffectiveSubspace 与 FourTermEquation](https://alpo.ge/statements_only.tar.gz)
- **[公告另项，Erdős–Szemerédi]** 有限集 $B$ 在有界次数数域中满足 $\max(|kB|,|B^{(k)}|)\gg_{k,d,\eta}|B|^{k-\eta}$（$k\ge2$，后者为 $k$ 重乘积集）。即使能证明和集小，乘积集仍可大。刚举的 $4p$ 集合，其二重乘积集有 $m(m+1)/2$ 个值。并且 Cauchy 给的是 $|kB|\ge |B|^{2k}/E_k(B)$，由能量下界不能反推整个和集小。公告的三集合版本也允许由乘积一侧兑现下界。[原包，ErdosSzemeredi.lean 43–54 行](https://alpo.ge/statements_only.tar.gz)

## 4　Frey 曲线、变换数域与零点

### 4.1　把根基换成导子

**[初等计算、椭圆曲线局部极小理论]** 考虑互素正奇数 $a+b=N$，先允许 $b$ 为合数。在 $E:y^2=x(x-a)(x+b)$ 的给定整模型上，

$$
 \Delta=16(abN)^2,\qquad c_4=16(a^2+ab+b^2).
$$

每个奇素数 $\ell\mid abN$ 只整除 $a,b,N$ 中的一项，且 $\ell\nmid c_4$，故模型在此极小、乘法约化、导子指数为 1。其余奇素数处好约化。在 2 处 $v_2(c_4)=4$，极小化至多从判别式中约掉 $2^{12}$。因此

$$
 |\Delta_{\min}|=2^{\,4-12t}(abN)^2\quad(t=0\ \text{或}\ 1),
 \qquad \mathfrak f_E=2^{f_2}\!\!\prod_{\ell\mid abN,\ \ell>2}\ell.
$$

这里 $f_2$ 是局部导子指数，有绝对上界。不能把给定模型的 $\Delta$ 一概当作极小判别式。特别地 $|\Delta_{\min}|\asymp (abN)^2,\ \mathfrak f_E\asymp\operatorname{rad}(abN)$。[Frey 曲线的局部不变量，§1.1](https://www.numdam.org/article/JTNB_1999__11_1_173_0.pdf#page=7) · [Goldfeld，§4](https://www.math.columbia.edu/~goldfeld/ABC-Conjecture.pdf#page=7)

**[用 ABC] [公告另列 Szpiro]** 通常的结论是 $|\Delta_{\min}|\ll_\eta\mathfrak f_E^{\,6+\eta}$，在这族上就是 $(abN)^2\ll_\eta\operatorname{rad}(abN)^{6+\eta}$。公告的有理加强式还控制极小模型的 $\max(|c_4|^3,c_6^2,1728|\Delta|)$。令 $e=1/(n+6),\ K=T_3(12n+150)$，上界是 $6^{12}\{K(36\mathfrak f_E)^{1+e}\}^{6/(1-5e)}$。因极小模型的 $c_4\asymp N^2$，让 $n$ 充分大，得到的也只是 $N\ll_\eta\operatorname{rad}(abN)^{1+\eta}$。[原包，SzpiroConjecture.lean](https://alpo.ge/statements_only.tar.gz)

**[用 ABC] [公告另项，Szpiro 的数域版]** 在次数 $d$ 的 $F$ 上，设 $\Delta_{\min}$ 是极小判别式理想，$\mathfrak f_E^\flat$ 在好、乘法、加法约化处的指数分别为 $0,1,2$。对 $m\ge0$，原文件给

$$
 \frac{\log N_{F/\mathbb Q}\Delta_{\min}}d\le
 (6+\epsilon_m)\left(\frac{\log N_{F/\mathbb Q}\mathfrak f_E^\flat}d+\delta_F\right)
 +7T_{100(d+1)}(d+36m+40)+72 .
$$

$\mathfrak f_E^\flat$ 可小于含野分歧部分的完整导子。特化到 $\mathbb Q$ 也足以给出上段的通常判别式界。[原包，SzpiroConjecture.lean 48–63、79–87 行](https://alpo.ge/statements_only.tar.gz)

对 $a=p,\ b=q$ 为不同奇素数，$\mathfrak f_E\ge pq\ge N$，故甚至 $|\Delta_{\min}|\le16(pqN)^2\le16\mathfrak f_E^4$ 是初等的。改取 $a=p,\ b=uv$ 为无平方因子的奇合数且 $p\nmid N$，同样有 $\mathfrak f_E\ge pb\ge N$，极小 $c_4^3\ll N^6$。构造曲线的第一步已经要选分拆。曲线对这两类分拆都存在，局部导子在不同素因子处都只计一次。若 $p=q$，原问题已经解决，互素计算不适用。

**[公告另项，Vojta 在 Frey 族上的特化]** 把三个根 $-b,0,a$ 送到 $0,b/N,1$。带有序 2-挠点的模曲线 $X(2)$ 的 Legendre 参数可取 $\lambda=b/N$，$j=256(a^2+ab+b^2)^3/(a^2b^2N^2)$。去掉三个尖点正是 $\mathbb P^1\setminus\{0,1,\infty\}$，其有理点在有限位的截断项为 $\log\operatorname{rad}(abN)$（变更整模型只涉及有界的坏位修正）。故这一族的 Vojta 高度检验回到 (1)。原包的有效 Shafarevich 声明 `SmallModel` 要求曲线亏格至少为 2。椭圆曲线自身的经典 Shafarevich 有限性则要固定坏约化集，$p$ 以及 $N-p$ 的素因子都随分拆变动。[原包，VojtaConjecture 与 EffectiveShafarevich](https://alpo.ge/statements_only.tar.gz)

**[数域一致性的检验]** 企图通过扩域压低这些三元组的根基时，必须保留根判别式。对原来定义于 $K$ 的 $x\ne0,1$ 及 $L/K$，有

$$
 R_L(x)+\delta_L\ \ge\ R_K(x)+\delta_K .
$$

确实，在 $R_K$ 支撑上的 $\mathfrak p$，根基减少的量是 $[L:\mathbb Q]^{-1}\log N\mathfrak p\sum_{\mathfrak P\mid\mathfrak p} f_{\mathfrak P}(e_{\mathfrak P}-1)$。相对不同理想（different）的局部指数至少为 $e_{\mathfrak P}-1$，相对不同理想对 $\delta_L-\delta_K$ 的贡献补足了它。高度本身不变。对同一个有理点，单纯添加分歧以压低根基不会加强一阶界。若另造代数点，需要从 $N-p$ 合成推出可利用的高度与截断计数之差。公告本身没有这样的估计。[Granville–Stark，式 (1) 后的注](https://wstein.org/people/granville/seigel.pdf#page=2)

### 4.2　Granville–Stark 的精确输入与 M4 所需输出

**[用 ABC]（仅指 GS 强一致假设）** Granville–Stark 的式 (1) 要求对所有数域 $F$ 的非零三元组 $a+b+c=0$，

$$
 H(a,b,c)\ll_\epsilon(\Delta_F\,N_F(a,b,c))^{1+\epsilon},
 \qquad \Delta_F=|D_F|^{1/[F:\mathbb Q]},
$$

其中 $H$ 是乘性射影高度，$N_F$ 是归一化乘性根基，隐含常数**只依赖** $\epsilon$。取 $x=-a/c$，此根基与 §1.1 的相同，$\log H$ 与 $h(x)$ 相差至多 $\log 2$。其定理 1 和 2 给出，对负基本判别式 $-d$，

$$
 h(-d)\ \ge\left(\frac{\pi}{3}+o(1)\right)\frac{\sqrt d}{\log d}
     \sum_{(a,b,c)\ {\rm reduced},\, b^2-4ac=-d}\frac1a,
 \quad L(\beta,\chi_{-d})\ne0\quad(1-c_0/\log d<\beta\le1,\ \beta\in\mathbb R)
$$

（某个绝对 $c_0>0$）。对象是虚二次域对应的本原二次特征。其 CM 辅助域可含 Hilbert 类域，次数随类数增长。例如在 $(-d,6)=1$ 的情形可用虚二次域的 Hilbert 类域 $F$，这时 $[F:\mathbb Q]=2h(-d)$ 而 $\delta_F=\tfrac12\log d$。固定次数式的 $C([F:\mathbb Q],n)$ 不能当作 $O_\epsilon(1)$。不限次数式又含 $(1+\log[F:\mathbb Q])^{b_t}$，不能在这条论证要求的 $\log d$ 主尺度内直接吸收。§1.2 的不限次数误差也有这一问题。故原论文的黑箱蕴含应保留原假设。本文没有从已公布公式单独推出该强一致式。工程 GRH 已独立排除所有本原实特征的近 1 例外零点。[Granville–Stark，§§1–2、定理 1–3](https://wstein.org/people/granville/seigel.pdf)

**[用 ABC]（仍指 GS 强一致式）** 上式的约化型和含 $a=1$ 项。由类数公式 $L(1,\chi_{-d})=2\pi h(-d)/(w_{-d}\sqrt d)$，其中 $w_{-d}$ 为单位根个数，得 $h(-d)\gg\sqrt d/\log d,\ L(1,\chi_{-d})\gg1/\log d$，保留型和还可以更强。在本工程内，对单个本原非主特征已有 GRH 下的 Littlewood 界 $|L(1,\chi)|\gg1/\log\log q$（大导子 $q$）。GS 自身的定理 3 加 GRH 下的 $L'/L(1,\chi_{-d})=O(\log\log d)$ 也给上述带型和的一阶结论。公告 `ClassGroupsAndFields` 中的类群挠元上界是另一陈述。以上输入均无奇偶特征族的二次带符号平均。[Granville–Stark](https://doi.org/10.1007/s002229900036) · [Lamzouri–Li–Soundararajan，定理 1.5](https://arxiv.org/abs/1309.3595)

**[本工程已证，证明在 proofs/]** 取 M4 规定的对称光滑中央权 $w$，$I_w=\int w$，$W(\gamma)=\int w(u)u^{-1/2+i\gamma}\,du$。P2 对角化后的 M4 定理 A 是

$$
 \frac{\varphi(N)G(N)}N=I_w^2+Z(N)+O_w(N^{-1/2}\log^2N),\qquad
 Z(N)=\frac1N\sum_{\chi\ne\chi_0\bmod N}\chi(-1)
       \left|\sum_{\gamma_{\chi^*}}W(\gamma_{\chi^*})N^{i\gamma_{\chi^*}}\right|^2 .
$$

零点按重数计。每个平方含**同一本原 $L$ 函数内**的零点对，再对特征族作带符号的和。此式没有不同 $\chi,\chi'$ 的交叉乘积。对每个充分大偶数若有 $Z(N)\ge-I_w^2+\delta$（固定 $\delta>0$），便有中央两素数表示。无中央表示则 $Z(N)=-I_w^2+O_w(N^{-1/2}\log^2N)$。反向不能由误差带判定。单一 $L(1,\chi)$ 或单一零点的实部只是一阶数据。公告所列 ERH、Artin 全纯性和 Dedekind 商的全纯性，也均未给低位零点纵坐标的间距、重数控制或上述相位 $e^{i(\gamma-\gamma')\log N}$ 的带符号次项。Vojta 控制的代数点须给定簇、除子和高度，没有已知构造把这些加权零点对转换为满足其条件的点。没有从 ABC 或 Vojta 到这个 $\delta$ 的已知估计。依赖**存在** Siegel 零点的相关结果在本工程的 GRH 设定下也不能启用。[P2](../proofs/P2-energy-parity.md) · [M4，定理 A、推论 B](../proofs/M4-zero-pair-criterion.md) · [Matomäki–Merikoski](https://arxiv.org/abs/2112.11412)

## 5　其他经典推论的逐项筛查

| 条目 | 能推出的精确方向 | 对二元哥德巴赫的用途 |
|---|---|---|
| [用 ABC] 非 Wieferich 素数 | 对固定整数 $a\ge2$，$p\le X,\ p\nmid a,\ a^{p-1}\not\equiv1\bmod p^2$ 的素数有 $\gg_a\log X$ 个。 | 控制固定底数下的乘法同余，既没有得到 Wieferich 素数无穷，也没有任何关于同一个 $N-p$ 的结论。[Silverman](https://doi.org/10.1016/0022-314X%2888%2990019-4) |
| [用 ABC] 无平方因子值的密度 | 固定非恒定、无重根 $f\in\mathbb Z[x]$，无固定素数平方因子。整数 $n$ 中 $f(n)$ 无平方因子的密度为 $\prod_l(1-\rho_f(l^2)/l^2)>0$，$\rho_f$ 数模 $l^2$ 的根。有局部障碍时原值的密度为零。 | 定义域是整数，自变量不是随 $N$ 改变的一段素数。$f_N(x)=N-x$ 总取线性值，密度不能给素数余项。与任务更接近的逐点应用是 (2)。[Granville，定理 1、推论 1](https://dms.umontreal.ca/~andrew/PDF/polysq3.pdf) |
| [用 ABC] Brocard–Ramanujan | $n!+1=m^2$ 只有有限多正整数解。直接对 $1+n!=m^2$ 用 ABC 得 $m^2\le K_\epsilon(m\exp(\vartheta(n)))^{1+\epsilon}$，因为根基至多 $m\exp(\vartheta(n))$，而 $\log m\sim n\log n/2$，故任取固定 $0<\epsilon<1$ 都给出 $n$ 的上界。 | 利用的是阶乘的极小根基和平方指数。三个已知解之外是否还有解，不能仅凭有限性回答。它也不涉及“相邻素数平方间至少四个素数”那个同名猜想。[Overholt](https://doi.org/10.1112/blms/25.2.104) |
| [用 ABC] Elkies 的 Mordell 推论 | 对固定数域上的固定光滑射影几何整曲线，亏格 $\ge2$ 时该域有理点有限。对点的定义域固定使用 ABC，经 Belyĭ 映射可得，有限性本身已有 Faltings 定理。公告另有有效 Mordell 的高度界。 | $p+q=N$ 的紧化是亏格 0。写 $N-p=uv$ 后还有自由变量。要用高亏格有限性，必须先从每个反例造出受统一控制的曲线和足够多的点。素性没有给出这种构造。[Elkies](https://doi.org/10.1155/S1073792891000144) |
| [用 ABC] 光滑数、强幂数、纯幂数 | 固定素支撑时高度有界，三元组的最大素因子及高重数余项的界见 (1)–(2)。例如互素 $x^i+y^j=z^k=N$ 在固定 $1/i+1/j+1/k<1$ 时只有有限多解，由 $\operatorname{rad}(xyz)\le xyz\le N^{1/i+1/j+1/k}$ 即得。 | 只要有一个不受限的大素因子，根基就可能超过高度下界。两个不同素因子组成的合数可与素数一样有满根基。[Lagarias–Soundararajan](https://arxiv.org/abs/0911.4147) |
| [用 ABC] Szpiro、类数、$L(1,\chi)$、排除 Siegel 零点 | 导子和极小判别式按 §4.1。GS 原假设、负判别式范围、类数公式和工程内已有的 GRH 界按 §4.2。 | 分别缺少存在性、跨表示的计数、带符号零点对估计。仅写“一致 ABC 排除所有实特征的 Siegel 零点”会同时扩大假设适用性和结论的特征范围。[原始 Szpiro 声明](https://alpo.ge/statements_only.tar.gz) · [Granville–Stark](https://wstein.org/people/granville/seigel.pdf) |

## 6　障碍检查与最终判断

- **奇偶性。** 素数 $q$ 和不同素数的乘积 $uv$ 都满足 $\operatorname{rad}(b)=b$，两者的 $(-1)^{\Omega(b)}$ 却相反。定量陈氏定理还迫使每个充分大的假想反例有很多后一种余数。对差为 2 的孪生素数检验也有同样的问题，固定素支撑或根基检验看不到相邻位置同时为素数。
- **单个 $N$ 的线性检验。** Droll §10 对选定 $N\ge17$ 给出素数支撑的 $0\le w\le2\Lambda_1$，$u+v=N$ 时 $w(u)w(v)=0$，但对 $q\le N^2$ 的所有 Dirichlet 特征，以及网格 $e(nk/N^3)$，到 $y\le N$ 的线性部分和误差均 $\ll\sqrt{y+1}\log N$。筛去部分素数不会改变关于幸存整数的逐点根基不等式。此反模型针对这些线性检验与逐点限制，它没有把真实素数的全部 Euler 积结构转移给该权。[Droll，§10](../refs/droll-exceptional-0129.txt)
- **还缺的量。** 圆法的绝对值估计为 $N\log N$，主项的基本尺度为 $N$。§2 的根基乘积、§3 的能量限制、§4 的导子和零点排除都没有给定 $N$ 的劣弧符号抵消，也没有给 M4 所需的固定正余量。[工程障碍 B1–B4](01-landscape.md) · [M4](../proofs/M4-zero-pair-criterion.md)

**[用 ABC]** 式 (2) 对每个 $N$ 同时限制一组固定位移的重复素因子。对于例外集本身，(4) 排除了多项式规模的低乘法秩子集，这里用的是单位方程定理和 Droll 的下界。两者都允许一个孤立例外拥有大量无平方因子的半素数余项。基于所核对声明，没有得到新的 $E(X)$ 指数、有效的全称哥德巴赫阈值或一条通向逐点正性的路线。

## 附录　作者文件中的形式陈述原文

每项均从同一份经 SHA-256 标识的原包读取。小节标出包内文件名与从 1 起算的闭行段。每个代码块按原顺序逐字摘录数学声明，行段之间留一空行。前三项是 [用 ABC] 的原始输入。其余收录正文核对过的几何、组合与谱条目，便于区分各自的量词。[Alpöge 发布的 statements_only.tar.gz](https://alpo.ge/statements_only.tar.gz)

<details>
<summary>有理整数 ABC · AbcInequalityRationals.lean</summary>

原文件第 15–18、28–30、40、46–49 行。[作者原包](https://alpo.ge/statements_only.tar.gz)

~~~lean
def naturalRadical (m : ℕ) : ℕ := ∏ p ∈ m.primeFactors, p

def NaturalInequalityAt (ε K : ℝ) : Prop :=
  ∀ a b c : ℕ, 0 < a → 0 < b → a.Coprime b → a + b = c → (c : ℝ) ≤ K * (naturalRadical (a * b * c) : ℝ) ^ (1 + ε)

def tower : ℕ → ℕ → ℕ
  | 0, x => x
  | h + 1, x => 2 ^ tower h x

def AbcInequality : Prop := ∀ n : ℕ, NaturalInequalityAt (1 / (n + 1)) (tower 3 (12 * n + 90) : ℕ)

def Statement : Prop :=
  AbcStatement.AbcInequality

theorem statement : Statement := sorry
~~~

</details>

<details>
<summary>给定次数与全部次数 · AbcInequalityFields.lean</summary>

原文件第 17–21、45–47、57–58、68、76–78、82–87 行。[作者原包](https://alpo.ge/statements_only.tar.gz)

~~~lean
noncomputable def absoluteLogHeight (x : F) : ℝ := logHeight₁ x / finrank ℚ F

noncomputable def logarithmicRadical (x : F) : ℝ :=
  (∑ᶠ (v : HeightOneSpectrum (𝓞 F)) (_ : v.valuation F x ≠ 1 ∨ v.valuation F (x - 1) ≠ 1),
    log (Ideal.absNorm v.asIdeal)) / finrank ℚ F

def SharpInequalityAt (d : ℕ) (ε C : ℝ) : Prop :=
  ∀ (F : Type) [Field F] [NumberField F], finrank ℚ F = d → ∀ x : F, x ≠ 0 → x ≠ 1 →
    absoluteLogHeight x ≤ (1 + ε) * (logarithmicRadical x + log |(discr F : ℝ)| / d) + C

def SharpInequalityAllDegrees : Prop := ∀ d n : ℕ,
  SharpInequalityAt d (1 / (n + 1)) (2 ^ 2 ^ 2 ^ ((d + 3).factorial ^ (80 * (d + 1)) * (n + 2) ^ (d + 1)) : ℕ)

def SharpInequalityFixedDegree : Prop := ∀ d n : ℕ, SharpInequalityAt d (1 / (n + 1)) (2 ^ 2 ^ ((d + 3).factorial ^ 160 * (n + 2) ^ 2) : ℕ)

def InequalityFixedDegree : Prop := ∀ (t : ℕ) (F : Type) [Field F] [NumberField F] (x : F), x ≠ 0 → x ≠ 1 →
  absoluteLogHeight x ≤ (1 + 1 / ((t : ℝ) + 1)) * logarithmicRadical x + (tower 2 (2 ^ 16 * (t + 2)) : ℕ) *
    (Real.log |(discr F : ℝ)| / finrank ℚ F + (1 + Real.log (finrank ℚ F)) ^ 2 ^ (2 ^ 13 * (t + 2)))

def Statement : Prop :=
  AbcStatement.SharpInequalityAllDegrees ∧
  Arithmetic.FixedDegree.SharpInequalityFixedDegree ∧
  Arithmetic.AllDegreesForm.BoundedDegree.InequalityFixedDegree

theorem statement : Statement := sorry
~~~

</details>

<details>
<summary>相对次数与两组任意次数参数 · AbcInequalityRelative.lean</summary>

原文件第 25–28、35–36、43–48、54–57、61–70 行。[作者原包](https://alpo.ge/statements_only.tar.gz)

~~~lean
def RelativeAt (r n C E : ℕ) : Prop := ∀ (k F : Type) [Field k] [NumberField k] [Field F] [NumberField F] [Algebra k F],
  finrank k F = r → ∀ x : F, x ≠ 0 → x ≠ 1 →
    absoluteLogHeight x ≤ (1 + 1 / ((n : ℝ) + 1)) * (logarithmicRadical x + Real.log |(discr F : ℝ)| / finrank ℚ F) +
      C * (Real.log |(discr k : ℝ)| / finrank ℚ k + (1 + Real.log (finrank ℚ k)) ^ E)

def AbcRelativeFixedDegree : Prop := ∀ r n : ℕ,
  RelativeForm.RelativeAt r n (2 ^ 2 ^ ((r + 3).factorial ^ 160 * (n + 2) ^ 2)) (2 ^ ((r + 3).factorial ^ 160 * (n + 2) ^ 2))

def AllFieldsAt (A B : ℝ) (C E : ℕ) : Prop := ∀ (F : Type) [Field F] [NumberField F] (x : F), x ≠ 0 → x ≠ 1 →
  AbcStatement.absoluteLogHeight x ≤ A * AbcStatement.logarithmicRadical x + B * (Real.log |(discr F : ℝ)| / finrank ℚ F) + C * (1 + Real.log (finrank ℚ F)) ^ E

def SlopeTwoWith (C : ℕ → ℕ) (E : ℕ) : Prop := ∀ t : ℕ, AllFieldsAt (2 + 1 / (t + 1)) (2 + 1 / (t + 1)) (C t) E

def SlopeOneWith (B C E : ℕ → ℕ) : Prop := ∀ t : ℕ, AllFieldsAt (1 + 1 / (t + 1)) (B t) (C t) (E t)

def SlopeTwoExplicit : Prop := SlopeTwoWith (fun t => 2 ^ (4096 * (t + 1)) ^ 864) (2 ^ 60)

def SlopeOneExplicit : Prop :=
  SlopeOneWith (fun t => 2 ^ (2 ^ 13 * (t + 2))) (fun t => 2 ^ 2 ^ (2 ^ 16 * (t + 2))) fun t => 2 ^ (2 ^ 13 * (t + 2))

def RelativeForm : Prop :=
  Arithmetic.FixedDegree.AbcRelativeFixedDegree

def AllDegrees : Prop :=
  Arithmetic.ConstantSlope.SlopeTwoExplicit ∧ Arithmetic.ConstantSlope.SlopeOneExplicit

def Statement : Prop :=
  RelativeForm ∧ AllDegrees

theorem statement : Statement := sorry
~~~

</details>

<details>
<summary>截断高度、有界次数、全部次数及显式合取项 · VojtaConjecture.lean</summary>

原文件第 182、186、252、262、322–328、332–345、347–359、375–378、384–388 行。[作者原包](https://alpo.ge/statements_only.tar.gz)

~~~lean
def height : ℝ := (∑ᶠ w, l F P w) / finrank k F

def truncatedCount : ℝ := (∑ᶠ (w : Place F) (_ : ∀ v ∈ S, ¬ w.LiesOver v), min (l F P w) w.logNorm) / finrank k F

def fiveExponentials (b : ℕ) : ℕ := AbcStatement.tower 5 (10 ^ 16 * (b + 1) ^ 5)

def threeFold (b j : ℕ) : ℕ := AbcStatement.tower 3 ((j + 2) ^ 2 ^ (2 * 10 ^ 15 * (b + 1) ^ 5))

def Inequality (lK lD lA : V.LocalHeight) (S : Finset (Place k)) (ε : ℝ) {F : Type} [Field F] [NumberField F]
    [Algebra k F] (P : V.Point F) (err : ℝ) : Prop :=
  lK.height P / finrank ℚ k + lD.height P / finrank ℚ k ≤
    lD.truncatedCount P S / finrank ℚ k + ε * (lA.height P / finrank ℚ k) + err

def weilTerm (S : Finset (Place k)) (ε : ℝ) (N : ℕ+) : ℝ :=
  (8 + ε) * Real.log (N : ℕ) + 2 * (Real.log 2 + ∑ v ∈ S, v.logNorm)

def logRoot (F : Type) [Field F] [NumberField F] : ℝ := Real.log |(discr F : ℝ)| / finrank ℚ F

def VojtaExplicitWith (G : ℕ → ℕ) (T : ℕ → ℕ → ℕ) : Prop :=
  ∀ (k : Type) [Field k] [NumberField k] (V : Variety k) (K D A : V.Divisor),
    K.IsCanonical → D.IsNormalCrossings → A.IsBig → (∃ g, Nonempty (Data K D A g)) ∧ ∀ (g : ℕ) (Δ : Data K D A g),
  (∀ e, IsClosed (Δ.exceptional e) ∧ Δ.exceptional e ≠ Set.univ) ∧ ∀ ε > (0 : ℝ), ∀ lK lD lA : V.LocalHeight,
    (K.IsWeilFunction lK → D.IsWeilFunction lD → A.IsWeilFunction lA → ∃ N, Δ.IsModulus (G g) ε lK lD lA N) ∧
  ∀ N, Δ.IsModulus (G g) ε lK lD lA N →
    ∀ (S : Finset (Place k)) (F : Type) [Field F] [NumberField F] [Algebra k F] (P : V.Point F) (B : ℕ),
      P.pt ∉ Δ.exceptional (max (G g) B) →
      (∀ r, finrank k F ≤ r → B = T (g + r * finrank ℚ k) ⌊ε⁻¹⌋₊ →
        Inequality lK lD lA S ε P (logRoot F + (B + weilTerm S ε N))) ∧
      (B = T g ⌊ε⁻¹⌋₊ → Inequality lK lD lA S ε P
        (2 ^ B * (B + weilTerm S ε N) * Real.log (2 * finrank ℚ F) ^ B * (1 + logRoot F)))

def VojtaBothDegrees : Prop :=
  ∀ (k : Type) [Field k] [NumberField k] (V : Variety k) (K D A : V.Divisor),
    K.IsCanonical → D.IsNormalCrossings → A.IsBig → ∀ ε > (0 : ℝ),
  (∀ r : ℕ, ∃ Z : Closeds V.X, Z ≠ ⊤ ∧ K.support ∪ D.support ∪ A.support ⊆ Z ∧
    ∀ (S : Finset (Place k)) (lK lD lA : V.LocalHeight),
      K.IsWeilFunction lK → D.IsWeilFunction lD → A.IsWeilFunction lA → ∃ C : ℝ,
    ∀ (F : Type) [Field F] [NumberField F] [Algebra k F], finrank k F ≤ r → ∀ P : V.Point F, P.pt ∉ Z →
      Inequality lK lD lA S ε P (logRoot F + C)) ∧
  ∃ (Z : Closeds V.X) (B : ℕ), Z ≠ ⊤ ∧ K.support ∪ D.support ∪ A.support ⊆ Z ∧
    ∀ (S : Finset (Place k)) (lK lD lA : V.LocalHeight),
      K.IsWeilFunction lK → D.IsWeilFunction lD → A.IsWeilFunction lA → ∃ C : ℝ,
    ∀ (F : Type) [Field F] [NumberField F] [Algebra k F] (P : V.Point F), P.pt ∉ Z →
      Inequality lK lD lA S ε P (C * Real.log (2 * finrank ℚ F) ^ B * (1 + logRoot F))

open Arithmetic.VojtaInequality.SchemeSetting in
def vojtaExplicit : Prop := VojtaExplicitWith fiveExponentials threeFold

def vojtaBothDegrees : Prop := VojtaBothDegrees

def Statement : Prop :=
  Arithmetic.TowerBounds.vojtaExplicit ∧
  Arithmetic.TowerBounds.vojtaBothDegrees

theorem statement : Statement := sorry
~~~

</details>

<details>
<summary>数域判别式界及有理加强式 · SzpiroConjecture.lean</summary>

原文件第 21–23、79–87、170–171、175–186、188–193 行。[作者原包](https://alpo.ge/statements_only.tar.gz)

~~~lean
def integerConstant (n : ℕ) : ℕ := tower 3 (12 * n + 90)

def sharpConstant (d n : ℕ) : ℕ := tower (100 * (d + 1)) (d + n)

def szpiroIndex (m : ℕ) : ℕ := 36 * m + 40

def SzpiroFieldSharpWith (C : ℕ → ℕ → ℕ) : Prop :=
  ∀ (d m : ℕ) (F : Type) [Field F] [NumberField F], finrank ℚ F = d →
    ∀ W : WeierstrassCurve F, W.Δ ≠ 0 →
      logMinDisc W ≤
        (6 + 1 / ((m : ℝ) + 1)) * (logTameCond W + log |(discr F : ℝ)| / d) + C d m

def szpiroFieldSharpConst (C : ℕ → ℕ → ℕ) (d m : ℕ) : ℕ := 7 * C d (szpiroIndex m) + 72

noncomputable def sizeRoot (ε K : ℝ) (N : ℕ) : ℝ :=
  6 * (K * (36 * (N : ℝ)) ^ (1 + ε)) ^ (1 / (2 * (1 - 5 * ε)))

def OverField : Prop :=
  Corollaries.SzpiroFieldSharpWith (Corollaries.szpiroFieldSharpConst Arithmetic.ExplicitConstantsForm.sharpConstant)

def ConstantComputable : Prop :=
  Computable₂ (Corollaries.szpiroFieldSharpConst Arithmetic.ExplicitConstantsForm.sharpConstant)

open AbcStatement Corollaries Corollaries.ConductorCount Real in
def OverRationals : Prop :=
  ∀ (n : ℕ) (W : WeierstrassCurve ℤ) (_hΔ : W.Δ ≠ 0) (_hW : IsGloballyMinimal W)
    (B : ℝ) (_hB : B = sizeRoot (1 / ((n + 5 : ℕ) + 1)) (Arithmetic.ExplicitConstantsForm.integerConstant (n + 5))
      (conductor (W.baseChange ℚ))),
    ((max (max (|W.c₄| ^ 3) (W.c₆ ^ 2)) (1728 * |W.Δ|) : ℤ) : ℝ) ≤ B ^ 12

def Statement : Prop :=
  OverField ∧
  ConstantComputable ∧
  OverRationals

theorem statement : Statement := sorry
~~~

</details>

<details>
<summary>局部乘积条件与超平面高度 · EffectiveSubspace.lean</summary>

原文件第 33–40、50–51、61–68、72–75 行。[作者原包](https://alpo.ge/statements_only.tar.gz)

~~~lean
def leftHandSide {R : ℕ} (L : Fin R → Fin n → K) (T : Finset (FinitePlace K))
    (fI : InfinitePlace K → Fin n → Fin R) (fF : FinitePlace K → Fin n → Fin R) (x : Fin n → K) : ℝ :=
  (∏ w : InfinitePlace K, ∏ i : Fin n, (w (L (fI w i) ⬝ᵥ x) / infiniteNorm w x) ^ w.mult) *
    ∏ v ∈ T, ∏ i : Fin n, v (L (fF v i) ⬝ᵥ x) / finiteNorm v x

def Frames {R : ℕ} (L : Fin R → Fin n → K) (T : Finset (FinitePlace K))
    (fI : InfinitePlace K → Fin n → Fin R) (fF : FinitePlace K → Fin n → Fin R) : Prop :=
  (∀ w, LinearIndependent K fun i => L (fI w i)) ∧ ∀ v ∈ T, LinearIndependent K fun i => L (fF v i)

def singleBound (n R d t : ℕ) : ℕ :=
  2 ^ ((16 * (n + R + 1)) ^ (3 * n + 70) * ((d + 1) ^ 7 * (t + 1) ^ 6 * (Nat.log 2 ((d + 1) * (t + 1)) + 1) ^ 7))

def exists_hyperplane_of_singleBound : Prop := ∀ (r R n : ℕ) (K : Type) [Field K] [NumberField K]
    (L : Fin R → Fin r → K) (T : Finset (FinitePlace K)) (fI : InfinitePlace K → Fin r → Fin R)
    (fF : FinitePlace K → Fin r → Fin R) (hr : 2 ≤ r) (hF : Frames L T fI fF) (x : Fin r → K)
    (hx : x ≠ 0)
    (hle : leftHandSide L T fI fF x ≤ Real.exp (-(r + 1 / ((n : ℝ) + 1)) * finrank ℚ K * affineHeight x))
    (hlt : singleBound r R (finrank ℚ K) n * (1 + listHeight L + Real.log |(discr K : ℝ)| +
        ∑ v ∈ T, Real.log (Ideal.absNorm v.maximalIdeal.asIdeal)) < affineHeight x),
    ∃ y : Fin r → K, y ≠ 0 ∧ y ⬝ᵥ x = 0 ∧ affineHeight y ≤ 4 ^ r * (r + 1) ^ 2 * (1 + listHeight L)

def Statement : Prop :=
  ExplicitBounds.SubspaceTheorem.exists_hyperplane_of_singleBound

theorem statement : Statement := sorry
~~~

</details>

<details>
<summary>四项幂方程 · FourTermEquation.lean</summary>

原文件第 14–15、22–27、31–37 行。[作者原包](https://alpo.ge/statements_only.tar.gz)

~~~lean
def count {F : Type} [Field F] [NumberField F] (P : HeightOneSpectrum (𝓞 F) → Prop) : ℝ :=
  ∑ᶠ (v : HeightOneSpectrum (𝓞 F)) (_ : P v), Real.log (Ideal.absNorm v.asIdeal)

def HeightLe {F : Type} [Field F] [NumberField F] (n N : ℕ) (c x : Fin 4 → F) : Prop :=
  N * logHeight x ≤ logHeight c⁻¹ + (ack 13 28 * (count fun v : HeightOneSpectrum (𝓞 F) =>
    ∃ i, v.valuation F (c i) ≠ 1) + ack 13 (finrank ℚ F + n) * (1 + Real.log |(discr F : ℝ)|))

def OffLines : Prop := ∀ (F : Type) [Field F] [NumberField F] (N : ℕ), 7 ≤ N → N ≠ 8 → ∀ c x : Fin 4 → F,
  (∀ i, c i ≠ 0) → ∑ i, c i * x i ^ N = 0 → (∀ i j, i ≠ j → c i * x i ^ N + c j * x j ^ N ≠ 0) → HeightLe 29 N c x

def Bound : Prop :=
  Arithmetic.PlaneOctic.OffLines

def Statement : Prop :=
  Bound

theorem statement : Statement := sorry
~~~

</details>

<details>
<summary>三集合与多重和积 · ErdosSzemeredi.lean</summary>

原文件第 43–54、60–63 行。[作者原包](https://alpo.ge/statements_only.tar.gz)

~~~lean
def SumProductWith (N₀ : ℕ → ℕ → ℕ) : Prop := ∀ (d n : ℕ) (F : Type) [Field F] [NumberField F], finrank ℚ F ≤ d →
  ∀ (A B C : Finset F) (N : ℕ), A.Nonempty → B.Nonempty → C.Nonempty → (0 : F) ∉ A → (0 : F) ∉ C →
    #A ≤ N → #B ≤ N → #C ≤ N → N₀ d n ≤ N →
    (#A * #B : ℝ) * (N : ℝ) ^ (-(1 / (n + 1) : ℝ)) < #(A + B) ∨ (#A * #C : ℝ) * (N : ℝ) ^ (-(1 / (n + 1) : ℝ)) < #(A * C)

def ManyFoldWith (c : ℕ → ℕ → ℕ → ℕ) : Prop := ∀ h d n : ℕ, 2 ≤ h → ∀ (F : Type) [Field F] [NumberField F],
  finrank ℚ F ≤ d → ∀ A : Finset F, A.Nonempty →
    (#A : ℝ) ^ ((h : ℝ) - 1 / (n + 1)) ≤ c h d n * max (#(sums h A) : ℝ) (#(prods h A) : ℝ)

def ThreeSets : Prop := SumProductWith fun d n => tower 9 (10 ^ 9 * (n + 1) ^ 2 + d)

def ManyTerms : Prop := ManyFoldWith fun h d n => tower 9 (10 ^ 9 * h ^ 4 * (n + 1) ^ 2 + d + 1)

def Statement : Prop :=
  Corollaries.SumProduct.ExplicitConstantsForm.ThreeSets ∧ Corollaries.SumProduct.ExplicitConstantsForm.ManyTerms

theorem statement : Statement := sorry
~~~

</details>

<details>
<summary>与亏格条件对照的平面模型界 · EffectiveMordell.lean</summary>

原文件第 47–52、101–102、106–107、121 行。[作者原包](https://alpo.ge/statements_only.tar.gz)

~~~lean
def Plane : Prop := ∀ (d δ : ℕ) (K : Type) [Field K] [NumberField K] (i : K →+* PlaneModel.AlgebraicNumbers)
  (G : MvPolynomial (Fin 2) K) (H : ℝ), Module.finrank ℚ K = d → G.totalDegree ≤ δ →
    PlaneModel.HasLargeHeight (MvPolynomial.map i G) → (∀ m, AbcStatement.absoluteLogHeight (G.coeff m) ≤ H) →
    ∀ P : Fin 2 → K, MvPolynomial.eval P G = 0 → ∀ j,
      AbcStatement.absoluteLogHeight (P j) ≤ (15 * δ * d : ℝ) ^ (2 * 10 ^ 9 * d) * (1 + H + Real.log |(discr K : ℝ)|) +
        (15 * δ * d : ℝ) ^ (4 * 10 ^ 16 * d)

def PlaneGenus : Prop := ∀ G : MvPolynomial (Fin 2) AlgebraicNumbers, HasLargeHeight G ↔ Irreducible G ∧
  ∃ (C : SmoothCurve AlgebraicNumbers) (x y : C.field), Transcendental AlgebraicNumbers x ∧ AlgebraicNumbers⟮x, y⟯ = ⊤ ∧ aeval ![x, y] G = 0 ∧ 2 ≤ C.genus

def Statement : Prop :=
  Arithmetic.CurveHeights.Plane ∧ Arithmetic.SmoothCurve.PlaneGenus

theorem statement : Statement := sorry
~~~

</details>

<details>
<summary>小模型的亏格与坏约化集条件 · EffectiveShafarevich.lean</summary>

原文件第 93–95、99–102 行。[作者原包](https://alpo.ge/statements_only.tar.gz)

~~~lean
def SmallModel (A : ℕ → ℕ) : Prop := ∀ (F : Type) [Field F] [NumberField F] (C : SmoothCurve F)
  (S : Finset (HeightOneSpectrum (𝓞 F))), 2 ≤ C.genus → C.IsGoodOutside S →
    HasPlaneModel F C.field (8 * C.genus - 8) (A (C.genus + finrank ℚ F) * conductorSize F S)

def Statement : Prop :=
  Arithmetic.SmoothCurve.SmallModel (fun b => ack 28 (b + 5))

theorem statement : Statement := sorry
~~~

</details>

<details>
<summary>类群挠元界的方向 · ClassGroupsAndFields.lean</summary>

原文件第 118–120、129–133、137–140 行。[作者原包](https://alpo.ge/statements_only.tar.gz)

~~~lean
def ClassGroupTorsionWith (C : ℕ → ℕ → ℕ → ℕ) : Prop := ∀ d l g : ℕ, 0 < l →
  ∀ (K : Type) [Field K] [NumberField K], finrank ℚ K = d →
    (Nat.card {c : ClassGroup (𝓞 K) // c ^ l = 1} : ℝ) ≤ C d l g * |(discr K : ℝ)| ^ (1 / (g + 1 : ℝ))

def fiveExponentialsConstant (d g : ℕ) : ℕ := tower 5 (2 ^ (7 * (d + 4) ^ 4) * (g + 1) ^ 6)

def CountsFiveExponentials : Prop := UnramifiedOutsideWith fiveExponentialsConstant ∧
  DiscriminantMultiplicityWith fiveExponentialsConstant ∧ NearlyLinearWith fiveExponentialsConstant ∧ MalleUpperWith fiveExponentialsConstant ∧
      ClassGroupTorsionWith fun d l g => fiveExponentialsConstant ((d + 1) * l) g

def Statement : Prop :=
  ExplicitBounds.CountingFieldsBounds.TowerConstants.CountsFiveExponentials ∧ ExplicitBounds.CountingFieldsBounds.TowerConstants.countsSixExponentials

theorem statement : Statement := sorry
~~~

</details>

<details>
<summary>Dedekind ζ 的零点实部 · ExtendedRiemannHypothesis.lean</summary>

原文件第 8–14 行。[作者原包](https://alpo.ge/statements_only.tar.gz)

~~~lean
def Statement : Prop :=
  ∀ (F : Type) [Field F] [NumberField F],
    ∃ Z : ℂ → ℂ, Differentiable ℂ Z ∧
      (∀ s : ℂ, 1 < s.re → Z s = (s - 1) * NumberField.dedekindZeta F s) ∧
      (∀ s : ℂ, 0 < s.re → Z s = 0 → s.re = 1 / 2)

theorem statement : Statement := sorry
~~~

</details>

<details>
<summary>Artin 全纯性 · ArtinHolomorphy.lean</summary>

原文件第 42–51、57–60 行。[作者原包](https://alpo.ge/statements_only.tar.gz)

~~~lean
def ArtinConjecture : Prop :=
  ∀ (K L : Type) [Field K] [NumberField K] [Field L] [NumberField L] [Algebra K L]
    [IsGalois K L] (V : Type) [AddCommGroup V] [Module ℂ V] [FiniteDimensional ℂ V]
    (ρ : Representation ℂ (L ≃ₐ[K] L) V), Nontrivial V →
    (∀ W : Submodule ℂ V, (∀ g, ∀ x ∈ W, ρ g x ∈ W) → W = ⊥ ∨ W = ⊤) →
    (∃ g, ρ g ≠ 1) →
    (∀ v : HeightOneSpectrum (𝓞 K), ∃ P : ℂ → ℂ, IsEulerFactor ρ v P) ∧
    ∀ P : HeightOneSpectrum (𝓞 K) → ℂ → ℂ, (∀ v, IsEulerFactor ρ v (P v)) →
      ∃ f : ℂ → ℂ, Differentiable ℂ f ∧ ∀ s : ℂ, 1 < s.re →
        HasProd (fun v => (P v ((Ideal.absNorm v.asIdeal : ℂ) ^ (-s)))⁻¹) (f s)

def Statement : Prop :=
  ArtinLSeries.ArtinConjecture

theorem statement : Statement := sorry
~~~

</details>

<details>
<summary>两个全纯商 · DedekindConjecture.lean</summary>

原文件第 10–13、15–24 行。[作者原包](https://alpo.ge/statements_only.tar.gz)

~~~lean
def Quotient : Prop :=
  ∀ (k K : Type) [Field k] [NumberField k] [Field K] [NumberField K] [Algebra k K],
    ∃ g : ℂ → ℂ, Differentiable ℂ g ∧
      ∀ s : ℂ, 1 < s.re → g s * dedekindZeta k s = dedekindZeta K s

def Compositum : Prop :=
  ∀ (K M : IntermediateField ℚ (AlgebraicClosure ℚ)) [NumberField K] [NumberField M]
    [NumberField ↥(K ⊔ M)] [NumberField ↥(K ⊓ M)],
    ∃ g : ℂ → ℂ, Differentiable ℂ g ∧
      ∀ s : ℂ, 1 < s.re →
        g s * (dedekindZeta K s * dedekindZeta M s) = dedekindZeta ↥(K ⊔ M) s * dedekindZeta ↥(K ⊓ M) s

def Statement : Prop := Quotient ∧ Compositum

theorem statement : Statement := sorry
~~~

</details>
