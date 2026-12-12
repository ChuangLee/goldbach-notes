# T20 · 幂模见证能把 Ω 阶梯抬多高

[猜想]（待独立审稿）　[依赖预印本: 逐点二元 CK] [依赖预印本: K3 复权混合 CK]。下文以 Dirichlet GRH 为前提，并依赖 [T19 高度草稿](../proofs/T19-height.md)与[T19 混合比较草稿](../proofs/T19-mixed-typical.md)。全部新增解析结论沿用这个审稿等级。

**当前能对每个 $q\le(\log N)^B$ 预先指定商层，$B>0$ 可任意固定。没有取得任何固定的正幂指数。** I 型在小正幂处还有幂次余量。II 型碰撞仍给模 $N$ 的行列式，但完整平方和只给薄余类所需两个 $q^{-1/2}$ 因子中的一个。以下 $\theta_{\max}^{\rm 当前}=0$ 记录本次从所引估计兑现的**固定幂**。真实最优指数未定。全偶数的当前高度仍取 T19 的 $K_{19}(N)$。[I 型](../proofs/T20-type-I.md) · [单模盒计算](../proofs/T20-box.md) · [层数与高度](../proofs/T20-layers.md)

记 $L=\log N,\ T=\log L,\ x=N/q$，$\Omega(1)=0$。选可逐层指定的窗口

$$
 J_N=[1+\lceil T\rceil,\,1+2\lceil T\rceil]\cap\mathbb Z .
$$

每层都要有见证。只在该窗里找到一个由 $q$ 决定的未知 $j$，无法保证 $e+j\equiv1\bmod k$。K3 对固定 $j\ge8$ 的原结论可在 $q=1$ 使用，其目标量词没有外部幂模。[K3 固定层原文，推论 1.5](https://zenodo.org/records/24925633)

## 1　把 $q=\ell^e$ 放入混合 CK

**(a) I 型。** 对 $d\mid m$，素数变量的余类是 $p\equiv N\bmod qd$。$(d,N)=1$ 时归一化的局部密度为 $\varphi(q)/\varphi(qd)$。GRH 的普通进展误差逐个相加为 $O(D\sqrt N L^2)$，而带对数的总量尺度是 $N/\varphi(q)\asymp x$。在 $q=N^t$ 时，除数水平 $D=x^\sigma$ 的严格幂次余量为 $\sigma<(1/2-t)/(1-t)$。在 $t=1/2$ 此项预算失去正的相对水平。

实际的 Vaughan 行还要处理 $z^{\Omega(m)}$。写短变量积为 $h\le 2W^2$、$W=\lfloor N^{1/40}\rfloor$，长变量粗性与商的带条件分别给 $d_0,f=N^{o(1)}$。令 $m=fu$，所得进展是 $u\equiv N(qf)^{-1}\bmod hd_0$，不相容的行为空。T19 的非主特征界给总误差 $N^{1/20+O(\eta)+o(1)}x^{3/4}$。这在 $x\ge\sqrt N$ 时已可用。主特征必须保留。用 K3 的逐点粗 Möbius–totient 和在 $v=qm$ 上归并，$T_1$ 给下面的 $M_z$，$T_2$ 与底边盒只有 $O_{r,A}(x/L^A)$。这一步区分了普通素数水平与复权行所用的输入。[容斥边界、两个主特征和及底边证明](../proofs/T20-type-I.md)

**(b) II 型与劣弧。** 在 $m$ 上命中 $3r$ 个素数带，从其中 $r$ 个活跃带抽标记积 $a$。跳过含 $\ell$ 的带保证 $(a,q)=1$，故在原余因子 $y$ 上，$1_{q\mid ay}=1_{q\mid y}$，相位提出 $z^r$。素数端的两个系数仍是原来的粗 Vaughan 系数。固定 $N$，两组乘积的碰撞给

$$
 N-st=qa u,\qquad N-s't'=qb u
 \quad\Longrightarrow\quad b st-a s't'=N(b-a).
$$

在原变量上 $st$ 的尺度仍可取 $N$，所以 $h=H=N$ 及盒面积 $N/L^{P+5}\le MK\le2N$ 的条件保留。消元消掉了 $q$，仍要追踪 $q\mid (N-st)/a$。行列式本身没有把模数升成 $Nq$。$N/q$ 也不能做原定理的约化模。具体损失见 §2。[原劣弧量词](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L12868-L12894) · [碰撞与共轭平方](../proofs/T20-box.md)

**(c) 局部因子。** 以 $I(m)$ 指示所选带全命中，保留 $W<p<N$ 并作原粗性和单位限制。主特征给

$$
 M_z=\sum_{\substack{1\le m<(N-W)/q\\(m,N)=1}}
      \mathfrak S(Nqm)I(m)z^{\Omega(m)},\qquad
 \mathfrak S(v)=2C_2\prod_{\substack{s\mid v\\s>2}}\frac{s-1}{s-2}.
$$

这里 $s$ 取素数，$C_2=\prod_{s>2}(1-1/(s-1)^2)$。当 $e\ge1$ 时，$N-qm$ 在 $\ell$ 处恒为单位。$\ell$ 的完整局部因子就是 $\ell/(\ell-1)$，与 $e$ 和 $v_\ell(m)$ 都无关。与 $\mathfrak S(Nm)$ 比，$\ell\nmid m$ 时乘 $(\ell-1)/(\ell-2)$，$\ell\mid m$ 时因子已在原积内。以 $m$ 为变量，$x=N/q$ 已付了整除的长度代价。商层的模型系数在整个 $J_N$ 上至少为 $c_{\theta,r}x/L$，对任意固定 $\theta<1$、$q\le N^\theta$ 成立。[局部计算](../proofs/T20-type-I.md) · [模型下界与去真素数幂](../proofs/T20-layers.md)

**(d) 一致起点。** 固定 $B,D$ 后，先选盒节省指数，再取 $r$ 及优、劣弧、I 型、标记带的共同起点。对所有 $q\le L^B$，已有 $|V_z-M_z|\le x/L^D$，对整个单位圆一致，故抽任何一个系数都只付相同误差。取 $D=3$ 足以压过所选层的下界。起点在 $\forall\ell,e,j$ 之前。真素数幂在一列内的总权至多 $O(L^3(1+\sqrt N/q))$。对于 $q$ 为固定正幂，目前没有满足所需相对盒估计的起点。[盒参数次序](../proofs/T20-box.md) · [抽系数](../proofs/T20-layers.md)

## 2　首个固定正幂的断点

在 $a\asymp Y$ 的一个中心盒中，以 $D_Y(y)$ 表示 $st+ay=N$ 的带权和。原优、劣弧合起来控制完整的 $\sum_y |D_Y(y)|^2\ll_r NYL^{-P}$。现在 Cauchy 的第一因子只数 $0<y\ll N/Y$ 中 $q$ 的倍数，第二因子还是完整能量的上界。即使保留第一因子的全部节省，

$$
 |S_Y(q)|^2\ll \frac{N}{qY}
       \sum_{\substack{y>0\\q\mid y}}|D_Y(y)|^2
 \ll_r \frac{N^2}{qL^P}.
$$

所得 $N/(\sqrt q\,L^{P/2})$ 对所需 $x/L^D$ 的预算比是 $\sqrt q\,L^{D-P/2}$。取 $N=2^m,\ q=3^{\lfloor\theta\log N/\log3\rfloor}$，对每个固定 $\theta>0$ 和每个固定 $P$ 该比值都发散。源引理先固定 $P$。把 $P$ 取成随 $N$ 增长会同时改变所需的带数和起点。强化为 $\sum_{q\mid y,\,y>0}|D_Y(y)|^2\ll_r NY/(qL^P)$ 是可检验的充分盒输入。最初测试只须取 $0<\theta<1/40$，此时双曲线边缘、小面积盒、重复标记和取整余项已有单列预算。这个计算定位了现有证明的失效处，未给实际平方和的下界。[精确平方和、余项与上界比值](../proofs/T20-box.md)

## 3　超过当前值后所需的陈述

对任意预先指定的 $0<\Theta<1$，该指数处的目标为 $\mathrm{GRH}_{\rm Dirichlet}\Rightarrow\mathcal H(\Theta)$，其中

$$
\begin{aligned}
 \mathcal H(\Theta)\ \Longleftrightarrow\;&
 \exists X_\Theta\quad \forall N\in2\mathbb N\cap[X_\Theta,\infty)
 \quad\forall \ell\in\mathbb P\quad\forall e\in\mathbb Z_{\ge1},\\
 &(\ell\nmid N\ \land\ \ell^e\le N^\Theta)\ \Longrightarrow\
 \left[\forall j\in J_N\quad \exists p\in\mathbb P\cap[2,N)
 \quad\exists m\in\mathbb Z_{\ge1},\
 N=p+\ell^e m,\ \Omega(m)=j\right].
\end{aligned}
$$

首个缺口是**逐目标、逐幂模、逐商层的正性**。在 $0<\theta<1/2$，单是找到这条进展中的素数已有 GRH 余量。超过 $1/2$ 后，甚至删去商层也会要求更强的普通素数输入。给任一单位类 $a\bmod q$，取 $q^{1/\theta}$ 以上第一个等于该类的偶数，得到 $N<q^{1/\theta}+2q$。因此全称命题蕴含 $\max_a P(q,a)<q^{1/\theta}+2q$。若能给一致的 Linnik 上界 $P(q,a)\ll q^\lambda$，则 $\lambda<1/\theta$ 足以兑现普通的严格 $p<N$。等号要检查常数或留余量。即使普通素数已在手，换同一个类的提升 $N$ 仍会改变商 $(N-p)/q$。[量词换算及端点反例](../proofs/T20-linnik.md)

| 工具性结论 | 代入本题得到什么 |
|---|---|
| Banks–Shparlinski，对固定奇素数 $\ell$ 的幂模，任给 $\varepsilon>0$，在 $q\le X^{0.4736-\varepsilon}$ 有 $\pi(X;q,a)\gg_{\ell,\varepsilon}X/(\varphi(q)\log X)$，单位类 $a$ 可变。 | 取 $X=N-1,\ a=N\bmod q$ 可直接给范围内的普通素数。对应给出的 Linnik 指数量级约 2.1115，且固定底数的常数不能直接用于 $\ell(N)\to\infty$。计数中没有商层权。[正式论文](https://link.springer.com/article/10.1007/s11854-019-0060-4) · [作者所列范围，第 4 页](https://nutmic2024.usz.edu.pl/wp-content/uploads/2024/07/NuTMiC-2024-slides-Shparlinski.pdf#page=4) |
| Chang 推论 11，$\log P^+(q)=o(\log q)$ 时，每个单位类含素数 $<q^{12/5+o(1)}$。 | 对 $q=\ell^e$，光滑条件是 $1/e\to0$。可用变化的 $a=N\bmod q$，对每个 $\theta<5/12$ 有普通素数的幂次余量。Pomerance–Shparlinski 引理 2.1 还给 $q<X^{0.472}$ 的普通素数下界，起点依赖预设的光滑度函数。$e=1$ 不在这个光滑族内。这些界都未指定商层。[Chang 推论 11](https://math.ucr.edu/~mcc/paper/Char060113.pdf#page=37) · [Pomerance–Shparlinski 引理 2.1](https://math.dartmouth.edu/~carlp/Components5.pdf#page=2) |

这两条结果允许余类变化。只给某个固定整数 $a$ 且隐常数依赖 $a$ 的定理，则不能令那个整数取 $N$。要求每个幂模时，对模数求平均后剩下的例外也须逐个排除。

与工程式 (8) 的区别在计数对象上即可检查。式 (8) 对平方自由模数累加 $\max_y|\Delta_q(y)|$，权为 $\Lambda(n)\mu(N-n)$，要求总误差 $o(N/L)$。当 $e\ge2$，本题列中的每个位置都满足 $\mu(N-p)=0$，且该模数在 (8) 外面的 $\mu^2(q)$ 本来就是零。本题在这一列数正的、允许重因子的商层，只需给出一个素数。E 和 W 都以双素数为见证。此处输出的合数端具有 $e+j$ 个素因子。这里没有使用 B、E、W 中任何一个作前提。[式 (8) 的权与量词](08-mixed-level.md) · [工程现状 §1](00-status.md)

## 障碍与顶部

| 障碍 | 本次核对 |
|---|---|
| B1 | 模型中素数端的密度约为 $1/L$。固定 $q$ 有至多 $x=N/q$ 个商候选。每个固定 $\theta<1$ 的 $q=N^{\theta+o(1)}$ 留下多项式长度。令 $t=\log q/L$，只有 $(1-t)L=O(1)$ 才有 $x=O(1)$。比如 $1-t=L^{-1/2}$ 时 $x=e^{\sqrt L}$。当 $x\asymp L$，单个 $q$ 的模型素数数已降到常数量级，指定商层还要付层密度。固定 $\ell$ 和 $m\le C$，遍历所有指数至多 $O_C(1+L/\log\ell)$ 个候选。若 $q\ge N/C$，指数至多 $1+\lfloor\log_\ell C\rfloor$ 个，总候选 $O_C(1)$。指定首层 $k+1$ 与 $j$ 更使 $e=k+1-j$ 唯一。对本稿 $j\to\infty$ 的窗口，还有 $m\ge2^j$。经典双素数的 Parseval 预算为 $NL$，主项在有界奇异级数族上是 $N$ 量级。§2 在小正幂处的损失已经是 $\sqrt q$。 |
| B2 | 把 $\Lambda$ 换成匹配 I 型整除和、支撑于 $\lambda=+1$ 的 $\Lambda^\sharp$，普通进展检验仍可通过。形成 $T_1-T_2+T_3$ 时用到真实 $\Lambda$ 的 Vaughan 恒等式，优弧又要求指定的粗 Möbius 系数。假权没有这两项输入，补数端的 (2) 分解独自不能补齐。若偶 $k$ 还要求假素端的 $\Omega\equiv1\bmod k$，假支撑上计数恒零。 |
| B3 | Dirichlet GRH 提供一维进展和、粗 Möbius 和及指定优弧，完整的逐目标平方和另依赖 CK。 |
| B4 | 对 $(n,n+2)$，同样令 $st+2=qa u,\ s't'+2=qb u$，只得 $bst-as't'=2(a-b)$。可以有固定类 $st\equiv-2\bmod q$，但反射目标提供的格模只剩 2。大盒面积 $\asymp MK$ 时，原劣弧条件 $MK\le2h$ 已失败。任意增长的目标余类 $N$ 在此处消失。 |
| B5–B7 | B5 未用描述长度估计符号。B6 用显式整数构造给模型下界，有限样本不参加解析推导。B7 未用固定起点有限维递推。 |

奇素端且另一端合时 $k+1\le\log_3(N-p)$。若再有 $p\nmid N$，上界加强为 $\log_{\ell(N)}(N-p)$。$p=2$ 有任意大的反例，双合数也有个别极高的目标。对 $k>(1/2+\delta)\log_2N$，只有 $o(X)$ 个 $X\le N\le2X$ 可以有双合数见证。普通奇数的精确 $t$ 层大小为 $X3^{-t}$ 乘至多对数幂的因子。几乎全部去掉 3 的幂后只剩 $O(\log\log X)$ 个素因子。这个集中结论不能直接转移到真素数补数，$t=o(\log X)$ 时该密度也还在亚幂次尺度。[顶部与集中界的证明](../proofs/T20-ceilings.md)

[数值证据] 六个目标在 $10^6$ 至 $10^8$。$N=10^8$ 最后一级为 $k=14$，$10^8-18689527=3^{14}\cdot17$。$N=3\cdot2^{20}+2$ 的奇素端最后到 11，允许 $p=2$ 后跳到 20。每个 $k$ 的不同素数数、三元组数、放开整除条件及允许双合数的最末层均已复算。[逐层表与代码](../experiments/T20-modulus/RESULTS.md)

## 当前命题与卡点

令 $C(N,q,j)=\#\{m\in\mathbb N:1\le m\le(N-2)/q,\ \Omega(m)=j,\ N-qm\in\mathbb P\}$。沿用 T19 对每个整数 $i\ge1$ 的充分起点 $Y_i$，令 $X_0=3,\ X_i=\max(X_{i-1}+1,Y_i,\lceil e^{e^i}\rceil)$，$K_{19}(N)=\lfloor T\max\{i\ge1:X_i\le N\}\rfloor$（$N<X_1$ 时置 2）。

**当前命题**　[猜想]（待独立审稿）　[依赖预印本: 逐点二元 CK] [依赖预印本: K3 复权混合 CK]，依赖 T19 草稿。在 Dirichlet GRH 下，本稿的固定幂记录为 $\theta_{\max}^{\rm 当前}=0$，现有高度取 $K(N)=K_{19}(N)$。实际得到的非空模数范围与全梯量词为

$$
\boxed{\begin{gathered}
\forall B>0\quad \exists X_B\quad \forall N\in2\mathbb N\cap[X_B,\infty)
 \quad\forall\ell\in\mathbb P\quad\forall e\in\mathbb Z_{\ge0},\\
 (\ell\nmid N\ \land\ \ell^e\le L^B)
 \ \Longrightarrow\ \bigl[\forall j\in J_N,\quad C(N,\ell^e,j)\ge1\bigr].\\[3pt]
 K(N)/T\longrightarrow\infty,\qquad
 \exists N_0\quad\forall N\in2\mathbb N\cap[N_0,\infty)\\
 \forall k\in\mathbb Z\cap[2,K(N)]\quad
 \exists p\in\mathbb P\cap[2,N),\quad \Omega(N-p)=1+k\lceil T/k\rceil .
\end{gathered}}
$$

若获得固定 $\theta>0$，相同窗口立刻给 $K_\theta(N)=\lceil T\rceil+\lfloor\theta L/\log\ell(N)\rfloor$。$3\nmid N$ 用 3，$3\mid N,\,5\nmid N$ 用 5，$15\mid N,\,7\nmid N$ 用 7，其后依次取最小未整除素数。由 $\prod_{p<\ell(N)}p\mid N$ 得 $\ell(N)\ll L$，遂可取任何固定 $c<\theta$ 得到最终的 $cL/T$。现在只能在这一换算中以 $BT$ 代替 $\theta L$。[指数选择及小 $k$ 的衔接](../proofs/T20-layers.md)

**卡点陈述**　[猜想]（待独立审稿）。首个待证的全称下界如下。要测试指定的更大 $\theta<1$，在同一式中预先固定那个指数。$\theta>1/2$ 时还包含上述 Linnik 必要条件。

$$
\boxed{\begin{gathered}
 \mathrm{GRH}_{\rm Dirichlet}\ \overset{?}{\Longrightarrow}\
 \exists\theta\in(0,1/40)\quad \exists X_\theta\quad
 \forall N\in2\mathbb N\cap[X_\theta,\infty)\\
 \forall\ell\in\mathbb P\quad \forall e\in\mathbb Z_{\ge1},\qquad
 (\ell\nmid N\ \land\ \ell^e\le N^\theta)
 \ \Longrightarrow\
 \bigl[\forall j\in J_N,\ C(N,\ell^e,j)\ge1\bigr].
\end{gathered}}
$$
