# T13 · $rq_1+sq_2=N$ 的逐目标缺额

> **审稿注（2026-12-09 R4）**：R4 已审：删格界成立；「循环」应读作 (D) 与**定量**中心下界 t≥M_*/4 的关系，不是与「有一对」等价；N^{16/15} 是既有上界表达式的大小，不是误差下界。详见 codex-tasks/R4-report.md §2.3。

2026-12-09。**[猜想] (D) 仍缺逐目标下界。** 把一端的两个素数合成一个进展序列，可以在全部保留格算出三个粗数替换和。保留四个真素数时，本轮在任何一个分离格上都没有得到预期量级的逐偶数正下界。**[证明草稿]** 单侧上筛能控制被删格子的两种偏差，由此得到

$$
 D_b(N)=M_*(N)-T_{11}(N)+O\!\left(Q_N\frac{\log(2b)}b\right).
 \tag{1}
$$

这里先定 $b$，再取充分大的偶数 $N$，主项的隐常数与 $b$ 无关。$T_{11}$ 数同一样本中的有序中心素数对。式 (1) 把“允许损失一半”定位在 $T_{11}/M_*$ 的 $1/2$ 附近。18 个有限目标、8 种分格中，实测最小余量为 $0.38760M_*$。取工程约定的 Dirichlet GRH，并按探索规则标记预印本输入。以下所有逐点量用同一个 $N$。[边缘估计与稀释推导](../proofs/T13-edge-and-dilution.md) · [可复核的数表](../experiments/T13-four/RESULTS.md)

## 1　系数归一化与所需常数

设 $L=\log N,\ J=[\lceil N/3\rceil,\lfloor2N/3\rfloor]\cap\mathbb Z,\ H=\#J$。样本由 $u+v=N,\ u\in J,\ (u,v)=1,\ P^-(uv)>N^{1/6}$ 的有序整数对组成，两端各为素数 $E_1$ 或两个**不同**素数之积 $E_2$。$C$ 是总数，$U,V$ 是第一、第二端为素数的数目，$T_{hk}$ 是两端分别属 $E_h,E_k$ 的数目。令 $M_*=UV/C,\ Q_N=\mathfrak S(N)H/L^2$。写 $t_k=1/6+k/(3b)$，格 $I_i=[t_{i-1},t_i)$（最后一格可含右端点）。$A_i,B_j$ 在**整个样本内**分别数相应端为半素数且较小因子在该格的表示。$H_{ij}$ 数两种条件同时成立的表示。反射给 $U=V,\ A_i=B_i,\ H_{ij}=H_{ji}$。严格粗性、排平方与互素条件均用于数值。[T12 全部定义及恒等式](../proofs/T12-semiprime-covariance.md)

把系数格切成二倍区间 $r\asymp R,\ s\asymp S$，边界档与原格取交。记 $x=q_1,\ y=q_2$。该盒的确切计数为

$$
\sum_{\substack{r,s\ {\rm prime\ in\ the\ box}\\r\ne s,\ (rs,N)=1}}
\ \sum_{\substack{x\ {\rm prime},\;rx\in J,\;x>r\\
                         x\equiv N\bar r\bmod s}}
 1_{\mathbb P}\!\left(\frac{N-rx}s\right)
 1_{(N-rx)/s>s}\,1_{(rx,N)=1}.
\tag{2}
$$

此处 $r,s>N^{1/6}$，$X:=N/R,\ Y:=N/S$ 是商的尺度。保留格为 $\mathcal G_b=\{1\le i,j<b,\ |i-j|\ge2\}$。对固定 $b$ 及大 $N$，系数至多 $N^{1/2-1/(3b)}$，商均 $\gg N^{1/2+1/(3b)}$。若 $x=y$，会有 $r/s=u/v\in[1/2,2]$，与两格至少相隔 $N^{1/(3b)}$ 因子冲突。因此此时保留格的四个素数各异。

**[猜想，Hardy–Littlewood 局部模型]** 对固定可容许 $r,s$，沿 $x=x_0+sh,\ y=y_0-rh$ 参数化，$u=rx$ 每步增加 $rs$。令 $J^*=(\lceil N/3\rceil-1,\lfloor2N/3\rfloor]$，并在积分中限制 $u>r^2,\ N-u>s^2$。在保留格这两个限制最终自动满足。无对数权的预测为

$$
\mathcal M(r,s;N)=\frac{\mathfrak S_{r,s}(N)}{rs}
\int_{J^*\cap(r^2,N-s^2)}\frac{du}{\log(u/r)\log((N-u)/s)}.
\tag{3}
$$

端点开闭只影响积分的零测集。一般素数 $\ell\nmid rsN$ 在 $h\bmod\ell$ 上有两个禁类，$\ell\mid N$ 时两根重合，$\ell=r,s$ 时一个式子恒为单位。令 $\nu_\ell$ 为禁类数，则偶 $N$、不同的奇素数 $r,s\nmid N$ 给

$$
\mathfrak S_{r,s}(N)=\prod_\ell\frac{1-\nu_\ell/\ell}{(1-1/\ell)^2}
=2C_2\prod_{\substack{\ell\mid N\\\ell>2}}\frac{\ell-1}{\ell-2}
   \frac{r-1}{r-2}\frac{s-1}{s-2}
=\mathfrak S(Nrs),\qquad C_2=\prod_{\ell>2}\left(1-\frac1{(\ell-1)^2}\right).
$$

因子 2 已在局部乘积中。若 $r\mid N$ 或 $s\mid N$，互素样本的贡献直接为零。将 (3) 在两格的**素系数**上求和，用 Mertens 分部求和，得到预测 $Q_N(d_i d_j+o_b(1))$，其中 $d_i=\int_{I_i}dt/[t(1-t)]$。这一步只是确定预测的归一化。给定 $r,s$ 的二元素数渐近以及对每个 $N$ 的真盒渐近均未作为输入。

令 $P_{\mathcal G}=\sum_{\mathcal G_b} A_iB_j/C$，有符号缺额为 $D_b=P_{\mathcal G}-\sum_{\mathcal G_b}H_{ij}$。在所有 $1\le i,j\le b$ 的补集上作相同的和，记为 $D_b^{\rm out}$。T12 先选足够大的固定 $b$，使所有充分大的偶数都有 $D_b^{\rm out}\le M_*/4$。(D) 要求存在这样的一个 $b$ 和 $N_0$，使每个偶数 $N\ge N_0$ 都满足以下等价的**精确门槛**。

$$
 \sum_{\mathcal G_b} H_{ij}\ \ge\ P_{\mathcal G}-\frac{UV}{2C},
 \qquad
 C\sum_{\mathcal G_b}H_{ij}\ \ge\ \sum_{\mathcal G_b}A_iB_j-\tfrac12 UV .
 \tag{4}
$$

格间的正负可以抵消。若写 $H_{ij}=Q_Nd_i d_j+E_{ij}+o_b(Q_N)$，则须在 $\sum_{\mathcal G_b}(A_iB_j/C-Q_Nd_i d_j-E_{ij})$ 上满足预算，应用带 $o_b$ 的式子时应留出吸收余量。在额外的全表独立模型中，$M_*\sim Q_N,\ P_{\mathcal G}/Q_N\sim\sum_{\mathcal G_b}d_i d_j$，后者随 $b$ 趋向 $(\log 5)^2=2.59029$。因此细格时 (4) 约需保住预测交叠的 **80.70%**。这个比例解释常数的大小，实际检验仍使用 $A_i,B_j,C,U,V$。[Huang 定理 7.1 及 §7.1](https://zenodo.org/records/24861575/files/goldbach-preprint-v1.0.pdf#page=18)

## 2　哪些文献固定了目标

优先查至 2026-12-09 的公开原稿，再查被引的经典结论。表中 $P_k$ 表示按重数至多 $k$ 个素因子。不同论文对“几乎所有”的抽样空间差异很大。

| 输入 | 固定量、平均范围及结论 | 移到 (2) 时还需要什么 |
|---|---|---|
| [依赖预印本: Cheng Huang，12-05，6.1、7.1] | 对每个大偶数，乘子 $a=1$、中心长窗无条件给 $U,V\ge Q_N/200,\ C\ll Q_N$。对 $(a,N)=1$、因子数有固定上界的平方自由乘子，$a\le L^A,\ H\ge N/L^B$ 时可逐个取，再放到 $a\le A_N=\exp(L/\log L)$ 的长窗，6.1 允许每个 $N$ 的例外乘子倒数和为 $O_j(L^{-j})$，任意固定 $j>0$。GRH 下对该域所有 $a$、$H\ge N^{1-1/100000}$ 给同样边际。7.1 在上述多对数乘子长窗无条件、或 GRH 下 $a\le A_N,\ H\ge N^{1-\nu},\ 0<\nu\le1/100000,\ \nu<\delta$，对端点低于或等于 $1/2-\delta$ 的固定指数格给三个替换和的渐近。 | 6.1 的两次 Chen 下界对不同的素端定向。7.1 显式留下双真商的中心化乘积。具体机制见 §3、§5。[原文 §§6–7](https://zenodo.org/records/24861575/files/goldbach-preprint-v1.0.pdf#page=13) |
| [依赖预印本: Karalis–Cleveland K1 v4，12-07] | 在固定 Dirichlet 零自由半平面假设下，1.20(i) 对每个大偶数给 $N=p+aq$，$a\le L^C$ 为七个规定带内各一枚不同素数之积，并对整个特殊乘子族给 $\log p\log q$ 加权渐近。 | 不能指定 $a$ 为某个幂尺度的素数。2.6 的双线性估计对共同商可加有界权，另有标记族及第一系数抵消条件。§4 给出移植代价。[K1 定理 1.20、2.6](https://zenodo.org/records/24915629/files/A-bilinear-estimate-at-a-Goldbach-target.pdf#page=20) |
| 十二月其他逐点、例外集结果 | [依赖预印本: K3，定理 1.4、1.16] 取 $\log\log H_0\sim\log\log X$，1.16 在 $[X,2X]$ 内每个长 $H_0$ 的目标窗中，无条件给 $p+E_2$ 全区间计数渐近，容许 $O_A(H_0/\log^A X)$ 个目标例外。固定零自由半平面下，1.4 的逐大偶数正下界从 $j\ge8$ 开始。12-08 Zeng 以 A4、Lai 以局部素数对相关衰减为前件，12-09 Chin 给条件渐近。 | 这些声明均未给出 (4) 的真格预算。T12 已得每个固定格的有符号**目标平均** $\sum_{X<N\le2X,\,2\mid N} E_{ij}(N)=o_b(X^2/\log^2 X)$，单个目标可落在余项中。[K3](https://zenodo.org/records/24925633) · [Zeng](https://zenodo.org/records/24983810) · [Lai](https://zenodo.org/records/24982641) · [Chin](https://zenodo.org/records/25000421) · [T12 §3](../proofs/T12-semiprime-covariance.md) |
| [已知定理] Linnik 色散、Titchmarsh 与 Assing–Blomer–Li | $N=p+xy$ 的正整数 $x,y$ 槽按 $\tau(N-p)$ 计重。原始 Titchmarsh 问固定移位 $a$ 的 $\sum_{p\le X}\tau(p-a)$，Linnik 以色散法得到无条件渐近。Assing–Blomer–Li 1.1 可取反射 $\sigma=-1,f=N,X=N-1$，对**每个** $N$ 给 $\sum_{n<N}\Lambda(n)\tau(N-n)$ 的两项公式，余 $O_A(N/L^A)$，GRH 下有幂省。在 Hardy–Littlewood 问题 $N=p+x^2+y^2$ 上，Linnik 同样取得逐 $N$ 无条件渐近，余项省一个小的对数幂。现代定理 1.2 给非零整数 $x,y$ 的 $\pi\operatorname{Li}(N)$ 乘显式局部因子的渐近。 | 双曲线换序有一个自由整槽，平方和则有 $r_2=4(1*\chi_{-4})$ 的除数展开（坐标为零另扣）。加入两个商的素性会改变序列。[Linnik 原书 §§III、VII–VIII](https://doi.org/10.1090/mmono/004) · [Assing–Blomer–Li 定理 1.1–1.2](https://arxiv.org/pdf/2005.13915#page=2) |
| [已知定理] 加性除数、Deshouillers–Iwaniec、Fouvry、Drappeau、Topacogullari | 对每个 $N$，Motohashi 给四个整槽的 $\sum_{n<N}\tau(n)\tau(N-n)$ 以显式主项和幂省余项。DI 对带规定权的 Kloosterman 和作谱平均，Fouvry、BFI 对固定 $a$ 的 Titchmarsh 和给两项式及任意对数省，Drappeau 对 $a=1$ 在 GRH 下给幂省。Drappeau–Topacogullari 对固定非零 $h$ 的 $f(n)\tau(n-h)$ 有渐近展开，可处理限制 $\omega(n)=k$ 的一端。 | 这里的因子槽为整数、周期权或有平滑槽的分解。Topacogullari 还对 $r_1n_2-r_2n_1=h\ne0$ 的两除数函数光滑和作定量估计，固定正系数与相容位移时给渐近。改放四个素指示需要另证带权谱估计。[依赖预印本: Chapman–Mudgal，2026] 对每个 $1\le h\le X^2$ 给 $[-X,X]^4$ 内整数行列式的渐近。[Motohashi 定理 4、6](https://www.numdam.org/article/ASENS_1994_4_27_5_529_0.pdf#page=10) · [DI](https://doi.org/10.1007/BF01390728) · [Fouvry 原文](https://doi.org/10.1515/crll.1985.357.51) · [BFI](https://doi.org/10.1007/BF02399204) · [Drappeau](https://arxiv.org/abs/1504.05549) · [Drappeau–Topacogullari](https://arxiv.org/abs/1807.09569) · [Topacogullari 定理 1.1–1.2](https://arxiv.org/pdf/1512.05770#page=2) · [Chapman–Mudgal](https://arxiv.org/abs/2605.15434) |
| [已知定理] Fouvry–Radziwiłł 的不平衡卷积 | 推论 1.4 对固定 $k\ge2$ 的全体 $\Omega(n)=k,\ n\asymp X$，以及每个共同余类参数 $1\le\lvert a\rvert\le X/12$，在 $Q\le q\le 2Q,\ (q,a)=1,\ Q\le X^{17/33-\epsilon}$ 的整数模数上给绝对误差和 $o(X(\log\log X)^{k-1}/\log X)$。 | 该序列容许很小的素因子，且进展只检测一端。即使为 (2) 的固定格取得同样的水平，商 $y$ 仍须筛到素数。[推论 1.4、§1.4](https://arxiv.org/pdf/1811.08672#page=4) |
| [已知定理] Liu–Tsang 的小素数解与 Baker 常数 | Baker 常数给三元方程 $\sum_{h=1}^3a_hp_h=n$ 中最小素解的幂指数。M.-C. Liu–Tsang 给定性界，Liu–Wang 在其局部条件下给异号情形的指数 45。J.-Y. Liu–K.-M. Tsang 1.1 在系数两两互素、与 $n$ 互素及奇偶相容下，对正系数、每个 $n\gg A(a_1a_2a_3)^{5/2}\log^{26}A$ 给存在性，$A=\max(2,\lvert a_h\rvert)$。 | 三个系数都非零。指定第三素数或删去第三变量后，该存在结论不提供二元表示数。[Baker 常数定义与指数 45](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8644.pdf#page=2) · [J.-Y. Liu–Tsang 定理 1.1](https://www.impan.pl/shop/en/publication/transaction/download/product/83231#page=1) |
| [已知定理] Meng，真正的二元系数平均 | 固定合格 $n,b_1>0$，$b_2\asymp b_1,\ M/4<b_2\le M$，诸互素条件满足。除 $O_A(M/\log^A M)$ 个 $b_2$ 外，若 $n\ge b_1 b_2^{7.5}$，则 $b_1p+b_2P_3=n$ 有解。 | 只给一素与至多三因子。可比系数需 $\ll n^{2/17}$，小于 $n^{1/6}$，且保留格要求两系数幂次分离。[Meng 定理 1](https://doi.org/10.4153/CMB-2008-040-9) |
| Schinzel 的系数平均与近年的小素解 | [已知定理] Skorobogatov–Sofos 1.2 在固定次数、首项系数均正、局部可容许的多项式族中按高度排序，密度一有某个参数使诸值同素。[依赖预印本: Dede，定理 1.1] 对 $\lVert a\rVert\le A$ 的四元齐次线性型，在本原局部可解系数中密度一有小素解。 | 本题两仿射式斜率反号、行列式固定为 $\pm N$，参数还限在长度 $\asymp N/(rs)$ 的特定区间。全系数密度一不能控制此切片。只有存在性时还须估计每对系数的表示数量。[Skorobogatov–Sofos 定理 1.2](https://arxiv.org/pdf/2005.02998#page=2) · [Dede 定理 1.1](https://arxiv.org/html/2504.00700v1#S1) |
| [已知定理] Matomäki–Teräväinen、Evans、Goldston–Graham–Pintz–Yıldırım | 每个大 $x$、$x^\theta\le h\le x,\ \theta>0.55$ 时，第一组作者给单区间 $E_2$ 数的渐近 $h\log\log x/\log x$。长度 $(\log x)^{2.1}$ 的存在性适用于几乎所有 $x$。Evans 对受限小因子的 $E_2$-对给几乎所有移位的渐近，例如 $\log^{19+\epsilon}X\le H_0\le X^{1-\epsilon}$ 中几乎所有 $0<\lvert h\rvert\le H_0$。GGPY 的可容许三元组中某两个线性式无穷多次同取 $E_2$。 | 单区间、几乎所有差、有限组差中某一个，与指定和 $N$ 或指定差 2 且分格，都有不同的量词。[全区间定理 1.4](https://arxiv.org/pdf/1911.09076#page=2) · [短区间](https://arxiv.org/abs/2207.05038) · [Evans](https://arxiv.org/abs/2102.12297) · [GGPY](https://arxiv.org/pdf/0803.2636#page=5) |

即使能在同一目标上对几乎所有素系数给出一个解，二倍盒中也只保证约 $RS/L^2$ 个表示，而预期为 $\asymp\mathfrak S(N)N/L^4$。保留盒满足 $RS\le N^{1-2/(3b)}$。若只知全整数系数中例外为 $o(RS)$，例外还足以覆盖整个素系数子族。

另有一篇直接声称解决“每个大偶数是两个半素数之和”的稿件。**[已证伪，针对其定理 1 所写主项]** Abrego (2025) 的式 (1) 对有界光滑权 $W$ 按半素数端点计数，声称 $R(N)=\mathfrak S(N)N+o(N)$ 且 $\mathfrak S(N)\ge c>0$。每个第一端最多有一个补数，故 $R(N)\le\|W\|_\infty^2\#\{pq\le N\}\ll N\log\log N/\log N=o(N)$。这排除了所写的归一化，对不加权的存在性猜想没有反例。[原稿式 (1)、定理 1](https://www.preprints.org/manuscript/202510.2442)

## 3　色散与乘性大筛的逐格范围

写 $R=N^\alpha,\ S=N^\beta,\ X=N/R,\ Y=N/S$，忽略二倍档端点的 $O(1/L)$。先保留 $r,s,x$ 的素性，让 $y$ 是自由整数。固定 $r,s$，单位类为 $x\equiv N\bar r\bmod s$。工程 GRH 给单列绝对误差 $\ll\sqrt X L^{O(1)}$。逐对累加的预算为

$$
 E_{\rm 列}\ll RS\sqrt X L^{O(1)}
       =N^{(1+\alpha+2\beta)/2}L^{O(1)}.
\tag{5}
$$

$\alpha+2\beta<1$ 留有幂余量，即 $S<\sqrt{N/R}$ 并有固定幂间隔。反向是 $2\alpha+\beta<1$。普通 BV 对 $x\le O(X)$ 在单位类取最大、再累加 $r$，也可在 $S\le\sqrt X/L^B$ 给任意对数省。尺度分离本身不蕴含这两个不等式中的任何一个，例如 $(3/8,5/12)$ 的预算依次为 $N^{53/48+o(1)},N^{13/12+o(1)}$。这些都是证明中的上界，不能据此给实际误差下界。

**任意 $b$ 的逐格判定。** 对方向 $s$ 作模数，把 $g(a,c)=a+2c$ 在 $(t_{i-1},t_{j-1})$ 与 $(t_i,t_j)$ 代入，得 $g_-,g_+$。若 $g_+<1$，整格可用 (5)。若 $g_+=1$，触及临界角而无统一幂余量。若 $g_-<1<g_+$，只取实际指数满足 $g<1$ 的子盒。若 $g_-\ge1$，无正宽可用子盒。反向交换 $i,j$。下表列出 $b=12$ 全部保留格的独立半边，两个字符依次为模 $s$、模 $r$，转置时交换字符。✓、边、部、× 分别对应上述四种情况。

| $i$ | $j$ 从 $i+2$ 到 11，按序各一项 |
|---:|---|
| 1 | ✓✓　✓✓　✓✓　✓✓　✓✓　✓✓　部✓　×✓　×✓ |
| 2 | ✓✓　✓✓　✓✓　✓✓　边✓　部✓　×✓　×✓ |
| 3 | ✓✓　✓✓　✓✓　部✓　×✓　×✓　×✓ |
| 4 | ✓✓　边✓　部✓　×✓　×边　×部 |
| 5 | 部✓　×边　×部　×部　×× |
| 6 | ×部　××　××　×× |
| 7 | ××　××　×× |
| 8 | ××　×× |
| 9 | ×× |

例如有 58/90 个有序格至少一个方向在整格有固定幂余量，按预测 $d_i d_j$ 加权占 $71.83\%$。这些比例只衡量逐列估计的**单素商**计数。

**合并系数可覆盖所有保留格的单边投影。** 在一块矩形上写 $R_\chi=\sum_{r\asymp R}a_r\chi(r),\ X_\chi=\sum_{x\asymp X}c_x\chi(x)$，系数取素数指示和区间截断。模 $s\asymp S$ 为素数，非主特征均本原。将 $rx\equiv N\bmod s$ 的误差对模求绝对值，Cauchy 与两次乘性大筛给

$$
\begin{aligned}
 \sum_{s\asymp S,\,s\ {\rm prime}}\frac1{s-1}\sum_{\chi\ne\chi_0}
       |R_\chi X_\chi|
 &\ll \frac{\sqrt N}{S}\sqrt{(S^2+R)(S^2+X)}L^{O(1)}\\
 &\ll NL^{O(1)}
       \left(\frac1S+\frac1{\sqrt R}+\frac1{\sqrt X}+\frac S{\sqrt N}\right).
\end{aligned}
\tag{6}
$$

截 $rx\in J$ 可在半整数端点用截断 Perron 分离，产生的扭曲 $r^{it},x^{it}$ 保持二范数，积分只损对数。在工程 GRH 下也可对每个非主特征的两槽分别用 $\sqrt R,\sqrt X$ 乘对数的界，给每模 $\ll\sqrt N L^{O(1)}$，总 $\ll S\sqrt N L^{O(1)}$。所以两边都有固定幂长度且 $S\le N^{1/2-\delta}$ 即可。取 $\delta=1/(3b)$ 已覆盖所有保留列。反射覆盖所有保留行。式 (6) 的素模版本本身无须 GRH。[乘积截窗、非主特征与复合模数的处理，Huang 式 (11)–(12)](https://zenodo.org/records/24861575/files/goldbach-preprint-v1.0.pdf#page=16)

在 $w=L^3$ 处令 $V_w=\prod_{\ell\le w}(1-1/\ell)$，$g_r(x)=1_{P^-(x)>w}/[V_w\log(N/r)]$。[依赖预印本: Cheng Huang，定理 7.1] 将粗筛以两阶相邻的 Bonferroni 和夹住，阶数约 $2\log L$，所用 $e\le w^{2\lceil\log L\rceil+1}=N^{o(1)}$。双代理时 CRT 的端点成本总共 $O(N^{1-2\delta+o(1)})$。一次用真素商时把整个 $rx$ 放到模 $se$ 的进展中，$se\le N^{1/2-\delta+o(1)}$。因此 $g_rg_s,1_{\mathbb P}g_s,g_r1_{\mathbb P}$ 的三个和都等于 $Q_N(d_i d_j+o_b(1))$。展开后尚有

$$
 E_{ij}(N)=\sum\nolimits^*(1_{\mathbb P}(x)-g_r(x))(1_{\mathbb P}(y)-g_s(y)).
 \tag{7}
$$

星号保留 $rx+sy=N$、中心窗与系数条件。两商误差此刻处在同一条直线上。原文 §7.1 特别保留了 (4) 中的真实边际。[定理 7.1 的三次代换](https://zenodo.org/records/24861575/files/goldbach-preprint-v1.0.pdf#page=18)

**四次矩在哪里损失一个对数。** 在模 $N$ 上令 $f_i(u)$ 为 $J$ 中与 $N$ 互素、较小因子在格 $i$ 的真粗半素数指示，$F_i(\chi)=\sum_u f_i(u)\chi(u)$。这里 $f_i$ 只认一个端点，其总质量一般不同于 $A_i$。因为 $u,v\in J$ 且该窗中 $u+v\equiv0\bmod N$ 强制 $u+v=N$，有精确式

$$
 H_{ij}=\frac1{\varphi(N)}\sum_{\chi\bmod N}\chi(-1)F_i(\chi)\overline{F_j(\chi)},
 \qquad
 \frac1{\varphi(N)}\sum_\chi |F_i(\chi)|^2
 =\sum_{u}f_i(u)^2=(d_i+o_b(1))H/L .
 \tag{8}
$$

最后一步是两因子单端 PNT，去掉除 $N$ 的大素因子至多 $O(N^{5/6})$ 个整数。矩形内 $F_i$ 来自两个素数多项式的乘积，故右边已经给出所求 $\sum_\chi|R_\chi|^2|X_\chi|^2$ 类型的精确对角规模。绝对 Cauchy 预算为 $(\sqrt{d_i d_j}+o_b(1))H/L$，目标是 $\mathfrak S(N)H/L^2$ 乘格常数。对如 $N=2^m$ 的目标，确差一个对数。主角色自身也不能给出全部局部主项。需要控制的是带 $\chi(-1)$ 的跨格实部，或只对 $\mathcal G_b$ 合并后足够的一侧界。GRH 给各角色平方根界，(8) 中的符号仍在。

## 4　行列式格与固定幂标记

直接取两个独立解 $rx+sy=N,\ r'x'+s'y'=N$，令 $\Delta=rs'-r's$。消元的真等式为

$$
s'rx-sr'x'+ss'(y-y')=N(s'-s).
\tag{9}
$$

模 $\Delta$ 或模 $N$ 都须保留差项。若强行令 $x=x',y=y'$，Cramer 公式确有 $\Delta x=N(s'-s),\ \Delta y=N(r-r')$。但 $(r-r')x=-(s-s')y$、$(x,y)=1$ 以及 $x,y\gg N^{1/2+1/(3b)}$，迫使 $r=r',s=s'$。用这种联立所数只有对角。

共享**一个**商则是真正的色散平方。以一个二倍系数盒为例，令 $F(y)=\sum_{s,r:\,r\mid N-sy}(1_{\mathbb P}(x)-g_r(x))$，其中 $x=(N-sy)/r$，保留原窗、单位条件及系数范围。单替换与双真项之差含 $\sum_{y\asymp Y,\,y\ {\rm prime}}F(y)$。Cauchy 给其平方至多 $\ll N/(SL)\sum_y|F(y)|^2$。在 $\mathfrak S(N)\asymp1$ 的目标，若要使**每个二倍盒**误差为 $o(N/L^4)$，一个充分预算为

$$
 \sum_{y\asymp N/S}|F(y)|^2=o(NS/L^7).
 \tag{10}
$$

对一般 $N$，右边可乘 $\mathfrak S(N)^2$ 来比较相应盒尺度。每个 $N-sy$ 至多有六个大于 $N^{1/6}$ 的不同素因子，而 $|1_{\mathbb P}-g_r|=O(1)$，故绝对计数只给 $|F(y)|\ll S/L$、平方和 $\ll NS/L^2$。这是充足预算的缺口。(4) 本身允许把盒间的符号合并。共享 $y$ 后，(9) 确实给 $s'rx-sr'x'=N(s'-s)$，所以模 $N$ 的格真实存在。

[依赖预印本: K1 v4] 定义 2.1 的标记在 $(e^{\lambda_j},e^{2\lambda_j}]$，$B\log L\le\lambda_1,\ \lambda_k\le L^{\theta_2},\ \theta_2<1/2,\ \lambda_{j+1}\ge7\lambda_j$。七标记应用可取多对数带，一般定理还容许次幂带。定理 2.6 经共同商的平方与行列式为 $N$ 的矩阵补全，按各标记模数上的核直线分类，随后才合计路径。命题 6.1 的单矩阵类归一化误差上界含 $m^4\tau(N)m_0^{-1/10+\epsilon}$，推论 6.3 的指定核直线误差上界含 $m^7\tau(N)m_0^{-1/10+\epsilon}$。这里 $m$ 是平方自由标记模积，$m_0=\min(U_0,M_2)\le N$ 是作者的格边长参数，与 $M_*$ 无关。对一个标记，其指定直线的概率主项仅 $1/(m+1)$。若直接代 $m\ge N^{1/6}$，连要求归一化误差预算 $o(1)$ 都违反

$$
m^7m_0^{-1/10}\ \ge\ N^{7/6-1/10}=N^{16/15}.
\tag{11}
$$

单矩阵类主质量也只有 $\asymp m^{-3}$（取固定实箱），直接用命题 6.1 作相对估计已需 $m^7\ll m_0^{1/10-\epsilon}$。路径数和实网格数还会增加预算。再沿用作者的 $\lfloor L^\iota\rfloor$ 个辅助标记，定幂标记的乘积至少为 $N^{\lfloor L^\iota\rfloor/6}$，也超出 §5 的次幂乘积预算。式 (11) 排除直接使用原误差项。真实的碰撞可能更少，但须另证一个对大素标记平均的补全估计。[K1 定义 2.1、定理 2.6](https://zenodo.org/records/24915629/files/A-bilinear-estimate-at-a-Goldbach-target.pdf#page=27) · [K1 命题 6.1、推论 6.3、命题 7.2](https://zenodo.org/records/24915629/files/A-bilinear-estimate-at-a-Goldbach-target.pdf#page=43)

## 5　Chen 换元能否把缺额都变成上界

保留第一端真半素数 $rx$，在第二个商 $y=(N-rx)/s$ 上取 $2\le z<\min y$。所有计数均保留 (2) 的其余条件。令 $B_{ij}(z)$ 数 $P^-(y)>z$，$W_{ij,p}(z)$ 数其中 $p=P^-(y)\le\sqrt y$ 的项。按最小素因子唯一分解，有

$$
 H_{ij}=B_{ij}(z)-\sum_{p>z}W_{ij,p}(z).
$$

若有下界 $\underline B$、上界 $\overline W$，成功的充分不等式就是

$$
 \sum_{\mathcal G_b}\underline B_{ij}(z)
 -\sum_{\mathcal G_b}\sum_{p>z}\overline W_{ij,p}(z)
 \ \ge\ P_{\mathcal G}-M_*/2.
 \tag{12}
$$

只给第一项上界时，代入方向错误。在 $z=L^3$ 时，结合 Huang 的混合渐近与 $g_s=1_{P^-(y)>z}/(V_z\log(N/s))$ 可知固定内格的 $B_{ij}$ 比其预测的真 $H_{ij}$ 大 $\asymp_b L/\log z$ 倍。故即使能定价粗质量，扣除项也须在约 $\log z/L$ 的相对尺度上与它匹配。定理 7.1 给归一化的 $o_b(1)$，也须另检查解归一化后的误差。[Huang §§6–7](https://zenodo.org/records/24861575/files/goldbach-preprint-v1.0.pdf#page=14)

具体地，$d\mid y$ 强制 $rx\equiv N\bmod sd$。按 §3 的普通水平，商上的筛水平至多 $D_{\rm sv}\approx N^{1/2}/S$，应用中还须退幂或对数。下筛函数 $f(v)=0$ 于 $v=\log D_{\rm sv}/\log z\le2$。直接把 $y\asymp Y=N/S$ 筛成素数需 $z\asymp \sqrt Y$ 且 $D_{\rm sv}>z^2\asymp N/S$。现有预算给

$$
 v\ \le\ \frac{1-2\beta}{1-\beta}+o(1)<2.
 \tag{13}
$$

即使把总模数 $sd$ 的分布水平推到 $N^{1-o(1)}$，这里也只到临界值 2。若只先取 $z=N^{1/6}$，普通单边下筛仍需 $1/2-\beta>1/3$，而所有格有 $\beta\ge1/6$。在 $\beta\ge1/3$ 的大系数格，若已知 $P^-(y)>s$，则 $s<y\le(2N/3)/s<s^2$ 确实强制 $y$ 素。筛到 $s$ 却需 $D_{\rm sv}>s^2$，余量更小。另在 $\beta\ge1/4$ 时 $y<s^3$，筛到 $s$ 后剩余素数与两因子层仍由 $\lambda(y)$ 的符号区分。[线性筛临界及 Chen 换元](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)

[依赖预印本: Cheng Huang，定理 6.1] 固定一端为素，另一端用 $z=N^{1/6},Y_0=N^{47/200},D=N^{4999/10000}$ 及权 $1_{P^->z}(1-\tfrac12\sum_{z<p<Y_0,\ p\mid n}1)$。正的三、四因子构型换成分布良好的变量，再对原素端作上筛。作者验证扣除后的归一化常数 $>0.005277>1/200$。这保留的是整端 $E_1\cup E_2$。若在 (12) 的商 $y$ 上得到同样的 $P_2$，还须扣去**恰两个**因子的 $y$，此时 $\Omega(sy)=3$。所需真商有 $\Omega(sy)=2$。下筛担保的并集质量可以全部落在待扣的层，而上筛误差会放大扣项。双端 $T_{22}$ 的 $\lambda(u)\lambda(v)=+1$ 也同时出现在 $T_{11}$。在原样本上真正的方向量为 $4K_{22}=\sum\lambda(u)\lambda(v)-(\sum\lambda(u))(\sum\lambda(v))/C$。[Huang 式 (9)–(10)](https://zenodo.org/records/24861575/files/goldbach-preprint-v1.0.pdf#page=15) · [T12 恒等式 (1)](../proofs/T12-semiprime-covariance.md)

[依赖预印本: Wren Aquila，11-27，定理 1] 给出一个接近这里的逐目标符号下界。设 $N=m+n$，中心窗 $m\in[x,2x],\ x\asymp n\asymp X$，令 $n_z$ 为 $n$ 的完整 $z$-光滑部分。在 $m$ 遍历素数及两因子均大于 $x^{2/13}$ 的平方自由半素数的并集上，$z\le X^{\delta_0}$、$\delta_0>0$ 充分小时，对 $n_z$ 的任一可除性递减非负权，剩余商的 Liouville 两号各至少占 $1/4$。阈值取 $x^{11/40}$ 时仍各占某个正常数。取 $n_z=1$ 并要求 $n$ 平方自由，也仍须分出 $m$ 的两类，并在 $n$ 的正号内扣去四个以上素因子。原文没有给 $z=N^{1/6}$ 的这一指定格估计。[Aquila 定理 1](https://hexagonmath.org/pdf/2611.01153v1#page=1)

## 6　已覆盖的质量、最坏缺额与三问

**[证明草稿]** 在正上筛的方向，§3 和 §5 可以合用。固定 $j<b$，取 $k=b-j,\ \delta=k/(3b)$。在第一端的真半素数序列上将 $y$ 上筛到 $N^{\delta/20}$，筛水平 $N^{\delta/2}$，总模数 $sd\le N^{1/2-\delta/2}$。应用 Huang §6.3 的素数乘积进展估计（原文式 (11)），内格满足 $H_{ij}\ll Q_N/(bk)+O_{b,A}(N/L^A)$。丢弃的近对角每列至多三格，所以其总质量 $\ll Q_N\log(2b)/b$。末行末列由边际吸收，独立预测的丢弃质量 $\ll Q_N/b$。这证明本文式 (1)。[带常数与量词的推导](../proofs/T13-edge-and-dilution.md)

三条路线得到预期量级的**真格逐目标下界**的集合为空。单格的 Fréchet 下界为 $\max(0,A_i+B_j-C)$，由 $A_i,B_j\ll Q_N/b,\ C\gg Q_N$，它在充分细的固定分格上给零。$D_b$ 带符号且可以为零，§3 的格数和预测质量百分比不能当作已经控制的缺额比例。若一组格 $F\subset\mathcal G_b$ 真有 $H_{ij}\ge h_{ij}$，只靠其余 $H_{ij}\ge0$，最坏预算是

$$
 D_b\le \sum_F(A_iB_j/C-h_{ij})+\sum_{\mathcal G_b\setminus F}A_iB_j/C .
$$

本轮 $F=\varnothing$，下界覆盖份额为 0。仅用非负性的剩余上限是 $P_{\mathcal G}/M_*=\sum_{\mathcal G_b}A_iB_j/(UV)$ 个 $M_*$。例如 $N=10^7,b=12$ 为 1.48610，超过目标 0.98610。用全表恒等式及 (1)，**统一上限**可降到 $1+O(\log(2b)/b)$ 个 $M_*$，仍比门槛约多半个 $M_*$。对每个固定的细格，若某个 $N\ge N_0(b)$ 满足 $T_{11}=0$，则该目标的 $D_b/M_*=1+O(\log(2b)/b)$。[实验中的逐目标非负性上限](../experiments/T13-four/summary.csv)

还可在只给边际的模型内实达到这个差距。取 $b^2\mid m$，令 $T_{11}=0$，每格的素—半素、半素—素边各 $m/b$，每个 $H_{ij}=m/b^2$。则 $C=3m,\ U=V=m,\ A_i=B_i=2m/b,\ M_*=m/3$，且

$$
\frac{D_b}{M_*}=\frac{(b-2)(b-3)}{b^2},\qquad
\frac{D_b^{\rm out}}{M_*}=\frac5b-\frac6{b^2}.
$$

$b\ge19$ 时已经满足外区预算 $1/4$，内区仍越过 $1/2$。这是一个抽象列联表，说明只靠边际允许的缺额能逼近 $M_*$。

**孪生版。** 固定差 $rx-sy=2$，在随高度 $X$ 增长的窗口使 $u=rx,v=sy\asymp X$，并要求两端在窗中。沿参数的一般禁类与和式相同，在除 2 或系数的素数处合并或退化，局部因子改用 $\mathfrak S(2rs)$。模 $s$ 的单端进展估计仍可用。(8) 中若改成模 2，同余只检测奇偶。K1 的格模也从增长的目标变成常数。表恒等式对两端的非对称边际仍给 $T_{11}=M_*+K_{22}$。若在每个大倍增窗也建立两端边际、外区预算及 (4)，就能在无穷多个不交窗内取得真孪生素数对。固定差 2 的全素 $2\times2$ 行列式正是这个方程。Nevo–Sarnak 的全素矩阵定理从 $n\ge3$ 开始，其备注解释 $2\times2$ 情形在几个小行列式中择一，与指定 2 的区别。[Nevo–Sarnak 定理 1.4 及备注](https://arxiv.org/pdf/0902.0692#page=4) · [Evans 的移位平均](https://arxiv.org/abs/2102.12297)

**$\lambda$ 假权。** 依工程口径，把某个商的素指示换成支撑于 $\lambda(x)=+1$ 的粗合数权，并可按质量归一。对真素 $r$，它使 $\lambda(rx)=-1$，与样本真半素的 $\lambda(rx)=+1$ 相反。局部同余和粗筛计数即便相近，所得四元组也属于不同因子层。在给定样本上，$1_{E_2}(u)=(1+\lambda(u))/2$ 精确成立。放宽到所有粗数后还要排除 $\Omega=4,6,\dots$ 层。没有假定这种假权满足 Huang 的真素数进展输入。上述有限表单独显示正的边际和给不出所需协方差。[工程假权的口径](14-long-quotient.md)

**Droll 稀释权。** [依赖预印本: Droll，§10] 把 $w_N(p)/\log p$ 同时放在两个完整的素数端点，半素数保持原有因子定义。令 $t=T_{11}$。因只修改真素数互补边且每条此类边的两权之积为零，有 $T'_{11}=0,\ C'=C-t,\ U'=U-t,\ V'=V-t$，而 $A_i,B_j,H_{ij}$ 均保持原值。故在 $C'>0$ 时

$$
 D'_b-D_b=\frac{t}{C(C-t)}\sum_{\mathcal G_b}A_iB_j,\qquad
 M'_*=\frac{(U-t)(V-t)}{C-t}.
$$

不能先假定每个 $N$ 的 $M'_*\gg Q_N$。对 $T_{12}$ 作单素与半素的目标平均，却可在每个充分大的倍增段找到 $M'_*\gg Q_N$ 的目标。因此每个足够大的固定 $b$ 都有无穷多个目标违反双端稀释的 (D)。若在 $H_{ij}$ 中改稀释四个素因子，二维上筛反而给 $\sum_{ij}|\widetilde H_{ij}-H_{ij}|\ll Q_N\mathfrak S(N)/L=o(Q_N)$。两种操作的支撑和分母能逐项核对。[两种稀释的证明](../proofs/T13-edge-and-dilution.md) · [Droll §10](https://doi.org/10.5281/zenodo.24664004)

## 7　有限样本与概率

**[数值证据]** 选定 $10^4$ 至 $10^7$ 的 18 个偶数，包含二幂、有许多小素因子的目标及相近的大偶数。对每个目标同时采用 $b=4,6,8,12,16,24,32,48$。144 张完整表均满足 (4)，$D_b/M_*$ 范围为 $[-0.10731,0.11240]$。最大值在 $N=10\,000,b=6$，余量 $1/2-3364/29929=0.38760065$。细分后并非单调，例如同一目标在 $b=8,12,24$ 的比例分别为 $0.05734,0.11120,0.07331$。在 $N=10^7,b=12$，$C=147700,\ U=V=60473,\ T_{11}=24690,\ \sum_{\mathcal G_b}H_{ij}=37384,\ D_b/M_*=-0.02378$。同表改作双端稀释后比例是 $0.65295$。

全程以整数幂判定格，精确核对 $C(D_b+D_b^{\rm out})=UV-CT_{11}$。对两个小目标以逐整数试除复算全部分格，在 $10^7,b=12$ 另按 (2) 的 $r,s$ 同余遍历重算全部 144 个 $H_{ij}$。三问还做了两个直接对照。在高度 $X=10^7,b=12$ 的固定差 2 窗，保留区有 27738 个真四元组，$D_b/M_*=-0.01354$。让商改为恰含两个不同素因子的粗合数，则同一和目标 $N=10^7$ 有 2156 个两端均为三素数乘积的保留表示，它们全落在真 $T_{22}$ 之外。[对照口径与整数分子](../experiments/T13-four/controls.csv)

这些是有限样本的有符号缺额。T12 用于所有充分大目标的分格数仍只有存在性界。[分格结果与复跑方法](../experiments/T13-four/RESULTS.md) · [全部 $A_i,B_j,H_{ij}$](../experiments/T13-four/cells.jsonl)

**[主观概率，评估日 2026-12-09]** 我给原量词下的 (D) 为真 **98%**，给在 **2027-01-06 前**由上述三条路线形成可复核逐目标证明 **0.05%**。前者依据局部密度和真实样本，后者依据式 (7)、(11)、(13) 的未付代价，以及 (1) 与中心真素数对下界的联系。实验没有对全部偶数抽样，这两个数均非由 144 张表拟合的置信度。

## 附（Levent 第 5 轮，2026-12-11 03:15）K1 的 θ_2<1/2 并入本墓碑  [指挥判断，未审]
[依赖预印本: K1 v4]（全文抽取在 refs/karalis-cleveland-K1-v4.txt，不可信外部资料）。我逐行读了 §1.5、式 (2.2)、定义 2.1、§5.1、§5.5（引理 5.5、5.6、式 (5.12)）、命题 7.2 证明中 log S+log W_R 一段、§10.4 末段；其余证明未读。
参数条件 (2.2) 是 θ_2+ι<ϱ<1−θ_2，游走长 R=⌈L^ϱ/2⌉，垫素数个数 J=⌊L^ι⌋。1/2 来自两条方向相反的要求：
- **下限 ϱ>θ_2+ι**（式 (5.12)）：一个类 Λ(v) 在盒内至多 2^{12}H 个点，log H≤4L^{θ_2+ι}；插值引理 5.6 损失 H^{1/(2R)}，而每步节省只有 L 的幂，所以 R 必须 ≳ log H。
- **上限 ϱ<1−θ_2**（命题 7.2）：一条路径上出现的不同标记素数之积 S 满足 log S≪(J+R)L^{θ_2}，格点计数误差是 S^7·τ(N)·m_*^{-1/10+ε}（推论 6.3），必须 S=N^{o(1)}，即 R·L^{θ_2}=o(L)。
两式相夹：θ_2<ϱ<1−θ_2 ⇒ θ_2<1/2。作者在 §1.5 自己写明这是方法的限度（游走长度与同余模数大小必须平衡），并写明不含任何容许带素因子的 N−p（特别是素数）对该方法不可见，a=1 做不到。
**裁决：真障碍（对行列式—矩方法而言），不是记账上限。** 理由：(i) GRH 只经引理 2.3（标记上的特征和）进入，两条约束都不含它；上限里的 1/10 是行列式 N 的补全矩阵等分布的指数，即使换成理想的 m_*^{-1} 仍要求 R·λ≪L；(ii) 把常数与 log 因子都放宽，也只到 λ²·J≪L·log L，即标记 ≤exp(√(L log L)) 量级；固定幂标记 λ=δL 时上限给 R≪1/δ 有界，下限给 R≳Jλ/log L→∞，不相容。这与本文式 (11) 的结论一致，并补上了它的来源。
这是对「该方法」的判断，不是不可能性定理：式 (11) 后那句「须另证一个对大素标记平均的补全估计」仍是唯一出口，本工程没有这样的估计。
