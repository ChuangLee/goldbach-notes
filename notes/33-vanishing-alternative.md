# T25　截断对复形的消没二择一

**[草稿，待独立审稿] 四个经典结论可以用同一条乘法引理证明。** 前三例在原域上验证。第四例要先把任意选列换成 Newton 基，再模 $1-\zeta_p$ 约化。得到的恰是第三例的多项式求值矩阵。第二、三例甚至能识别成同一个线丛的两群。逐项计入这些识别和换基，四条经典证明都**无压缩力**。 [引理及前三例](../proofs/T25-product.md) · [素数阶证明](../proofs/T25-specialization.md)

**余核须先订正。** 一般非零 $L^\infty$ 符号的 Coburn 引理给出 $\ker T_a=0$ 或 $\ker T_a^*=0$。后者等价于像稠密。以 $V/\overline{A+B}$ 作为约化余核，或加入 $A+B$ 闭的条件，才得到相应的对复形结论。若坚持对所有符号都用题设的代数余核，第一例本身为假。例如 $T_{\bar z(1-\bar z)}$ 有一维核和稠密真像，两项代数上同时非零。写成题给的 $H^2,a(H^2)^\perp$ 次序，取共轭符号 $a=z(1-z)$ 即得此反例。只有两项维数有限时才写 $h^0=\max(\chi,0)$。 [反例的移位计算](../proofs/T25-product.md) · [Karlovych–Shargorodsky，引理 1.1](https://link.springer.com/article/10.1007/s00020-023-02725-8)

## 1　共同的引理用什么数据

**[草稿，待独立审稿]** 以 $T:A\to V/B$ 表示对复形，也可直接从 $T:E\to Q$ 开始。在所选的对偶上写 $T^\dagger\ell=\ell\circ T$。找一个对非零因子从不取零的双线性乘法 $m:E\times Q^\dagger\to W$ 和两个交为零的子空间 $U_0,U_1\subset W$。要求对任意 $x,\ell$，模 $U_0$ 的乘积只通过 $Tx,\ell$ 双线性给出，模 $U_1$ 的乘积只通过 $x,T^\dagger\ell$ 双线性给出。

若 $Tx=T^\dagger\ell=0$，则 $m(x,\ell)\in U_0\cap U_1=0$，所以 $x=0$ 或 $\ell=0$。有限矩阵可在整环模型的剩余域上作此检验，满秩子式的非零沿整环提升到分式域。若两窗有 $e$ 维交，且两核都非零，固定另一侧非零因子就把本核嵌入交中，因此两核维数各至多为 $e$。 [全部假设、对偶约定与证明](../proofs/T25-product.md)

| 实例 | 整个空间上的乘法 | 判别乘积的两个窗 |
|---|---|---|
| Coburn | $af\bar g$，$f,g\in H^2$。边界唯一性保证它在 $a$ 的非零集上几乎处处非零 | 严格负频、严格正频的 $L^1$ 函数 |
| $\mathcal O(n)$ | $fh\,dz$，$f$ 是多项式，$h$ 是对偶 Laurent 级数 | 有限处正则、无穷远正则的微分。系数窗为 $k[z]$ 和 $z^{-2}k[[z^{-1}]]$ |
| Vandermonde / BCH / RS | $f(z)\sum_x\ell_x/(z-x)\,dz$，$\deg f<s$ | 同一对微分窗。对偶坐标 $\ell_x$ 是简单极点系数，前 $s$ 个矩是无穷远展开的前 $s$ 项 |
| Chebotarev–Tao | 约化后同上一行，节点是任取的行标 $r\in\mathbb F_p$ | 同一对微分窗。任取的 $s$ 列变成 $\binom{r}{j}$，$0\le j<s$ |

第三例中，$r$ 个节点构成除子 $\Delta$，次数 $<s$ 的求值映射的核、余核正好是 $\mathcal O(s-1)(-\Delta)\simeq\mathcal O(s-1-r)$ 的 $H^0,H^1$。第四例中，朴素约化会把所有矩阵元变成 $1$。先对 $X^r$ 作首一 Newton 除法，才保留了各阶系数。$\mathbb F_p[X]/(X-1)^p$ 的理想成链，任意指数窗却未必是理想。这解释了第四例额外需要的算术步骤。 [求值的限制正合列](../proofs/T25-product.md) · [可逆列变换及特殊纤维](../proofs/T25-specialization.md)

## 2　四次试运行与标准证明逐步对照

比较的单位是下列列出的推导步骤。两边共享的基础结果，如 Hardy 边界唯一性、分圆多项式的不可约性，均可直接用。左列按引理已证来计，仍列出每次验证实际要做的事情。

| 所证结论 | 乘法引理的步骤 | 标准证明的步骤 |
|---|---|---|
| Coburn 的两核择一 | ① 用 $\overline{H^2}$ 表示对偶并算 $T^\dagger$。② 用边界唯一性验 $af\bar g$ 非零。③ 投影 $af$ 验第一式。④ 投影 $a\bar g$ 验第二式。⑤ 用 Fourier 唯一性验交为零，套引理。 | ① 取两核元素。② 把 $af\bar g=(af)\bar g=f(a\bar g)$ 分别放入负、正频窗。③ Fourier 唯一性给零。④ 边界唯一性给出矛盾。 |
| $\mathcal O(n)$ 的消没 | ① 写两仿射片。② 用留数识别全对偶。③ 验 $Bh\subset z^{-2}k[[z^{-1}]]$。④ 验删除 $h$ 的非负部分只改一个多项式。⑤ 用整域乘法和不交的指数窗。 | ① 写出两片允许的指数。② 交由 $0\le j\le n$ 张成。③ 商由 $n<j<0$ 张成，两区间不能同时非空。若走 Serre 对偶，则依次是识别对偶截面、相乘到 $K$、用 $H^0(K)=0$。 |
| 互素公差的 Fourier 方块 | ① 除去列因子得到互异节点。② 以部分分式表示对偶并检验非零性。③ 消各有限极点。④ 在无穷远展开并以次数约束尾项。⑤ 套引理。 | ① 除去同样的列因子。② 次数 $<s$ 的多项式不能在 $s$ 个互异节点上全为零。若求矩形秩，再取一个最大方块。 |
| 素数阶的任意 Fourier 方块 | ① 构造分圆约化。② 作整系数 Newton 除法。③ 由三角对角元验换基可逆。④ 识别二项式基。⑤ 在剩余域复用上一行的乘法、极点、尾项检验。⑥ 提升满秩子式。 | Tao 引理 1.2–1.3 的路线为 ① 写整数系数交错行列式并除去 Vandermonde。② 在所有变量为 $1$ 处对最低阶交错项求导。③ 得到两个量的关系 $\pm P(1,\ldots,1)\prod_{j=0}^{s-1}j!=\prod_{i<j}(t_j-t_i)$，故 $p\nmid P(1,\ldots,1)$。④ 用分圆约化排除 $P$ 在所给单位根上为零。 |

编码结论在两种路线中还各需同样一步。BCH 取假定低重量码字所用的列，以同数目的连续零点得矛盾。RS 取任意 $s$ 个节点恢复信息，再以有指定 $s-1$ 个根的多项式取到距离界。Tao 的支撑下界在两边都是把谱零集作为行集，精确实现给定支撑在两边都要在解空间避开有限个真超平面。**就这四项经典证明的长度而言，无压缩力。** 可复用的部分是同一求值引理同时处理双侧缺陷，并可对一组固定列的所有行集使用同一个整模型。 [Douglas，命题 7.24](https://djvu.online/file/d8pUXZ5EEqPTt) · [Stacks Project，引理 30.8.1](https://stacks.math.columbia.edu/tag/01XS) · [Reed–Solomon](https://doi.org/10.1137/0108018) · [Tao，引理 1.2–1.3](https://arxiv.org/pdf/math/0308286)

## 3　选做 (a)　合数阶的判据与最小反例

**[草稿，待独立审稿] 给定两集合的充要判据。** 写 $S$ 为时域列支撑，$R$ 为谱零点行集，大小均为 $k>0$。将 $S$ 平移到 $[0,L]$ 且含两端。令 $G=[0,L]\setminus S$，$g=|G|$，$D_R(z)=\prod_{r\in R}(z-\zeta^r)$。则原子式的零度等于 $g$ 阶矩阵 $([z^{j-b}]D_R)_{j\in G,\,0\le b<g}$ 的零度。因为所有解恰为 $D_R q$，其中 $\deg q<g$，在 $G$ 上的系数须为零。一个间隙时，检查一个系数就够。任意两集合还可用整数带符号置换计数取模 $\Phi_M$，这给出了小阶目录使用的精确判法。 [两种充要判据的证明](../proofs/T25-composite.md)

**[草稿，待独立审稿] 单个子群的答案是否定的。** 定义为从一个非平凡真子群的时域陪集、对偶陪集的占数以及每个交叉块秩至多一，就能强制非零核。这包含平移调制的 Poisson 子群见证，允许同时取多个陪集。若 $|H|=h$，对行模 $h$ 的类集 $I$ 和列模 $M/h$ 的类集 $J$，分别记占数 $r(I),s(J)$。全部这样的强制条件恰为某一割满足

$$
r(I)+s(J)>k+|I||J|.
$$

最小反例为 $M=8$、四阶，$S=\{0,1,3,4\},R=\{0,1,2,5\}$。生成核的多项式只有二次项缺失，即 $(z^2-i)(z-1)(z-i)$。核的一维性、全部割的排除和最小性均有手证。对每个偶数 $M=2m\ge8$，保留 $S$、取 $R=\{0,1,2,m+1\}$ 就得到同型的反例族。若只许一个平移调制的时域陪集指标函数，最小反例提前到 $M=6$、二阶。若改在行列式展开的**指数系数**上问是否可以叠加素阶陪集关系，Rédei–de Bruijn–Schoenberg 定理给出肯定答案。 [割条件、无穷族和两种最小性](../proofs/T25-composite.md) · [Lam–Leung，定理 2.2](https://arxiv.org/pdf/math/9511209)

**[数值证据，精确算术]** $M=2,\ldots,12$ 的非平凡零方子式个数依次为 **0，0，4，0，120，0，1396，3420，20480，0，477688**。其中没有上述单子群证书的个数依次为 **0，0，0，0，0，0，128，0，800，0，34848**。任一侧为互素公差等差列时均为零个。分圆余式、两个分裂素数及 PARI/GP 直接算分圆域行列式已交叉检验。 [全表与复算方法](../experiments/T25-vanishing/RESULTS.md) · [可查询的零轨道目录](../experiments/T25-vanishing/zero-orbits.tsv)

## 4　先行工作核查

- **[已知定理+出处] Coburn 与球面线丛。** Pressley–Segal《Loop Groups》定理 8.1.2、命题 8.2.4 明确把 Birkhoff 分解与球面全纯向量丛分裂等同。更贴近本题的是命题 **8.11.10**（pp. 159–160），其中全纯截面的边界值空间 $W$ 投影到 $zH_+$，核与余核恰是 $H^0(X,E),H^1(X,E)$。这是已有的明确对应。按本文坐标，$\mathcal O(n)$ 的边界算子是 $f\mapsto z^{-n-1}P_{>n}f=T_{z^{-n-1}}f$，因为 $B$ 容许全部 $j\le n$。这也检出了差一的扭转。把**任意** $L^\infty$ 符号的 Coburn 引理与 $\mathbf P^1$ 线丛消没逐字等同的原文，**未查到**。符号可在正测度集为零，而线丛粘合要求过渡函数可逆。 [Pressley–Segal，§§8.2、8.11](https://djvu.online/file/NBL7w1D4H71YD) · [Grothendieck，1957 原文](https://webusers.imj-prg.fr/~leila.schneps/grothendieckcircle/AG/AG-25.pdf)
- **[已知定理+出处] Coburn 的范围及部分指标。** Coburn《Weyl's theorem for nonnormal operators》，Michigan Math. J. 13 (1966), 285–288，原刊正文**未核**。已读 Karlovych–Shargorodsky 引理 1.1 的原文及其对 Coburn 定理 4.1 证明的定位，亦读到 Douglas 命题 7.24 的乘积证明。Gohberg–Kreĭn《Systems of integral equations on a half-line…》§9 定理 9.1 后的标量推论，在其非消失假设下按单个指数给出齐次方程与伴随方程的解数。Böttcher–Silbermann 第 2 版定理 2.38 的定位由 Karlovych–Shargorodsky 给出，书内该条正文**未核**。在后两书文的已核材料中，上述普遍 $L^\infty$ 与线丛乘积的同文陈述**未查到**。 [Coburn 原刊入口](https://doi.org/10.1307/mmj/1031732778) · [Karlovych–Shargorodsky](https://link.springer.com/article/10.1007/s00020-023-02725-8) · [Gohberg–Kreĭn，§9](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/gohbergkrein1.pdf) · [Böttcher–Silbermann，第 2 版](https://link.springer.com/book/10.1007/3-540-32436-4)
- **[已知定理+出处] 编码与素数阶 Fourier。** Reed–Solomon 原文 pp. 300–301 从有限域求值和 Vandermonde 得到任选信息坐标的性质。BCH 的互素公差表述见 Roos 1982 §1，早期 Bose–Ray-Chaudhuri 1960 核到原文摘要，Hocquenghem 1959 原文**未核**。Stevenhagen–Lenstra pp. 28–29 明述 Ostrovskii 的问题及 Chebotarev 的 $\pi$ 进首项论证。Tao 定理 1.1、引理 1.3 和 Frenkel 引理 1–2 已核。Frenkel 用稀疏多项式的非零系数个数控制模 $p$ 根的重数。保留 Newton 系数供所有行集共用，是本文对经典合流计算的组织方式。Chebotarev 本人 1926 年的原始论证**未核**。 [Reed–Solomon 原文影印转录](https://www.scribd.com/document/649386822/RS-1960) · [Roos，p. 103](https://w-i-c.org/proceedings/proceedings_SITB1982.pdf#page=105) · [Bose–Ray-Chaudhuri](https://doi.org/10.1016/S0019-9958%2860%2990287-4) · [Stevenhagen–Lenstra](https://websites.math.leidenuniv.nl/algebra/chebotarev.pdf) · [Tao](https://arxiv.org/pdf/math/0308286) · [Frenkel](https://arxiv.org/pdf/math/0312398)
- **[已知定理+出处] 合数阶已有几种不同量词的刻画。** Osgood–Siripuram–Wu 定理 4 刻画 $M=p^a$ 时能与**所有**同样大小列集配对非奇异的行集，各模 $p^j$ 类占数之差须至多一。Meshulam 定理 1.2 用相邻因子给定支撑大小时的谱支撑下界。Delvaux–Van Barel 的 TW 470 引理 8 给出分层秩一块，图 4 混合两层，定理 10 给素数幂阶最小输出支撑的大小。Loukaki 定理 A 给 $M=2p$、$p$ 为奇素数时两侧两种奇偶占数分别相等的块全部非奇异。Lam–Leung 定理 2.2 给整数单位根关系的群环刻画。这些已有名字各保留其量词。本文比较的是**指定的一对**位置发生精确消去与某一个分块强制秩亏之间的差，关于本文定义下的最小 $(8,4)$ 和整族的同文陈述，**未查到**。 [Osgood–Siripuram–Wu，定理 4](https://arxiv.org/pdf/1204.0992) · [Meshulam，定理 1.2](https://arxiv.org/pdf/math/0312407) · [Delvaux–Van Barel，原文](https://doi.org/10.1016/j.laa.2008.04.043) · [Loukaki，定理 A](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/blms.70192) · [Lam–Leung，§2](https://arxiv.org/pdf/math/9511209)
