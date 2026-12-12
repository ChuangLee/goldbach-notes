# 09 · Goldbach 例外集能否靠加法结构自举

2026-12-08。取 RH 与 Dirichlet GRH 为定理。记 $\mathcal E_X=\{n\in[X,2X]\cap2\mathbb Z:n\ge4,\ \forall p,q\in\mathbb P,\ n\ne p+q\}$，$E(X)$ 数 $[4,X]$ 中的例外。$p,q$ 可相等。以下取 $t=29/225=0.128888\ldots$，$L=\log(3X)$。所引近期结果注明版本及证明状态。本次对论文、源码声明作静态核对。自推的推论与模型均列为草稿。

**[已证伪] 假说 H 作为所提的推理链，在第一次提取低维结构时断开。** 设 $A\subseteq\mathcal E_X$ 有 $m$ 个元素。Droll 保证的四阶能量占最大尺度 $m^3$ 的比例为 $m/X^{t+\varepsilon}$。缩小 $m$ 会降低这个保证。另一方面，任意起点、公差的等差数列确实已有只按项数计的例外界，两项输入各有内容。它们没有给全体例外一个严格递减的幂指数映射。第 4 节给出一个抽象集合模型，说明只使用这些不等式时，幂指数上限就是外部输入的 $t$。真实例外是否存在、其实际结构如何，仍是独立的问题。[Droll，定理 1.2][droll] · [Karalis–Cleveland，定理 3、引理 8][kc]

## 1　Droll 定理及其算术输入

**[已知定理+出处]** 对每个固定整数 $k\ge1$、每个 $\varepsilon>0$，存在 $X_0(k,\varepsilon)$，使每个整数 $X\ge X_0$、每个子集 $A\subseteq\mathcal E_X$（包括空集）都满足
$$
 E_k(A)=\#\{(\mathbf a,\mathbf b)\in A^k\times A^k:\ \textstyle\sum_i a_i=\sum_i b_i\}
 =\int_{\mathbb T}|\widehat{1_A}(\alpha)|^{2k}\,d\alpha
 \ \ge\ m^{2k}X^{-t-\varepsilon}. \tag{1}
$$
这是整数和相等的有序元组数，允许重复。$E_1=m$，$E_2$ 是 BSG 使用的通常加法能量。对同一 $X_0$ 和任意 $\kappa\ge0$，若 $E_k(A)\le\kappa m^k$，则 $m^k\le\kappa X^{t+\varepsilon}$。特别地，低能量序列与例外集的交可以很小。$E(X)\ll_\varepsilon X^{t+\varepsilon}$ 是定理 1.1。定理 1.3 的对象另有门槛：有序真素数对数 $r_0(n)<n/(768000\log^2 n)$ 的偶数在一档中有 $O_\varepsilon(X^{83/641+\varepsilon})$ 个。[原文定理 1.1–1.3、9.2][droll] · [本地文本](../refs/droll-exceptional-0129.txt)

**[已知定理+出处]** 证明先用 $R=\lfloor X^{1/3}\rfloor$ 的 Ramanujan 主项 $g_R$ 对 $\Lambda$ 中心化，取 $f_R=(\Lambda-g_R)1_{[1,2X]}$。真例外处只有含高次素数幂的表示残留，总权 $O(\sqrt X\log^2X)$，而模型有正主项，给出 $(f_R*f_R)(n)\le-X/2$。对非空 $A$ 求和并作 Fourier 反演，得 $\int |\widehat f_R|^2|\widehat{1_A}|\ge Xm/2$。在 $|\widehat{1_A}|<\eta m$ 的补集估计只耗 $\eta m\|f_R\|_2^2$。取足够小的 $\eta$ 后，例外集的大谱承载 $\gg X$ 的中心化素数谱质量。[Droll，§§1.3、3][droll]

**[已知定理+出处]** 正交性给出 (1) 中的等号；一般的 $A\subset[X,2X]$ 仅靠和集落在长 $kX$ 的区间和 Cauchy–Schwarz，就有 $E_k(A)\ge m^{2k}/(kX+1)$。Droll 将这个分母的幂从 1 降到 $t$。证明下界时，令 $M_k=m^{2k}/E_k(A)$，在大谱上插入 $|\widehat{1_A}|^{2k}/(\eta m)^{2k}$，用 Fejér 核和 Schur 估计把双线性和化成元组和之差的计数。零差项是对角项，$M_k$ 足够大才可从余项抽出一个公差并在其窄频窗应用素数方差界。原文还用 Dirichlet 零点线、Heath–Brown 恒等式、Farey 偏移、带标记的双筛和盒子估计。初步步骤到 $1/3$，到 $29/225$ 用了 §§6–8 的额外筛比较。命题 5.1 把各分支的 $M_k$ 上界转回能量，下四分之一窗口的逐点缺额经五块覆盖传回整档，作用于**每个**指定的 $A$。这超出了直接套 Bessel 或 Parseval。$m=1$ 时 $|\widehat{1_A}|=1$ 处处成立，谱的局部化消失，单个 $N$ 的劣弧仍缺带符号抵消。用原文 §10 的记号，双线性变量长 $U$ 时零差行的贡献为 $U^2m$，提取非零差的一步需要 $U\le mX^{-\lambda}/4$。这一步直接显示了小 $m$ 的代价。[Droll，命题 5.1、定理 9.2、§10 式 (10.1)][droll] · [障碍 B1–B2](01-landscape.md)

**[已知定理+出处]** Wang 12 月 7 日预印本定理 1.2 把 $t=29/225$ 做到带对数的端点。按其记号 $L_*=1+\log(2X)$，存在正的绝对常数 $b,c,C,D$，使 $E(X)\le D X^tL_*^C$。在 $r_0(n)\le bn/\log^2n$ 的非空子集上，$E_k(A)\ge m^{2k}/(X^tL_*^{C+11k})$，一致到 $k\le c(\log X)\log\log L_*/(\log L_*)^2$，下四分之一窗可把 $11k$ 改为 $10k$。作者给出了该端点的 Lean 声明和审计。**[草稿]** 同文定理 1.1 报告 $t'=3087/25000=0.12348$ 的相应解析界。这个新指数有有理证书及纸面解析证明，仓库对它形式化的是条件推导，本文未独立核验其解析输入。若采用 $t'$，下文以 $t'$ 代 $t$。Droll 原文定理 1.4 的 $19/150$ 有额外 Kloosterman 假设，注 1.5 的两个证书目标也有单列的待证输入。这几种指数的来源均应保留。[Wang，定理 1.1、1.2 及 §9][wang] · [端点声明][endpoint] · [Droll，注 1.5][droll]

## 2　对哪些结构集已有例外界

**[已知定理+出处]** 下表的 $H$ 是区间长度，$h$ 是数列的**项数**，$Y$ 是多项式的**指标上界**。$\Phi\in\mathbb Z[x]$ 固定、首项系数正、次数 $d\ge1$。以 $2\Phi(n)$ 作目标时，每个值均为偶数；单调前的有限段可并入常数。

| 目标集 | 界及适用范围 |
|---|---|
| 每个短区间 $(X,X+H]$ | Kaczorowski–Perelli–Pintz 在 GRH 下给 $O(\sqrt H\log^3 X)$ 个例外，$H\le X,\ H/\log^6 X\to\infty$。于是 $H=\log^{6+\eta}X$ 已有密度一。原证明有勘误，Languasco–Perelli §5 修复端点。无条件的一个定量界是 Grimmelt 定理 1.1 的 $O_{B,\eta}(H\log^{-B}X)$，$H>X^{7/120+\eta}$。只求出现一次，Chirre–Hagen 在 RH 下证明每个 $x\ge2$ 的 $(x,x+123\log^2x]$ 都有一个 Goldbach 数。[KPP 原文][kpp] · [勘误][kppfix] · [短区间修正][lp] · [Grimmelt][grimmelt] · [Chirre–Hagen][ch] |
| 每条目标等差数列 $P$ | Karalis–Cleveland（11 月 30 日版本）定理 3 在 GRH 下给 $\#(P\cap\mathcal E_X)\ll\sqrt h\,L^3$。$P$ 可任意平移、任选正负公差，甚至可以看过 $\mathcal E_X$ 后选。取全为偶数的 $P$ 时，$h/L^6\to\infty$ 即有相对密度一。对 $P\subset[X,2X]$、$h\ge2$ 和任意非空例外子集 $B\subset P$，引理 8 更给 $M_j(B)\le\sqrt h\,L(C L^2)^j$，所有 $j\ge1$ 同时成立。命题 12(b) 在 $\log h\ge\max(\lambda_0,(1+\log L)^4)$ 时给 $\#(P\cap\mathcal E_X)<\sqrt h\exp(-c\sqrt{\log h})$。这是预印本的纸面定理。[Karalis–Cleveland，定理 3、引理 8、命题 12][kc] |
| 把素数加数也固定在同余类 | Salmensuu 对 $p_i\equiv b_i\bmod q$ 的问题统计 $2n\equiv b_1+b_2\bmod q$ 中的例外。在 GRH 下，定理 1.2 的版本对所有素模 $3\le q\le X^{1/4-\eta}$、每对约化类给 $o(X/q)$；定理 1.1 到 $q\le X^{1/2}/\log^A X$ 的版本仍有对第二余类的例外。上一行直接处理目标集，无须指定加数。[Salmensuu，定理 1.1–1.3 及其后 GRH 说明][salm] |
| $2\Phi(n)$，$n\le Y$ | Perelli 的无条件界为 $O_{\Phi,B}(Y(\log Y)^{-B})$。局部版本在指标 $X^{1/d}\le n\le X^{1/d}+H$ 上，$X^{1/(3d)+\eta}\le H\le X^{1/d}$，例外为 $O_{\Phi,B,\eta}(H\log^{-B}X)$；原文还说明仅求表示时下端可到 $X^{7/(36d)+\eta}$。Brüdern–Kawada–Wooley 定理 1 给 $O_\Phi(Y^{1-c_0/d})$，$c_0>0$ 为绝对常数；其定理 2 对 $\Phi(n)=n^d$、所有素因子均 $\le R$ 的指标给 $O_{d,\xi}(Y^{1-\vartheta})$，其中 $\vartheta,\xi_0>0$ 绝对，$0<\xi<\xi_0$、$Y^{\xi/2}<R\le Y^\xi$。Perelli 对 GRH 下可改进短段、线性系数均匀性的评语没有给出通用的可变系数指数。[Perelli，定理 1、推论 1 及其后评语][perelli] · [BKW，定理 1–2][bkw] |
| 2026 年的多项式幂界 | Perelli–Pintz 10 月定理 1 对 $2n^2$ 给指标界 $Y^{19/24+\eta}$，换成值域上限 $X$ 为 $O(X^{19/48+\eta})$。11 月 6 日 Althöfer–Chen–Perelli–Pintz 定理 1 对固定 $\Phi$ 给 $O_{\Phi,\eta}(Y^{\alpha_d+\eta})$，$\alpha_2=1/2,\ \alpha_3=5/8,\ \alpha_4=3/4,\ \alpha_d=1-1/(d+1)$（$d>4$）。所需统一零点界 $\Re\rho\le\Theta<11/12$ 由题设 GRH 满足。值域指数为 $\alpha_d/d$。所以目标可以只有 $\asymp X^{1/d}$ 个，$d$ 可预先取任意大，常数及起点依赖 $\Phi$。[10 月原文式 (1.4) 与定理 1][pp] · [11 月原文定理 1、§2][acpp] |

**[已知定理+出处]** 加数也限剩余类时，Lin 的 12 月 7 日仓库版本主定理对 $X\ge3$、所有 $1\le q\le X$（含合数）和每对约化剩余类 $b_1,b_2$ 给
$$
 E_q(X;b_1,b_2)\ll \min\{X/q,\;(\varphi(q)/q)^3\sqrt{Xq}\log^3(2X)\}.
$$
此处数 $n\le X$、$n$ 偶且 $n\equiv b_1+b_2\bmod q$ 中缺少指定加数表示的目标。对 $q\le X^{1/3-\eta}$ 一致有相对幂节省。作者报告有从 Dirichlet GRH 出发的 Lean 证明。其 11 月 29 日非对称版本还要求第一个加数 $p\le M$，在 $[X,2X]$ 对 $1\le M,q\le X$ 给 $(X/q)\min\{1,(\varphi(q)/q)^3q^{3/2}(\log X)\log^2(2qM)/\sqrt M\}$ 的大 $O$ 界。相比之下，Karalis–Cleveland 的数列目标界允许自由选加数，因此可处理公差几乎与值域同大的稀疏数列。[Lin，主定理与推论][linap] · [Lin，非对称定理 1(2)][linasym] · [Karalis–Cleveland，定理 3][kc]

**[已知定理+出处]** 关于题问的 $X^\varepsilon$，Languasco–Perelli 确有一条额外假设下的定理。其跨 Dirichlet 特征的零点对相关估计 $\mathrm{GMC}(\theta)$（含 GRH），$0<\theta\le1/2$ 固定，给每个 $[X,X+X^{2\theta}]$ 中 $O_\varepsilon(X^\varepsilon)$ 个例外，全档 $O_\varepsilon(X^{1-2\theta+\varepsilon})$。取 $\theta=1/2$ 才以此式给全档 $X^\varepsilon$。原文定理 2 的短弧均方要求各分母 $q\le Q$ 上界多出因子 $1/q$；GRH 单独给的估计没有这项节省。[Languasco–Perelli，式 (4)、定理 2–3、推论 1][lp]

**[已知定理+出处]** 更薄的特定序列也有结果。Brüdern–Perelli 对 $1<\gamma<3/2$，考察距 $\exp((\log n)^\gamma)$ 小于 1 的偶数，几乎每个指标都有奇素数对，$n\le Y$ 的例外 $\ll_\gamma Y\exp(-c_\gamma(\log Y)^{3-2\gamma})$。到值域 $X$ 已只有约 $\exp((\log X)^{1/\gamma})$ 个指标。11 月多项式论文 §5 还给出度量结论：对固定 $a>0$、$r>1/(1-\alpha_d)$，几乎每个 $\beta\in[0,1]$ 的 $2\lfloor a(n+\beta)^r\rfloor^d$ 只有有限个例外。这些量词允许某个事后选定的参数全落在坏集。[Brüdern–Perelli，定理 1][bp] · [Althöfer 等，§5][acpp]

**[草稿] 可直接组合成功的情形是高阶能量有上界。** 若 $B$ 是一档中来自 $2\Phi(\mathbb Z)$ 的不同例外值，$d\ge2$，记 $b=\#B$。每个值选一个原像。对非零差 $v=2\Phi(x)-2\Phi(y)$，有 $x-y\mid v$；每个给定的非零带符号约数 $u=x-y$，方程 $2\Phi(y+u)-2\Phi(y)=v$ 至多有 $d-1$ 个整数根。故差的重数至多 $2(d-1)\tau(|v|)$，零差的重数为 $b$。于是 $E_2(B)\ll_{d,\eta} X^\eta b^2$。由 (1) 得 $b\ll_{d,\eta}X^{t/2+\eta}$，其中 $t/2=29/450$。这个值域界甚至对可变系数一致。对于固定 $\Phi$、$n\le Y$，每个值至多有 $d$ 个原像，取值大小 $\ll_\Phi Y^d$，故指标界可取 $\min(\alpha_d,dt/2)+\eta$（$d=2$ 即 $t+\eta$）。还可将 (1) 的 $k=d(d+1)/2$ 与 11 月论文推论 E 合用，得指标指数 $(d-1+2t)/(d+1)+\eta$，三个上界可取最小。这些推论识别低能量的多项式值，无法给高能量 GAP 提供同一上界。[Droll，定理 1.2][droll] · [Althöfer 等，推论 E、引理 G][acpp]

**[草稿] 固定秩 GAP。** 设一个 proper GAP 有 $r\ge1$ 个非平凡方向、体积 $V=\prod_i h_i$。沿最长边 $h=\max h_i$ 分成 $V/h$ 条互不相交的普通等差数列。定理 3 给出
$$
 \#(P\cap\mathcal E_X)\ll \min\{V,\ X^{t+\eta},\ L^3V/\sqrt h\}
 \ll L^3V^{\,1-1/(2r)}. \tag{2}
$$
固定 $r$ 时，$V/L^{6r}\to\infty$ 足以获得 $o(V)$；更直接的条件是 $h/L^6\to\infty$。非 proper 参数化按盒体积求和仍成立，盒体积可能大于不同值数。[Karalis–Cleveland，定理 3][kc]

**[草稿] 平移 Bohr 集也能从等差数列界得到一个明确范围。** 令 $B$ 是 $[X,2X]$ 内满足 $\|\alpha_i n-\beta_i\|_{\mathbb T}\le\rho_i$（$1\le i\le r$）的整数，可再限制为偶数。写 $V=\#B,\ D=r+1,\ e=\#(B\cap\mathcal E_X)$。对整数母体若只讨论偶数密度，先用 $n=2u$ 参数化。则
$$
 e\ll_D (V L^3)^{2D/(2D+1)}. \tag{3}
$$
证明时将每个例外提升为一个整数向量 $(n,z_1,\ldots,z_r)$，满足 $|\alpha_i n-\beta_i-z_i|\le\rho_i$。这些线性不等式与区间构成凸集。取同一个模 2 向量类中的 $e_0\ge e/2^D$ 个提升。选 $M\asymp_D e_0^{1/D}$ 且 $M^D<e_0$（有界 $e$ 可直接吸收）。其中两点模 $2M$ 同余，其间的 $M+1$ 个等分点仍是同奇偶类中的整数向量，第一坐标组成长度 $M+1$ 的数列 $J$。对该类每个例外 $n$ 和每个 $j\in J$，两个提升的中点仍在凸集，故 $(n+j)/2\in B$。若以 $u$ 参数化，同一结论在 $u$ 坐标应用，映回后的数列公差加倍。这样 $n+j$ 至多有 $V$ 个值。每个和对应的例外落在一条 $s-J$ 上，用定理 3 得 $e_0(M+1)\ll V L^3\sqrt{M+1}$，即 (3)。因此固定秩且 $V/L^{6D}\to\infty$ 即有相对节省。这是从一维定理推出的充分范围，未检得对任意增长秩、任意半径都带固定节省 $c>0$ 的目标 Bohr 集定理。[Karalis–Cleveland，定理 3][kc]

## 3　把 BSG、Freiman 和数列界真的代进去

**[草稿]** 固定 $\eta>0$，置 $T=X^{t+\eta}$，$m>0$。写 $K_{\rm act}=m^3/E_2(A)$，BSG 的门槛为 $E_2(A)\ge m^3/K$。可用
$$
 1\le K_{\rm act}\le\min\left\{\frac{m^3}{2m^2-m},\frac{T}{m}\right\}. \tag{4}
$$
当 $m^2\le T$ 时 (1) 的四阶界已不超过平凡对角 $m^2$。在 $m=X^{t-\delta}$ 时，第二项只能保证 $K\le X^{\delta+\eta}$；要提取常数倍大的有界倍增子集，还差约 $X^\delta$ 的相对能量。高阶也有门槛 $m^k\le T$，低于它时第 $k$ 阶不等式自动成立。由 $E_k\le m^{2k-4}E_2$（$k\ge2$）直接降阶，也只回到 (4)。特别地，不能把固定 $k,\eta$ 的阈值拿来取 $k\asymp\log X$ 或 $\eta=1/\log X$。[Droll，定理 1.2][droll]

**[已知定理+出处]** 用 Reiher–Schoen 的 BSG，固定其误差参数为 $1/2$，有 $B\subset A$，$b=\#B\ge m/(2\sqrt K)$，且 $\#(B-B)\le C K^4 b$。Plünnecke 用底集 $-B$、加数集 $B$ 得 $\#(B+B)/b\le(\#(B-B)/b)^2=:D_0\ll K^8$。Green–Ruzsa 定理 1.1 在整数上给一个包含 $B$ 的 proper GAP，秩及体积可取
$$
 d\le C D_0^4\log(2+D_0),\qquad V\le F b,\qquad
 \log F\le C D_0^4\log^2(2+D_0).
$$
BSG 提取的是 $B$。遗传性能让人对剩下的例外重做，但剩余的 $m$ 更小，(4) 更松。近期的凸数列覆盖也有量化损失。Karalis–Cleveland 附录 B 引理 15 取 $w=\log(2D_0)$、$u=w\log(2+w)$，用 $\exp(O(u))$ 个秩 $O(u)$、大小至多 $e^{O(u)}b$ 的对称凸数列平移覆盖 $B$。这些参数也随 $K$ 增长。[Reiher–Schoen][bsg] · [Green–Ruzsa，定理 1.1][freiman] · [Karalis–Cleveland，引理 9、15][kc]

**[草稿]** 将 (2) 用于上面的容器（$b=1$ 可单独处理），得到真正的自举候选式
$$
 m\le 2\sqrt K\,(C L^3)^{2d}F^{\,2d-1},\qquad K=T/m. \tag{5}
$$
若另有 $K=O(1)$，(5) 确实只容许 $m$ 为对数幂；(1) 却无法在 $m$ 变小后保持这个前提。用上述显式版本，$\log m$ 的上界为 $O(K^{64}\log^3(2K)+K^{32}\log(2K)\log L+\log(2K))$。代入 $K=X^{\delta+\eta}$，右端远大于 $\log X$。即使在顶端，(1) 的 $X^\eta$ 也不能换成常数。对 $m\ge X^a$（$a>0$ 固定），反向读 (5) 只会强迫 $K_{\rm act}\ge(\log X)^{1/64-o(1)}$；这类端点对数改进不改变幂指数。若使用 Wang 的四阶界，以 $T=X^tL_*^{C+22}$ 代入，问题相同。

**[草稿]** 即便假想给 $B$ 一个体积 $\le K^v b$ 的容器，且在其上无条件损失地界为 $C V^{1-c}$（$c,v$ 均固定），消元也只给 $m\ll K^u$、$u=1/2+v(1-c)/c$，从而 $m\ll T^{u/(1+u)}$。再用同一个 (1)，分母仍是原来的 $T$，不会自动把新指数写回能量定理。现实的式 (5) 连这个假想的一步幂节省都没有。

**[已知定理+出处]** 已有很接近指挥设想的正面先例。Karalis–Cleveland 用引理 8 在多阶卷积之间找一次小增长，提取小倍增集，找一条含众多例外的数列，再用定理 3 得到 $E(X)\ll\sqrt X e^{-c\sqrt{\log X}}$。Aquila 12 月 6 日 v2 命题 3 对 $a+qj\in[X/2,X]$、$j\in D\subset[-H,H]$、$qH\le X/1000$（缺少第一素数在 $[X/10,X/6]$ 的表示）给 $|D|^4\ll L^{12}\sqrt H E_2(D)$，若 $2q\sqrt H\le\lfloor\sqrt X/(\log X)^4\rfloor$ 则用 $L^5$。配合 Konyagin 的包含定理，其全局界为 $\sqrt X\exp(-(\log X)^\gamma)$，每个固定 $\gamma<1/4$。这两篇都在根号尺度取得次幂因子，不能据此把 Droll 的 $t$ 乘以 $1/2$。[Karalis–Cleveland，定理 2、命题 12][kc] · [Aquila，定理 1、命题 3、§5][aquila]

## 4　路线的上限与删除检验

**[已证伪]** 「任意满足 (1) 的小集都有大比例的小倍增子集」有直接的反例。取 $s$ 为奇素数，$u_i=2si+(i^2\bmod s)$，$0\le i<s$，平移并乘 2 使这些数成为同一档中的偶数，取 $s\asymp X^{t/2}$。等和先给 $i+j=i'+j'$（两个低位之和小于 $2s$），再模 $s$ 给平方和相等，因此无序指标对相同。任意 $b$ 点子集均有 $E_2=2b^2-b$、$\#(B+B)=b(b+1)/2$。另一方面，全体只占宽 $O(X^t)$ 的区间，每个固定 $k$、每个子集都有 $\#(kB)\ll_k X^t$，Cauchy–Schwarz 给 $M_k(B)\le\#(kB)$，故满足 (1)。这在 $t/2$ 边界就允许一个 Sidon 集。它反驳的是从 Droll 单项输入提取结构的蕴含。

**[草稿] 加入全部数列估计后，固定幂节省仍有反模型。** 以下检验全局遗传能量与数列上的局部遗传能量联合起来能推出什么。对任意 $\delta>0$、任意给定 $0<t<1/4$，在任意大的某些 $X$ 能造一个偶数集 $S\subset[X,2X]$，其大小 $\gg X^{t-\delta}$，同时满足下列两组不等式：

- 每个非空 $B\subset S$ 都有 $M_k(B)\le X^t L^{k}$，大 $X$ 时对所有 $k\ge1$ 成立。这已强于 (1) 及 Wang 所用的全局能量门槛。
- 每个档内 $h$ 项等差数列以及其上的每个非空 $B\subset S$ 都有 $M_k(B)\le \sqrt h\,L(C L^2)^k$。因而相应的数列计数界、(2)、(3) 也相容。这里 $S$ 是模拟的**目标集**，没有假设任何元素是真正的素数和例外。

具体构造如下。选固定整数 $r$ 使 $1/r<\min(t,\delta)$。令 $s$ 取越来越大的素数，$X=s^r,\ d=\lfloor s^t\rfloor$。取 $r$ 位的 $s$ 进制数，每位在 $[0,d-1]$ 内。保留较多的一个奇偶类，加一个适当奇偶性的平移，使整个集合位于 $[X,2X]\cap2\mathbb Z$（宽度 $O(Xs^{t-1})=o(X)$）。独立地以概率 $1/s$ 保留其中每个数。均值 $\asymp_r d^r/s$ 趋于无穷，所得 $S$ 以趋于一的概率有 $\gg_r X^{t-1/r}$ 个元素。位数给 $\#(kB)\le(kd)^r\le X^t k^r$。因 $r$ 固定，大 $X$ 时 $k^r\le L^k$ 对所有 $k$ 成立。

为检验局部界，将数列写作 $a+qj$，$0\le j<h$，$q>0$。当 $h<s$ 时，其入选均值至多 1，取阈值 $10L$ 的二项分布尾界对 $O(X^3)$ 条数列取并，得同时 $\#B\le10L$ 的概率趋于一。因此 $M_k(B)\le(\#B)^k$ 已足够。对 $s\le h\le X+1$，先看 $k\le L$。以一个固定的 $k$ 重指标和为原点，任一相对指标和 $w$ 满足 $|w|<kh$；$qw$ 有 $r$ 位带符号表示，每位绝对值 $\le k(d-1)<s$。因 $s$ 为素数，$v=v_s(q)$ 以下的数字由逐次模 $s$ 必为零。紧接的 $u=\lceil\log_s(2kh+1)\rceil\le r+2$ 位决定 $(q/s^v)w\bmod s^u$，进而唯一决定 $w$。位数不足时补零。于是
$$
 \#(kB)\le(2kd+1)^u
 \le (3k)^{r+2}\,[s(2kh+1)]^t
 \ll_r L^{r+3}h^{2t}\le\sqrt h.
$$
最后一步用 $2t<1/2$、$h\ge X^{1/r}$。对于 $k>L$，数列上总有 $\#(kB)\le kh$，这也小于局部界的右端。各处再用 $M_k(B)\le\#(kB)$ 即可。即使检查数列命题 12(b) 的较强计数，在其对数门槛以上，$h<s$ 时的 $10L$ 小于 $\sqrt h\exp(-c\sqrt{\log h})$；而 $h\ge s$ 时上面的 $L^{r+3}h^{2t}$ 比该界小一个固定幂。这个构造把 Aquila §5 对数列能量的数字模型改为固定多位、随机抽稀，并加入了 Droll 的全局门槛。[Aquila，§5 末的数字构造][aquila] · [Karalis–Cleveland，引理 8][kc]

**[草稿] 上限的含义。** 对固定次数 $\ge2$ 的固定多项式，还可在 $\asymp X$ 个适当奇偶性的平移中等概率取一个。碰到它在此档的任何一个值的概率 $\ll_\Phi X^{t+1/\deg\Phi-1}$，由对原数字集合所有点取并得到。沿足够分离的尺度取并集，每个二倍区间至多碰到一块，对每个固定多项式这个概率可求和。Borel–Cantelli 及可数交给出一个同时对每个固定多项式最终避开的选择（每块再选满足上述高概率条件的抽稀）。这也覆盖 §2 度量结论里形如 $2m^d$ 的目标。对 Brüdern–Perelli 的每个固定 $\gamma>1$，其序列在 $[X,2X]$ 内的相邻间距为 $X^{1-o(1)}$（对 $\exp((\log n)^\gamma)$ 用中值定理），超过数字盒宽 $O(X^{1-(1-t)/r})$，所以一块至多碰到一个值。故这些薄集的已知计数与该构造也相容。对每一项声称的固定幂节省 $\sigma>0$，选 $\delta<\sigma$ 即可检验。结论限于这些**数值不等式**；使用真实素数的其他算术性质仍可能改进指数。即使以后另证 $E(X)\ll_\varepsilon X^\varepsilon$，各倍区间只放一个点也能使全局计数无限。当前这条链连 $X^\varepsilon$ 都达不到。Wang 的增长阶数也未排掉对数大小的集：$m\le L^A$ 且 $k$ 在其窗口时，$k\log m=o(\log X)$，平凡对角已满足其下界。[Wang，定理 1.2][wang]

**[已知定理+出处] 稀释一个给定的总数。** Droll §10 对每个整数 $N\ge17$ 给出一个 $w_N$，支撑在 $[1,N-1]$，$0\le w_N\le2\Lambda_1$，$\Lambda_1(n)=1_{\mathbb P}(n)\log n$。若 $u+v=N$ 则 $w_N(u)w_N(v)=0$。它在 $[1,P]$ 与 $\Lambda_1$ 完全相同，$P$ 是不超过 $\lfloor(N-1)/2\rfloor$ 且包含至多三个反射素数对 $p<N-p$ 的较小端 $p$ 的最大截点。所有 $0\le y\le N$ 的普通前缀差绝对值 $\le7\log N$，且
$$
 \left|\sum_{n\le y}(w_N-\Lambda_1)(n)c(n)\right|\le 26\sqrt{y+1}\log N
$$
同时对所有模 $1\le q\le N^2$ 的 Dirichlet 特征，以及 $c(n)=e(jn/N^3)$、整数 $0\le j\le N^3$ 成立。两类检验分别成立。量词为 $\forall N\ \exists w_N$，并未构造一个固定权在无穷多处失败。[Droll，§10][droll] · [稀释的 Lean 声明][barrier]

**[草稿]** BSG、Freiman 只读取输入集合，对权的来源没有鉴别力。单个植入的洞满足 (1) 及各类计数上界。一切只凭上述线性误差而要对所有合格权给出共同无例外起点的论证，都被 $w_N$ 反驳。把整篇 Droll 证明或真素数在数列上的定理换成 $w_N$，则缺少权的筛比较、Heath–Brown 展开及其双线性估计。这个单目标权没有给一个全局例外计数的下界，第 4 节的目标集模型也没有实现为某个单一素数权的零集。这两个量词区别直接影响“有限”的判断。[Droll，§§5–10][droll]

**[草稿] 随机删除分两种。** 若独立保留每个真素数的概率为 $\rho\in(0,1)$，记 $d_N=1_{\mathbb P}(N/2)$。固定偶数的不同无序反射对互不相交，故删除后无表示的概率恰为
$$
 (1-\rho)^{d_N}(1-\rho^2)^{(r_0(N)-d_N)/2}.
$$
真例外必定保留为空洞。对原来 $r_0(N)\gg N/\log^2N$ 的数，此概率可求和，因此几乎必然只产生有限个这种来源的新洞，Droll 定理 1.3 遂给抽稀集 $O_{\omega,\eta}(X^{83/641+\eta})$ 的例外上界。用 Wang 的少表示集还可在充分大档中继承其遗传界。若改为对每个目标的每一对强制删去至少一端，端点有依赖，上述乘积就失效。若独立对象本来是筛过小素数后的随机整数，工程的 M1 模型以指数小的失败概率和 Borel–Cantelli 得几乎必然有限。区别来自反射对有多少次独立机会，有限性没有通过加法能量传回真素数。[Droll，定理 1.3][droll] · [工程 M1 的概率空间及证明](../proofs/M1-random-model.md)

**[草稿] 章程的其余障碍。** 短区间和数列在许多总数间取得平均，移到单个 $N$ 时没有第三个 Fourier 因子赢回 $L^2$ 的一个对数。只验 I 型分布的奇偶筛类权，同样没有被 BSG 排除；真实 $w=\Lambda_1$ 与稀释权的关键差别在二元卷积或可导出它的乘法恒等式。把和换成差，大批目标仍能平均，给指定差如 2 的点态素数对仍无下界。此处“压缩”有明确定量含义 $E_2/m^3$ 和容器体积，程序的描述长度及概率直觉均未用作素数输入。[障碍 B1–B6](01-landscape.md) · [Wang 对有界素数差的结论及其解析证明状态][wang]

## 5　单个例外必须同时满足什么

下列条件适用于同一个充分大的偶数 $N$。它们列尽上述输入带来的主要逐点限制。若 $\mathcal E$ 无限，它们会同时出现在无穷多个 $N$，这项假设本身没有给任何一档的 $m$ 提供正幂下界。

1. **[已知定理+出处] 零表示与覆盖。** $r_0(N)=0$，特别是 $N/2$ 必为合数。精确说法是每个素数 $p\le N-2$ 的 $N-p$ 为合数；若 $N-1$ 是素数，它的补数为 1。每个合数补数都被一个 $\ell\le\sqrt{N-p}$ 的素因子覆盖，即 $p\equiv N\bmod\ell$。$\ell\mid N$ 时该列只可能含素数 $p=\ell$。在互素剩余类中，实的非负素数权与其反射支撑不交，故在任一中段权下 P2 的奇、偶特征能量精确相等。用完整 $\Lambda$ 的卷积只剩含高次素数幂的表示，总权为 $O(\sqrt N\log^2 N)$。已发表的逐数计算给 $N>4\cdot10^{18}$。[P2 恒等式](../proofs/P2-energy-parity.md) · [Droll，引理 3.1][droll] · [Oliveira e Silva–Herzog–Pardi][finite]
2. **[已知定理+出处] 补数的符号。** $\sum_{p<N}\mu(N-p)=o(\pi(N))$ 对每个大偶数成立。Estermann 的平方自由计数同时给 $Q_N=\sum_{p<N}\mu^2(N-p)=(c_N+o(1))\pi(N)$，其中 $c_N=\prod_{\ell\nmid N}(1-1/(\ell(\ell-1)))$ 一致有正下界。故具有 $\mu=+1,-1$ 的补数各有 $(c_N/2+o(1))\pi(N)$ 个，余下 $p$ 的补数非平方自由。**[草稿]** 在例外处，前一类除去可能的 1，至少有两个不同素因子，后一类至少有三个不同素因子。$\mu=0$ 的一类也完全容许合数。类似的全整数反射相关 $\sum_{n<N}f(n)f(N-n)\ll_\eta N/(\log N)^{1-\eta}$（$f=\mu,\lambda$，正整数 $n$）也必须成立。K3 定理 1.6 给两个素数补数和 $\sum_{p<N}f(N-p)$ 同一个量化界 $O_\eta(\pi(N)/(\log N)^{1/2-\eta})$，$f=\mu,\lambda$。[混合相关声明][mu] · [Estermann 公式，见 Dudek 式 (1)–(2)][sqfree] · [逐点 CK 与适用范围](06-corradi-katai-transfer.md) · [K3，定理 1.6–1.7][k3]
3. **[已知定理+出处] 陈氏表示。** 充分大偶数有 $\gg\mathfrak S(N)N/\log^2N$ 个 $p$ 使 $N-p$ 至多有两个素因子（按重数）。在例外处剔除 1 和至多 $\sqrt N$ 个素数平方后，仍有这一量级的 $N=p+q_1q_2$，$q_1\ne q_2$，全部给 $\mu(N-p)=+1$。12 月 1 日还有 GRH 下 $N\ge4$ 的全范围版本。12 月 5 日 Karalis–Cleveland 的定理 1.4 在统一无零半平面下还给每个**固定** $j\ge114$ 的平方自由补数正下界 $\gg_j\mathfrak S(N)N(\log\log N)^{j-1}/((j-1)!\log^2N)$，$j=1$ 的下界系数仍为零。$\mathfrak S(N)=2C_2\prod_{\ell\mid N,\ell>2}(\ell-1)/(\ell-2)$。[Bordignon–Starichkova，定理 3][chen] · [全范围预印本][chenall] · [K3，定理 1.4][k3]
4. **[已知定理+出处] 附加移位。** Droll 11 月 29 日证明，每个充分大偶数 $N$ 都有 $N=p+p'+2^{a_1}+2^{a_2}+2^{a_3}+2^{a_4}$，$a_i\ge1$，允许重复。所核一手资料支持四项，对题举的**恰好两项** $2^a+2^b$ 未核得只用 GRH 的全体大偶数定理。即使某 $N$ 有两项表示，已知为 Goldbach 的总数是 $N-2^a-2^b$。Aquila 推论 2 还给一个不同的逐点约束。若 $L_N=\log N$、$M\le\sqrt N/(8L_N^4)$、$M/[L_N^5(\log(2M))^2]\to\infty$，则除 $o(\pi(M))$ 个素数 $\ell\le M$ 外，都有 $N-2\ell^2=p_1+p_2$，其中 $N/10\le p_1\le N/6,\ p_2>p_1$。12 月 4 日 Yu 给出带几乎相等素数的多项移位版本。所有这些邻点可以与 $r_0(N)=0$ 同时出现。[Droll，四个正指数][four] · [Aquila，推论 2][aquila] · [Yu，12 月 4 日][yu]
5. **[已知定理+出处] 所在集合。** $N$ 还须属于 §1 的少表示集，在 §2 每个包含它的等差数列和短区间中各占一个名额。同档内由多个例外组成的每个子集都须满足 (1)。单点已占的这一个名额在每项不等式内均被允许。[Droll，定理 1.1–1.3][droll] · [Karalis–Cleveland，定理 3][kc]

**[已知定理+出处]** 逐点符号估计也能加粗糙度条件。令 $P^-(a)$ 表示最小素因子，$P^-(1)=\infty$。Lin 的粗数定理给 $y=\exp((\log N)^\alpha)$、$0<\alpha<1/2$ 固定、$0<\eta<1/2-\alpha$ 时
$$
 \left|\sum_{\substack{p<N\\P^-(N-p)>y}} f(N-p)\right|
 \ll_{\alpha,\eta}\frac{\pi(N)}{\log y}(\log N)^{-(1/2-\alpha)+\eta},\qquad f=\mu,\lambda .
$$
这里 $y=N^{o(1)}$ 仍允许三个及更多粗素数的乘积。Lin 的同文定理还在固定 $y=N^\delta$ 得到跨 $N$ 平均的负偏差。逐点平均与跨目标平均的量词在这个问题中不能互换。另有关于按大小排列的 $\log p_i(N-p)/\log N$ 在 $\ell^1$ 中趋于 $\mathrm{PD}(1)$ 的逐点条件结论。它还明列 Aquila 的四项外部预印本输入，故未将该极限定律计为仅凭题设的约束。[Lin，粗数定理与 Dickman 偏差定理][linrough] · [Lin，因子极限定律及其假设][linpd]

**[草稿] 最接近的一对是陈氏下界与 Möbius 平衡。** 前者在例外处供应一批确定的正号；后者估计的是所有素数补数之和。平方自由的三因子及更多奇数因子可以提供相反符号。即使 $\mathfrak S(N)$ 缓慢增长，$\mathfrak S(N)N/\log^2N=o(\pi(N))$（例如 $\mathfrak S(N)\ll\log\log(3N)$）。陈氏下界本身只要求正号总体中的很小一部分。即使用已量化的符号估计，其误差尺度相对陈氏保证仍大约 $(\log N)^{1/2+\eta}/\mathfrak S(N)$ 倍。而题给 $o(\pi(N))$ 没有在筛出的粗数或两因子层上给符号平衡。连整层陈氏表示都保留，也无法从现有误差推出里面含一个 $\Omega=1$。移位结果还允许移位零处单独失败。没有两条给同一计数的相反上下界。T5 所缺的带模数混合权控制正是区分这些层的一种额外输入。[Huang–Li，定理 1][hl] · [T5 的模数与误差预算](08-mixed-level.md)

## 6　最低千分之一的数值检验

**[数值证据]** 依 E1 的有序 $r(N)$ 和完整 $HL(N)$，在 $6\le N\le10^8$ 的 49,999,998 个偶数中取全局比值最低的 49,999 个。它们全在 $N\le6{,}051{,}632$，中位数只有 147,812。另在闭窗 $[5\cdot10^7,10^8]$ 的 25,000,001 个偶数内独立取 25,000 个。这一窗也有位置偏倚，其中位数为 61,626,202。两份样本都已逐对用整数重新计算能量。[实验、代码入口和口径](../experiments/T6-exceptions/RESULTS.md)

| 窗口 | 观测 $E_2$ | 观测 / 均匀期望 | 观测 / 匹配位置 | 观测 / 匹配位置及模 105 | $N\bmod3=0,1,2$ 的频数 |
|---|---:|---:|---:|---:|---|
| 全范围 | 11,471,011,567,283 | 129.882 | 1.03531 | 1.00019 | 10,017 / 10,334 / 29,648 |
| 高端窗 | 21,706,264,088 | 1.86084 | 1.41215 | 1.00249 | 87 / 6,140 / 18,773 |

**[数值证据]** 均匀列用无放回固定样本数的精确期望。其余两列保留各位置分段的样本数，最后一列能量对照另保留每段的模 105 频数，表中以三个固定种子的能量均值作分母。高端样本模 3 余 2 占 75.092%，余 0 占 0.348%。这些有限样本的能量增加绝大部分可由位置与小模数复现；所有入选数都有素数表示。故观测提供的是相对表示数下尾的结构，不能给真例外补上 (4) 中缺的因子。[独立逐对复算](../experiments/T6-exceptions/verify.py) · [完整余数表](../experiments/T6-exceptions/residues.csv) · [各次能量](../experiments/T6-exceptions/energy.csv)

**[猜想] 投入判断。** 不建议继续以这组黑箱不等式为全局主线。把新算术输入也计入，主观估计下一轮沿此方向得到一项新的、可审查的全局固定幂改进的概率低于 5%。指定低能量族的交界（§2）已有可具体核查的产出，所回答的是范围更窄的问题。

[droll]: https://doi.org/10.5281/zenodo.24664004
[barrier]: https://github.com/2batsloverandomartifactromps-dotcom/goldbach-frontier/blob/b9a1090c996159da138958e0939535a836e49d63/lean/Goldbach/Barrier2.lean
[wang]: https://hexagonmath.org/pdf/2612.00686v1
[endpoint]: https://github.com/wangyafu/goldbach-endpoint-29-225/blob/0072732/b1/GoldbachB1/B1_Endpoint29_225.lean
[kc]: https://zenodo.org/records/24701241/files/Goldbach-exceptions-under-GRH-a-bound-o-sqrtX.pdf
[aquila]: https://hexagonmath.org/pdf/2611.01316v2
[lp]: https://doi.org/10.1112/S0025579300011827
[kpp]: https://doi.org/10.1007/BF01301533
[kppfix]: https://doi.org/10.1007/BF01293671
[linap]: https://github.com/longinuslkr-collab/farey-goldbach-grh/blob/91c38a4dc04eaf0e37ca26095c0fb73401b5454d/paper/main.tex#L98-L115
[linasym]: https://doi.org/10.5281/zenodo.24652286
[linrough]: https://github.com/longinuslkr-collab/farey-goldbach-grh/blob/91c38a4dc04eaf0e37ca26095c0fb73401b5454d/paper/QuantitativeReflectedChowla_RoughPrimeParity.tex#L113-L170
[linpd]: https://github.com/longinuslkr-collab/farey-goldbach-grh/blob/91c38a4dc04eaf0e37ca26095c0fb73401b5454d/paper/GoldbachComplements_PD1_Prime.tex#L72-L92
[grimmelt]: https://arxiv.org/abs/1910.05187
[ch]: https://doi.org/10.1007/s40993-026-00767-6
[salm]: https://arxiv.org/abs/2106.00778
[perelli]: https://ems.press/journals/rmi/articles/5197
[bkw]: https://www.math.purdue.edu/~twooley/publ/2000%20arts2.pdf
[pp]: https://arxiv.org/html/2610.29470v1
[acpp]: https://arxiv.org/html/2611.09386v1
[bp]: https://www.numdam.org/articles/10.5802/aif.1621/
[bsg]: https://arxiv.org/abs/2308.10245
[freiman]: https://arxiv.org/abs/math/0505198
[mu]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusGoldbachComplement.lean#L17614-L17626
[sqfree]: https://arxiv.org/pdf/1410.7459#page=1
[chen]: https://arxiv.org/pdf/2211.08844#page=1
[chenall]: https://hexagonmath.org/pdf/2612.00047v1
[k3]: https://zenodo.org/records/24867496/files/The-number-of-prime-factors-of-N-minus-p.pdf
[four]: https://doi.org/10.5281/zenodo.24658988
[yu]: https://arxiv.org/abs/2612.07562
[finite]: https://doi.org/10.1090/S0025-5718-2013-02787-1
[hl]: https://arxiv.org/abs/2005.03811
