# 41　一般 Fourier 核的 Λ-Smith 判据与不能分解为循环模直和的最小反例

令 $\Lambda=\mathbf Z_p[[T]]$，$x=1-T$，$X_{R,S}=\operatorname{coker}_\Lambda(x^{r_i s_j})$。

**[本工程已证，证明在 proofs/] Smith 形的存在性不能只看两棵无标签的 $p$-进树。** 在 $p=2$ 固定 $S=(0,1,2,5,8)$，行集 $(0,1,3,4,8)$ 有 Smith 形，换成 $(0,1,7,4,8)$ 就没有。只移动的那个点到其余四点的二进距离全部保持。若保留整数标签，则对任意 $R,S$ 有一个有限充要判据，并能由半标准杨表算出每个不变因子。一侧均匀时，它进一步化成每层只查占数的公式。[同树的五阶见证 C5](../proofs/T29-obstruction.md) · [一般判据 A3](../proofs/T29-prefix.md) · [占数判据 B2](../proofs/T29-tree.md)

**[已证伪] “只要有 Smith 形，对角元就只含 $T$ 和 $p$ 幂分圆因子。”** 三阶例子的末因子已有非分圆分支。**[本工程已证，证明在 proofs/]** 无 Smith 形以及不能分解为任意循环模直和，都从四阶开始。这里的最小性按原方阵的阶数 $k$ 计算。[三阶与四阶手算 C1–C3](../proofs/T29-obstruction.md)

## 1　(a)(b) 任意两侧如何求因子

**[本工程已证，证明在 proofs/]** 空输入给零模。其余输入先分别从 $R,S$ 减去各自最小值并去重，设两侧剩 $u,v$ 个点，$l=\min(u,v)$。在两棵同余树上独立排前缀。叶子给代价 0。非根结点归并孩子的各列代价，第 $i$ 项加 $i-1$。根只归并。保留各项的叶名，得到 $r_1,\ldots,r_u$ 和 $s_1,\ldots,s_v$。任一长度 $j$ 的前缀，都把本侧的整数差积 $V$ 的 $v_p$ 取到最小。每个 $j$ 阶非零子式的 $x-1$ 阶同为 $\binom j2$，首系数是 $V(B)V(D)/\prod_{a<j,\ a\ge0}a!$。因此只要该阶 Fitting 理想为主，这两个前缀就**同时选中了一个生成元**。[前缀选择的证明 A1–A3](../proofs/T29-prefix.md)

令 $U_j,V_j$ 分别为两侧长度 $j$ 的前缀。对按升序排列的等长子集 $B=(b_i),D=(d_i)$，在形状 $\lambda_i=b_{j+1-i}-(j-i)$ 上枚举行弱增、列严格增的半标准表 $Q$，每格的字母 $a$ 贡献 $x^{d_a}$。记所有表的权重和为 $H(B,D)$，并令 $P(B,D)=H(B,D)\prod_{a<b}(x^{d_b}-x^{d_a})$。这两个多项式都有按形状交错的递推。

**[本工程已证，证明在 proofs/]** 在第 $m+1$ 步，把前缀各添一个尚未使用的行、列，得到 $B_{ij}=P(U_m\cup\{r_i\},V_m\cup\{s_j\})$。令 $D=P(U_{m+1},V_{m+1})$。逐个计算首一的 $D/\gcd(D,B_{ij})$，并在 $x=1$ 取值。**每步每个值均不被 $p$ 整除，恰等价于有 Smith 形。** 成功时，
$$
 f_{m+1}\sim
 \prod_{\nu=1}^m(x^{s_{m+1}}-x^{s_\nu})
 \frac{H(U_{m+1},V_{m+1})}{H(U_m,V_m)}
 \qquad(0\le m<l).
$$
整个乘积先约分，剩余分母为单位。于是 $X_{R,S}\simeq\Lambda^{k-l}\oplus\bigoplus_{j=1}^l\Lambda/(f_j)$。若失败，第一次失败的前缀长度就是首个非主子式理想的阶数。检查只遍历逐步的带边行列对，实际可用整系数交叉相乘消元执行。此处需要叶的余数标签。先平移后读到模数超过跨度的一层即可恢复叶名。[整除检验 (3) 与表公式 (4)](../proofs/T29-prefix.md)

## 2　(a)(b) 单侧均匀时的纯占数判据

**[本工程已证，证明在 proofs/]** 若一侧 $E$ 在每个深度的全部同余类中占数相差至多 1，称为均匀。若该侧有 $k$ 个互异指标，方阵中可用一个可逆换基将其幂次换成 $0,\ldots,k-1$。去重所得的矩形中仍有下述各阶理想公式。另一侧 $Y$ 的各节点差积生成全部 Fitting 理想。对深度 $h$ 的每个容量 $c$，写 $0,1,\ldots,c-1$，合并排序，记第 $j$ 项为 $a_h(j)$。前节排好的 $Y_j$ 在该类的占数必须落在
$$
 [\min(c,a_h(j)),\,\min(c,a_h(j)+1)].
$$
在这个单侧均匀的范围内，**所有 $j,h$ 和各类通过检查就是充要条件**。此时
$$
 f_j\sim T^{j-1}\prod_{h\ge1}\Phi_{p^h}(1-T)^{a_h(j)} .
$$
这就是题设所期望的同时最优排序确实成立的范围之一。Smith 与 Fitting 判据对转置对称，也可先分别去掉所有差共有的 $p$ 幂再按总伸缩量平移分圆下标。两侧均匀时所有前缀都能选好，$a_h(j)=\lfloor(j-1)/p^h\rfloor$。[树证明与伸缩 B1–B2](../proofs/T29-tree.md)

**[已证伪] “只要一侧均匀就有 Smith 形。”** 取 $p=2,\ E=(0,1,2,3,4),\ Y=(0,2,4,1,9)$。选四点时，模 2 要求同时取 $1,9$，模 8 的最优值却要求分属四类。反过来，任意三阶方阵都能在单位枢轴后再抽出一个整除余块的差因子，因此 B2 的假设对一般两侧也不必要。[层间冲突](../proofs/T29-tree.md) · [三阶边界 C1](../proofs/T29-obstruction.md)

## 3　(c) Fitting 理想保留了哪些信息

**[本工程已证，证明在 proofs/]** 每个 $\operatorname{Fitt}_{k-j}(X)$ 由逐边各选 $j$ 个点所得的表多项式 $P(B,D)$ 生成。取它们在 $\mathbf Z[x]$ 的首一 gcd $G_j$，在各高度一素元上读取相邻 gcd 的阶之差，就得到伪同构类。直接保留前缀消元停下的余块，则保留了闭点的扩张资料。[任意输入的 Fitting、局部模型与余块 A4](../proofs/T29-prefix.md)

**[本工程已证，证明在 proofs/]** 取 $p=3,\ R=S=(0,1,3)$。Smith 因子是
$$
    1,\quad T,\quad T^2\Phi_3(x)(1+x+x^3)
$$
（忽略单位）。最后的三项式在 $x=1$ 取值 3，一次导数是 4，因此给出过闭点的简单分支。它在任何单位根上均不为零。两阶因子全由一个指数差给出，所以三阶是首次出现这种现象的可能阶数。[非分圆因子的手算](../proofs/T29-obstruction.md)

**[本工程已证，证明在 proofs/]** 四阶取 $p=3,\ R=(0,1,3,6),\ S=(0,1,3,4)$。写 $\mathfrak m=(3,T)$，则
$$
 \operatorname{Fitt}_0=(T^6\Phi_3^3\Phi_9),\quad
 \operatorname{Fitt}_1=T^3\Phi_3\,\mathfrak m,\quad
 \operatorname{Fitt}_2=(T),\quad \operatorname{Fitt}_3=\Lambda .
$$
分圆多项式均在 $x=1-T$ 处取值。非主的 $\operatorname{Fitt}_1$ 排除了 Smith 链。要排除无序循环直和，还须用到最低与最高阶理想。除去单位块后若能对角化，后两个对角元抽出公共因子，余下应生成 $\mathfrak m$，其乘积在 $\mathfrak m^2\setminus\mathfrak m^3$。零阶 Fitting 理想却迫使该乘积落在 $\mathfrak m^3$。任意循环商的理想也已由射影维数论证覆盖。[完整排除及最小性 C2–C3](../proofs/T29-obstruction.md)

## 4　(d) 每个有限层的读数，以及和 T26、T27 的关系

**[本工程已证，证明在 proofs/]** 在 $\mathcal O_n=\mathbf Z_p[\zeta_{p^n}]$ 上归一化 $v_n(1-\zeta)=1$。有 Smith 形时直接特殊化约分后的因子。单侧均匀时，即使在 $\Lambda$ 上失败，也可在另一侧的模 $p^n$ 去重树上归并。根的配对权为 1，深度 $h<n$ 的非根权为 $p^h-p^{h-1}$。各次边际代价依序就是有限 Smith 指数，其余补 $\infty$。在 T26 命题 1 的假设下两个公式重合。[D1](../proofs/T29-fibres.md) · [T26 命题 1](../proofs/T26-smith.md)

**[本工程已证，证明在 proofs/]** 两侧任意时也有避免计算 Fourier 子式的全层算法。用整数伴随矩阵 $C$ 表示乘 $\zeta$，拼出块 $B_{ij}=C^{r_i s_j\bmod p^n}$。将其像格加上乘 $(1-\zeta)^b$ 的格，取整数 Hermite 形计算指数 $p^{u_b}$。$u_b-u_{b-1}$ 是至少为 $b$ 的 Smith 指数个数，最后的稳定值给零对角元。有理秩给出可验证的停止条件。这对任一指定行列子集都可单独使用。四阶反例在 $n=1,2,\ge3$ 三种情形的全部指数分别是
$$
       (0,1,\infty,\infty),\qquad (0,1,5,\infty),\qquad (0,1,5,12).
$$
若只特殊化伪同构模型，高层会把最后两项误读成 $4,13$。[整数格公式 (12)–(13)](../proofs/T29-fibres.md) · [反例各层 C4](../proofs/T29-obstruction.md)

**[已知定理+出处]** T27 的普通支撑极值和 Delvaux–Van Barel 定理 10 完全重合。本轮重证了整个阶梯。在 $m=p^r,\ k=cm+s<p^a,\ 0\le s<m,\ h=p^a/(pm)$ 时为 $(p-c+1)h$，其中 $1\le c<p$。Meshulam 定理 1.2 在该段给出的实数下界少 $hs/m$。T27 的指定向量各叶赋值和给定**恰好剩余支撑**的最优界需要系数数据，与固定方块的 Smith 指数所回答的问题不同。就普通阶梯而言结论重合，就每个方块的局部初等因子而言这里提供更多数据。两者都不替代 T27 的逐向量读数。[T27 树](../proofs/T27-tree.md) · [恰重公式](../proofs/T27-weights.md) · [普通阶梯与 Meshulam 折线](../proofs/T27-trials.md) · [Meshulam 定理 1.2 原文](https://arxiv.org/pdf/math/0312407#page=2)

## 5　试运行及文献覆盖

试运行共用 B1–B2，逐步表同时列出原证用到的换基、计数和取等构造。步数是文中声明的比较口径。阶梯比较按两边各自前置引理已建立来计。[三张对照表与完整推导](../proofs/T29-trials.md)

| 目标 | 本文路线 | 原文同一目标 | 比较 |
|---|---:|---:|---|
| Chebotarëv 非零及 $\binom k2$ 赋值 | 5 | 5 | 一样长，本文另得全 Smith 型 |
| Delvaux–Van Barel 定理 10 的上下界 | 7 | 7 | 一样长，低层的均匀选行写成了明确构造 |
| Akhiiarov 等 v2 引理 A.2 | 6 | 5 | 单独从混合特征重证更长，接受共用分解后只需约化、取阶 |

| 核查级别与文献 | 与本题的交集 |
|---|---|
| **读到原文**，Akhiiarov–Koshelev–Kupavskii–Raigorodskii，v2 附录 A.2–A.3 | 任意字母表、任意素数时，式 (23)、(25) 给 Newton 列权及矩阵分解。引理 A.2 的具体 Smith 等式限于特征二、同一连续字母表，$\omega_j=\sum_{r=1}^j2^{v_2(r)}$。该环是 DVR。模 $p$ 约化会把不同分圆因子合并成同一参数的幂，并丢失四阶反例的闭点信息。[v2 引理 A.2、式 (29)–(32)](https://arxiv.org/html/2610.39460v2#A1.Thmtheorem2) |
| **读到原文**，Miller–Stanton，§7 定理 7(a) | 在 $\mathbf Z[a,q]$ 上即有特殊 Smith 形。置 $a=q-1$ 后给 $q^{ij}$ 的 $q$-阶乘对角元，因此两侧连续整数的 $\Lambda$ 式本已由该定理推出，包括所有特征的约化。Akhiiarov 等在证后也注明了其特化。[式 (68)](https://arxiv.org/pdf/1704.03539#page=15) |
| **读到原文**，Meshulam，*Sum Complexes and Uncertainty Numbers*，§4.1 命题 4.1 | $G=(C_p)^k$，$1<k<p$，指数取互异模 $p$ 代表，节点是独立的群生成元。式 (6) 断言行列式等于普通 Vandermonde 乘单位，式 (7) 用 Schur 商在增广点的值判单位。它覆盖本题“闭点判 Schur 商可逆”的论证。群环中 $x_i^p=1$，其独立节点不能直接送为 $\mathbf F_p[[T]]$ 里的自由幂。单变量的全部 Smith 因子及二维环的存在障碍属于另外的结论。[命题 4.1，第 8–9 页](https://arxiv.org/pdf/1212.3421#page=8) |
| **读到原文**，Osgood–Siripuram–Wu，定理 4 | 在有限循环素数幂上，均匀占数恰刻画 universal sampling。B1 使用同一单位条件，B2 要求同一个子集同时达到不同高度一素元的最小次数。[定理 4 与引理 3](https://arxiv.org/pdf/1204.0992#page=7) |
| **读到原文**，Künzer–Weber，§§1.1–1.2 | 命题 1.7 给 Vandermonde 的分式矩阵分解。引理 1.12 在 DVR 上给最优点序的初等因子，涵盖 D1 的普通评价特例。[命题 1.7、引理 1.12](https://pnp.mathematik.uni-stuttgart.de/lexmath/kuenzer/dedekind.pdf#page=8) |
| **读到原文**，Stevenhagen–Lenstra，§2，以及 Evans–Isaacs，定理 5、6 | 前者逐次展开并算出素数阶子式首项。后者证明 Mitchell 的商值公式并用于非零性。Mitchell 1881 原作仅经这些文献复述。[Stevenhagen–Lenstra](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1996d/cheb.pdf#page=5) · [Evans–Isaacs](https://mathweb.ucsd.edu/~revans/Vandermonde.pdf) |
| **读到原文正文转录**，Delvaux–Van Barel，报告 TW470 §3，以及**读到原文**，Meshulam，*An Uncertainty Inequality for Finite Abelian Groups* | TW470 定义 7 允许支撑至多 $k$，定理 10 给精确阶梯。Meshulam 定理 1.2 给相邻因子间的折线。这里分别核的是两篇不同的 Meshulam 论文。[TW470 定义 7、引理 8–9、定理 10](https://www.academia.edu/50129059/Rank_deficient_submatrices_of_Fourier_matrices) · [Meshulam 的折线](https://arxiv.org/pdf/math/0312407) |
| **读到原文讲义**，Sharifi，§2.2 | 定理 2.2.3 的 Weierstrass 预备和定理 2.2.13 的 Iwasawa 结构定理支撑这里的单位、素元与伪同构读法。[讲义 §2.2](https://math.ucla.edu/~sharifi/notes/iwasawa-ch02.html) |

表中援引的已有命题分级为 [已知定理+出处]。表内所列原文限定了本次核查的范围，一般判据与反例的优先权未判定。

## 6　验收与实验

**[本工程已证，证明在 proofs/]** 独立检查 L14 的引理 I、Λ、F，三段主体推导均成立。引理 I 中 $f$ 与分圆曲线有共同分支时长度无穷，F 的形式 DVR 是高度一局部化的完成，实奇异值估计需用解析可逆因子和 $|\varepsilon|^m$。保留 L14 原稿，将条件和逐步核对记于本轮证明。[L14 三引理的逐步核对](../proofs/T29-audit.md)

**独立审稿。** 新论证只用 Fourier 指标和基环。在章程的障碍检查中，这些矩阵结论同样适用于取自素数、孪生素数或 Liouville 假素数模型的支撑，因而没有提供二元筛的奇偶信息或一个 $\log$ 的增益。独立复核者分读前缀和树判据、低阶余块与循环分解、三项试运行及原始文献。A1–A4、B1–B2、C1–C5、D1–D2 均逐项复核，C5 的两种 Smith 结果另由一个独立的 Codex 审稿会话复核。已采纳的修订包括 A4 伪同构的方向、D1 的理想生成元及伸缩后的实际节点、第三项试运行取 $p=2$ 的特化。以上按章程标 [本工程已证，证明在 proofs/] 或 [已证伪]，既有文献结果保留 [已知定理+出处]。审稿是数学核查，未作 Lean 形式化。

**[数值证据]** 在 2,667 个整系数输入上，前缀判据与逐阶穷举的理想判定和已通过部分的因子吻合。927 个有限层输入逐项比较 Smith 指数与范数参照，其中 388 个含零对角元。实验还独立核了整数格算法、特征 $p$ 的连续核、占数可行性与阶梯的选行。[代码、样本范围与结果](../experiments/T29-lambda-module/RESULTS.md)
