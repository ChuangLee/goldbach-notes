# X65　独立审计、前例与复算

2026-12-16　[证过] 数学结论的适用域见各段。[数值] 复算仅验有限输入。先读 CUT、VECTOR、DIMENSION，再核文献与扩展，文献查新按实际覆盖范围记。

## 一　审计

* CUT 的条件化可行。随机分边后，只有误差项把列选择扩到整立方体，故可条件于所有 $Y$ 再对 $(X_i,L_i)$ 做独立对称化。余下的总体行项仍有列掩码，第二次对称化后主项正好乘 $p(1-p)$。中心化 Hoeffding 分解里退化项只有同一无序边的两个方向可能相关，$\sqrt2 B$ 正确。对角项需按顶点标号删去。新证法的常数见 HAUSDORFF (H3) 至 (H5)。
* VECTOR 共同方向在取上确界前保留，收缩的是标量正部或绝对值，之后才把该方向放宽到各列范数。弱星积分只使用可分预对偶和可测的可积范数。型 $s$ 和 $b=\min(q,2)$ 出现在不同位置，分别控制均值偏差和标量 Doob 路径，两处指数一致兼容。$p_E=1$ 的二坐标符号构造确实给固定常数下界，有限维用标量例。未见从型上确界误升到端点的地方。对单一向量割范数，未推出每个 $n$ 的普遍模量下界。HAUSDORFF 的下界测量全部矩形读数。
* DIMENSION 的 $U,V$ 二分例中，同时选全部 $V$ 和各坐标较多的符号可在两边达到上界。展开 $N_V$ 后剩下 $n-1$ 次独立抽样，式 (D2) 的去对角修正为 $-c/(4n)$。弱星 $\ell^\infty$ 例的 $C=1/4$ 与样本 $1-1/n$ 正确。全变差例同一 $t$ 的两种符号平均后得到上界 $1/2$，样本不同 $t$ 的支撑互斥，因此该固定核也成立。全变差的例子用两份概率核之差，单份处处非负且总质量一的核单独求全变差割范数只得常量。

## 二　有限维补强

令 $b=\min(q,2)$，$d\ge1$。当 $2\le p\le\infty$ 时，记 $L=\min(p,\log(2d))$。对于指示矩形范数本身，DIMENSION 的同一 $a$ 满足
$$
 a_{\ell^p_d,q}(n)\asymp a_{S_p^d,q}(n)
       \asymp\min(1,(L/n)^{1-1/b}).
$$
$S_p^d$ 为 $d\times d$ 实矩阵的 Schatten $p$ 范数空间。$1\le p\le2$ 时两者皆有 (D1)，维数因子用 $d$ 而非矩阵元素个数 $d^2$。各比较常数可取绝对常数。

对 $p\ge2$，上界使用 [Huang–Niles-Weed–Tropp–Ward，Fact 4.1，(4.3)](https://tropp.caltech.edu/papers/HNTW21-Matrix-Concentration-preprint.pdf#page=7)。由两点平均的 $L^2\le L^p$，逐项添加符号矩阵给型 2 常数 $\sqrt{p-1}$。当 $p>\max(2,\log(2d))$，在奇异值向量上换成指数 $r=\max(2,\log(2d))$，失真至多 $d^{1/r}\le e$。故总有 $O(\sqrt L)$。对 $q<2$ 按 DIMENSION (D3) 截断，高度 $(n/L)^{1/q}$，若 $L\ge n$ 直接取平凡界。

下界只用对角矩阵。令 $m=\min(d,\lfloor e^p\rfloor)$，$p=\infty$ 时取 $m=d$。取 (D3) 的 $m$ 坐标独立公平符号，统一乘 $m^{-1/p}\ge e^{-1}$。条件于激活标签，任一 $[0,1]$ 值函数 $f$ 都满足
$$
 \|(\mathbb E f\epsilon_j)_{j\le m}\|_p
 \le\|(\mathbb E(f-\mathbb E f)\epsilon_j)_{j\le m}\|_2
 \le \sqrt{\operatorname{Var}(f)}\le1/2.
$$
中间用 Bessel。选一个坐标的正号可取等。故总体最佳割正是 (D3) 的 $m^{-1/p}$ 倍，样本只取经验最佳单个坐标已给同倍的下界。$\log(2m)\asymp L$，相减不会损失原有的涨落。

若 $1\le p\le2$，令 $r=p/2$，则
$$
 \frac{\|A+B\|_p^p+\|A-B\|_p^p}{2}
 \le\operatorname{tr}(A^*A+B^*B)^r
 \le\|A\|_p^p+\|B\|_p^p .
$$
第一步用迹幂凹性，第二步用正半定矩阵迹幂次可加性。直接证明时 $r=1$ 显然，$r<1$ 可把 $\operatorname{tr}P^r$ 写成正常数乘
$\int_0^\infty t^{r-1}\operatorname{tr}(P(P+tI)^{-1})dt$。逆矩阵的凸性由 $\langle x,M^{-1}x\rangle=\sup_y(2\langle x,y\rangle-\langle y,My\rangle)$ 给出。次可加性把 $P+Q$ 拆开后用 $(P+Q+tI)^{-1}\preceq(P+tI)^{-1}$ 及同一 $Q$ 式。迭代得型 $p$ 常数 1，再对奇异值向量用 (D1) 的维数比较。两端下界由对角子空间给出。对 HAUSDORFF 的凸包和实际读数集也有相同维数律，因为其上界只用同一型估计和尾截断，且两个距离都支配割范数之差。

## 三　复算

在本目录执行

    python3 -B replay.py > reproduced.json
    cmp reproduced.json replay.json

* 原例 $n=2$，$U$ 内均匀带号的 $e_1,e_2$，$\ell^\infty_2$ 距离。总体矩形读数为边界坐标 $\pm1/8$ 的正方形。枚举全部有权样本和各自全部矩形，凸包及实际读数的期望距离均为 $1/4$，正负半差下界 $1/8$。程序的 R 只算输入向量组，未求空间上确界。
* 去条件例用两点空间、两个顶点、$K(x,y)=1_{x=y}$。列未扩充时，幽灵行差绝对上确界期望为 1，强行乘独立符号后为 $7/8$。扩充列后两者均为 $3/2$。枚举全部 81 个取值于 $\{0,1,2\}$ 的两点核，62 个未扩充时失配，全部扩充后精确一致。这检验的是交换恒等式。
* 未参与选择的迁移例 $n=3$，标签 $e_1,e_1,e_2$，总体变成半边长 $1/6,1/12$ 的长方形，期望距离均为 $389/1728$。单独用常值核、$n=3$、$n(n-1)$ 归一化时，凸包距离为零，实际读数距离为 $1/6$，去对角的两种口径及凸化确实不可混同。
* 有理数计算不依赖浮点优化。长方形到有限点集的 $\ell^\infty$ 距离用闭小正方形覆盖求出。改变覆盖的候选半径只会在边撞上外框或两条异向边相遇时发生。固定半径下逐个开网格取内部点测试，网格线由闭性覆盖。

## 四　查新与边界

1. [Fekete–Kunszenti-Kovács，arXiv:2203.07581v3，§8，PDF 页 19–21](https://arxiv.org/pdf/2203.07581#page=19) 与 [正式版，§8，PDF 页 24–25](https://link.springer.com/content/pdf/10.1007/s10476-025-00090-9.pdf#page=24)。读预印本定义 8.1、定理 8.2、8.3、注 8.4 和 §8 尾的讨论，正式版核对同名标题、定义及主要定理条件。定义正是弱星可测、可分预对偶、矩形支持函数再取方向上确界。8.2 是 $p>2$ 时防止样本偏低的概率界，8.3 是有限维 $\ell_1^d$、$p>3$ 的样本上偏差界，失败概率显含维数。未见一般 Banach 型或实际读数集的定量双向结论。§9 的第二抽样问题未作迁移。
2. [Bender–Krauthgamer，arXiv:2611.03205v1，§2，PDF 页 6–7](https://arxiv.org/pdf/2611.03205#page=6) 和 [Lemma 2.7，PDF 页 12–13](https://arxiv.org/pdf/2611.03205#page=12)。读引言主定理、(2.1)–(2.4)、引理 2.7 的 (2.15)、(2.16)、逐对交换及收缩，检索 §5 对应的多色段。其对象为非负对称图的 Max-Cut，分布重加权，$H$ 为混合二阶矩。已有扩大到 $|c_v|\le p_v+P_X(v)+P_Y(v)$ 的盒、保持 $P_X+P_Y$ 的配对交换。这是 (H3) 的直接操作前例。这里逐标号保留两套列、按标号排除对角，随后做所有向量方向和每一边的统一匹配，目标包含未凸化的乘积矩形读数集。未核该文 §3 恢复算法、§4 下界及完整 §5。
3. [Artstein–Kadets，J. Convex Anal. 32 (2025)，§3，定理 3.1、3.3，引理 3.2](https://journalofconvexanalysis.com/articles/jca32005/jca32005.pdf#page=3)。读摘要和所列三条陈述。Minkowski 平均的统一凸化与 B-凸性等价，已有用 infratype 向逐项选择取整的估计。这里总体和经验两边各自的取整可看作同类工具。该结论控制单个 Minkowski 和到其凸包的距离，未覆盖本题的共享样本、两侧乘积选择与每个样本量的期望匹配下界。
4. [Borgs 等，Convergent sequences of dense graphs II，定义 2.5、定理 2.8](https://annals.math.princeton.edu/wp-content/uploads/annals-v176-n1-p02-p.pdf#page=9)。检索 Hausdorff 段并读上述定义与定理的 quotient 表述。共用划分的多路商图集合已在 Hausdorff 距离中研究，和这里允许独立行列的矩形读数有交集。未核全文及后续所有商图采样速率，未据此宣称首创。
5. [Finite metric subsets of Banach spaces，定理 1.1.35](https://api.repository.cam.ac.uk/server/api/core/bitstreams/2069a86d-555e-47c0-ad63-13fa724c3893/content#page=37)。核对 Maurey–Pisier 的有限可表示表述，假设为无限维 Banach 空间，可直接用于 VECTOR 的下界。这是二手定理定位。未核原始论文。
6. [Huang 等，Matrix Concentration for Products，Fact 4.1](https://tropp.caltech.edu/papers/HNTW21-Matrix-Concentration-preprint.pdf#page=7)。读 (4.3) 和紧接的常数、出处说明，使用其 $p\ge2$ 方向。文中追溯到 Tomczak-Jaegermann 与 Ball–Carlen–Lieb，未另核首篇出处。
7. 英文搜索还覆盖 graphon quotient sampling、Rademacher type random Minkowski average、unbounded cut norm vector kernel、Schatten type。只读摘要或搜索片段的其他候选不作定理依据。尚未覆盖所有经验随机集、弱收敛度量、最优采样及大偏差论文。
