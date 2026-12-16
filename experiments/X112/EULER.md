# [B] X112 · 哪些欧拉积读数能恢复真实素数的联合行为

[推过，用 GRH] 设 $B(n)\in[0,1],\ n\ge2$。将整数 $n$ 当作一枚可能的形式生成元，权为 $B(n)$，范数相同的乘积计重。二元表可看成取整数值的一套 Beurling 素数。这里研究在**普通整数的加法和剩余类**里观察这张表。

## 1　判据

在 $\Re s>1$ 先定义
$$
 \log Z_B(s,\chi)=\sum_{n\ge2}B(n)\sum_{j\ge1}
       \frac{\chi(n)^j}{j n^{js}},\qquad
 D(s)=\int_2^\infty\frac{dt}{t^s\log t}.
$$
两种观察如下。

* **本原扭曲** A。对全部本原 Dirichlet 特征，含模 1，$\log Z_B(s,\chi)-1_{q=1}D(s)$ 可解析延拓到某个包含 $\Re s\ge1-\eta$ 的半平面，且一致为 $O((q(2+|\Im s|))^C)$，$\eta>0,C$ 固定。$q$ 是导子。这里只要从 1 往左一段。
* **去倍数的损失** H。固定一个 $1/2<\sigma<1$，对素数 $p$ 令
$$
 h_p(\sigma)=\sum_{p\mid n}B(n)\log\frac1{1-n^{-\sigma}},\qquad
 H_\sigma(Y)=\sum_{p\le Y}h_p(\sigma).
$$
要 $H_\sigma(Y)\le Y^{2(1-\sigma)+o(1)}$。无穷大算失败。$h_p$ 在 $\Re s>1$ 是模 1 与模 $p$ 的主特征两份欧拉对数之差。**先取差再到实轴**，这里直接用正项和，不对两个发散积分别赋值。

令 $P$ 为真素数表。对任意固定个数 $r$、固定非零整数斜率 $a_i$、可随尺度变化的整数 $b_i$，令 $L_i(t)=a_it+b_i$，$L_i$ 两两不成比例。在一个整数区间 $I$ 上全部值介于 $cX$ 和 $CX$，其中 $0<c<C$ 固定。取可容许的系统，记
$$
 \nu_p=\#\{t\bmod p:\prod_iL_i(t)=0\bmod p\}<p,\qquad
 \mathfrak S=\prod_p(1-\nu_p/p)(1-1/p)^{-r}.
$$
**若每一张 $B_i$ 满足 A 和 H，则一致有**
$$
 \sum_{t\in I}\left|\prod_i B_i(L_i(t))-\prod_i P(L_i(t))\right|
      =o\!\left(\frac{\mathfrak S X}{\log^r X}\right).                \tag{1}
$$
同一表可重复，各表也可各有参数。误差按整段自然尺度计。可任取子集、任意有界权读出。对于 $t,N-t$，这是逐偶数的中央段哥猜计数转移。对于 $t,t+2$，它转移孪生素数计数。这里真正恢复的是**两张联合表之差**。真素表本身的主项大小仍待其他输入决定。

**指数边界。** 任意放宽 H 的幂指数一点，都有两张无限二元表，A 甚至在每个 $\Re s\ge1/2+\delta$ 上有一致多对数界，而在同一列偶数上两表配对数差达到主项量级。另取参数还能令一张表在预给的整列中心全无表示。后一版本需多些放宽，见 §4。

## 2　为什么只需要摸到一点分布水平

记 $L=\log X$。先把 A 改写成可操作的观察。存在 $\xi>0$，在 $[cX,CX]$ 中任意子区间 $J$，对 $q\le X^\xi$ 的本原特征，
$$
 \left|\sum_{n\in J}(B-P)(n)\chi(n)\right|\ll X^{1-\xi}.             \tag{2}
$$
真素表由 GRH 的扭曲素数定理满足 A，所用版本见 [REVERSE §4](REVERSE.md)。对两份欧拉对数作差，去掉 $j\ge2$ 的绝对收敛项，缩小 $\eta<1/2$，得到 $\sum (B-P)\chi n^{-s}$ 的同样延拓和界。在尺度 1 上把区间两端以宽度 $X^{-d}$ 光滑化，损失 $O(X^{1-d}+1)$。Mellin 移线至 $1-\eta$，用 $m>C+2$ 次分部积分，费用 $\ll X^{1-\eta+md}q^C$。先取 $md<\eta/3$ 再取足够小的 $\xi<d$ 即可。亦可直接从 (2) 出发。

H 给所有固定 $\epsilon>0$ 一个幂次节省
$$
 \sum_{\substack{cX\le n\le CX\\P^-(n)\le X^{1/2-\epsilon}}}B(n)
 \ll X^\sigma H_\sigma(X^{1/2-\epsilon})
 \le X^{1-2\epsilon(1-\sigma)+o(1)}.                                  \tag{3}
$$
把本原特征诱导到任意 $d\le X^\kappa$，损失至多 $O(X^{\sigma+\kappa(2-2\sigma)+o(1)})$，因为只删去与 $d$ 不互素的位置。结合正交性，取 $\kappa$ 充分小，即有固定 $\xi'>0$，使每个单位类的 $B-P$ 质量为 $O(X^{1-\xi'})$。可令 $\kappa<\xi'/2$。这也说明为什么只把所有本原特征校准到极高精度仍会漏掉一种输入。

## 3　从一行到任意固定长度的联合行

先在能用小素数识别的位置删掉假阳性。取 $0<\epsilon<1/10$。把每张表在含 $\le X^{1/2-\epsilon}$ 素因子的整数处清零。(3) 给每张表幂次节省，每个 $L_i$ 单射，故乘积读数损失也是幂次节省。其余合数只有两枚相近平方根的素因子。真素表在这些尺度无需改动。

逐个替换乘积中的表。固定一项，写 $x=L_i(t)$。其他各项仍同时有贡献的地址必然满足所有 $L_j(t)$ 都无小素因子，$j\ne i$。下面给这批地址一枚**不看其他表标签**的权。$r=1$ 时直接取权 1。

对每个 $\ell\nmid\prod_j a_j$，在 $t\bmod\ell$ 中标记
$$
     \ell\nmid L_i(t),\qquad \prod_{j\ne i}L_j(t)=0\bmod\ell .
$$
这在 $x$ 坐标上恰是 $\nu_\ell-1$ 个单位类。仿照 [HAHN §§1–3](HAHN.md)，按 $\ell$ 的对数分带，取每带标记数作为 $R_{M_j}$ 的自变量，$M_j$ 可放大到 $2^{j+1}(2r+2)$。这是充分的格点范围，因为固定 $t$ 处各个 $L_j(t)$ 不超过 $CX$。取 $J$ 大，使所有模数都小于 $X^\lambda$，$2\lambda<1/2,\ 2\lambda<\kappa$。记各带权乘积为 $W_i(t)$，$0\le W_i\le1$。其他项有贡献的地址上 $W_i=1$。

展开后模 $d$ 对应至多 $r^{\omega(d)}$ 个单位类。与 $x\equiv b_i\bmod |a_i|$ 合并仍为单位类，可容许性保证 $\gcd(a_i,b_i)=1$。总数为 $O(X^{\lambda+o(1)})$。由 §2 和 (3)，对清零后的表 $\tilde B_i$，
$$
 \left|\sum_{t\in I} W_i(t)(\tilde B_i-P)(L_i(t))\right|
  \ll X^{1-c_\epsilon},\qquad c_\epsilon>0.                          \tag{4}
$$

正差只可能出现在 $x=uv$ 两素乘积且 $X^{1/2-\epsilon}<u\le v$ 处。固定 $u$，在 $v$ 侧再放 [HAHN](HAHN.md) 的 $W_*$，只对上述未略过的素模计数。因 $v$ 为大素数，权为 1。即使忘掉 $x\bmod|a_i|$ 也给上界，局部用 $t=(uv-b_i)/a_i\bmod\ell$。可在整段 $v\le CX/u$ 用足够大的 $M_j$，但须排除某个仿射式精确为零的至多 $O(r)$ 个点。更直接地，只在 $uv$ 介于 $L_i(I)$ 两端的连续区间展开。此时标记素数整除某个**非零**整数 $a_j(uv-b_i)+a_i b_j=O_{a,C}(X)$，格点范围仍足够。

新增的 $v=0\bmod\ell$ 与原标记互斥，共有 $\nu_\ell$ 个坏类。独立同余模型每带的空带概率有固定正下界，每带出现次数有一致指数矩，格点外尾项按 [HAHN §3](HAHN.md) 处理。于是每个 $u$ 的总权不超过
$$
 C_{r,a,J}\,\frac{X}{u}\prod_{\substack{\ell\le X^{2^{-J}}\\\ell\nmid\prod a_j}}
 (1-\nu_\ell/\ell)+O(X^{2\lambda+o(1)})
 \ll_{r,a,J} \frac{\mathfrak S X}{uL^r}+O(X^{2\lambda+o(1)}).
$$
第二步只需尾部归一局部因子 $\ge 1-O_r(\ell^{-2})$，不要求移动截距的碰撞均匀。可容许系统的 $\mathfrak S$ 也有固定正下界。素数 $u$ 的倒数和 $O(\epsilon)+o(1)$。因 $\tilde B_i\le1$，负差仅在真素数上，(4) 将**带符号的差**变成总绝对差上界 $O_{r,a,J}(\epsilon)\mathfrak S X/L^r+o_\epsilon(\mathfrak S X/L^r)$。逐项作和，让 $\epsilon\downarrow0$ 即得 (1)。

独立复核给出另一条路径。若全部进程本就可用，直接以维数 $r-1$ 的[筛基本引理](https://ford126.web.illinois.edu/sieve2023.pdf)比较两表，在固定小截止 $X^\delta$ 上先算上、下筛之差。合数锚点再用维数 $r$ 的上筛。令 $X\to\infty$、$\epsilon\downarrow0$、$\delta\downarrow0$。Hahn 版还给出可单独指定的一枚观察，见 [ONE](ONE.md)。

## 4　哪些读数真的能把表分开

下面固定 $\sigma$，取 $1/4<\tau<1/2$。所有反例均是整数上的零一表。它们共用一种材料，即真素数和最小素因子 $\gg n^\tau$ 的半素数。因此 $p\mid n$ 且 $B(n)>0$ 蕴含 $n\ll p^{1/\tau}$。正实轴上
$$
 h_p(\sigma)\ll_\sigma \sum_{k\ll p^{1/\tau-1}}(kp)^{-\sigma}
     \ll_{\sigma,\tau}p^{(1-\sigma)/\tau-1},\qquad
 H_\sigma(Y)\ll_{\sigma,\tau}Y^{(1-\sigma)/\tau}.                     \tag{5}
$$

* [REVERSE §4、§6](REVERSE.md) 在全部非主特征及模 1、全部 Mellin 频率给平方根乘对数幂的误差，单位余类也如此。对 $\sum(B-P)\chi n^{-it}$ 沿二倍段用 $n^{-\Re s}$ 分部求和，欧拉对数差在每个 $\Re s\ge1/2+\delta$ 解析且一致为 $\ll_\delta\log^C(2q(2+|t|))$。高幂绝对收敛。构造在 (5) 上还达到相同的幂指数。对任意 $\tau$，两张表在某列真配对丰富的中心相差主项级。抽样的并合界同时包括中央段配对数，逐边期望差非负，中央真双素边已给正比例，分量平方和上界不变。可取真素作参照，三角不等式保证其中一张沿子列违反 (1)。当 $\tau<1/(1+e)$，连预给的四倍稀疏列也能在 $B+B$ 中整列消失。
* 只要求 A 的多项式增长时，[GAP](GAP.md) 对**每个** $\tau$ 都同时做出 $B+P$ 和 $B+B$ 的整列缺口。此时中心后选。[ROUND](ROUND.md) 保留 $B+B$ 全段和 $B+P$ 中央段缺口。对事先任取的 $0<\theta<1/2$，连 $\log Z_B-\log L$ 都可延拓到 $\Re s>\theta/2$，在 $\Re s\ge\theta$ 有多项式界。单张表的代价在导子和高度的增长次数。
* [STRONG](STRONG.md) 给出反向限制。固定正分布水平和真配对的正主项下界后，$\tau\uparrow1/2$ 时可删的比例至多 $O(1/2-\tau)$。前两条的量词因此要分开。固定水平下可以让两表有随参数而变的小常数倍分歧。要整列消失且 $\tau$ 接近半长，需要改变分布水平或解析增长的代价。

令 $\tau\uparrow1/2$，(5) 的指数趋向 $2(1-\sigma)$，给出 §1 的尖锐性。以 $\sigma=3/4$ 为例，$Y^{1/2+o(1)}$ 足以转移所有固定长度的联合行，放宽为 $Y^{1/2+\epsilon}$ 就有反例。真素数自身仅付 $Y^{1/4+o(1)}$。这里说的是一条充分条件中可普遍允许的最大指数。

**只给单位类的代价。** 假设全部互素进程含模一都有平方根乘对数幂的精度。对每个素数 $p$，$[R,2R)$ 中 $p$ 的倍数至多 $O(\min(R/p,p\sqrt R\log^C(2Rp)))$，因为总数减掉 $p-1$ 个单位类就是零类。将 $R$ 在 $p^4$ 前后分开，$h_p(\sigma)\ll p^{3-4\sigma}\log^C(2p)$，所以只保证 $H_\sigma(Y)\le Y^{4(1-\sigma)+o(1)}$。由 [REVERSE §6](REVERSE.md) 让 $\tau\downarrow1/4$，该普遍指数也不能改小。[IMPOSTOR](IMPOSTOR.md) 还量出了只筛到单个截止时至少要保留多少真素数。

## 5　研究上的用法

如果只改进本原特征的竖直解析范围，就把 [ROUND](ROUND.md) 喂回去。若声称有统一低增长，就看 [REVERSE](REVERSE.md)。若还给出主特征在删倍数后的总损失，则用上文判据直接转移，通常无须另估每个频率。等价精度下的可分性取决于允许的表、导子成本、主特征是否纳入和同一张表能否同时通过。表的值限制在 $[0,1]$，按倍数删行时用正项，截距、斜率与族长的权限见 §1。

[Beurling 素数离散化的 Broucke–Vindas 定理 1.2](https://arxiv.org/pdf/2102.08478#page=2) 已有全 Mellin 频率的逼近。[Bellovin §1](https://math.stanford.edu/~conrad/DarmonCM/2011Notes/dirichlet.pdf) 写出普通非本原特征删欧拉因子的关系。[Alsetri–Shao 定理 1.1、1.2](https://arxiv.org/pdf/2405.18576#page=2) 区分真素子集的总密度与固定进程密度，结论涉及几乎所有中心。这里检验二元整数表、所有本原扭曲、同一张无限表的稀疏缺口和可恢复联合行的总损失。查新判断见[图谱](../../x/kg/surveys/X112-grid.json)。
