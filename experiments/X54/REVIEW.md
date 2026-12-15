# 独立审稿记录

[推过] 已读 HEIGHT、RESIDUE、CARRY、SWAPS 的正文和程序，THRESHOLD 及 HARMONIC、SQUAREFREE，GAP 及 TRANSFER、TRANSFER-REVIEW。

## HEIGHT

1. §1 和 §3 统一最优常数成立。$\ell>\alpha U$ 时 $Y/\ell=1/\rho^2$，漏平方的区间上 $3\le Y/\ell<3.42$，奇数倍只有 $3\ell$。统一下界中的两个素数段可合计，第二段取 $m$ 为不大于 $Y/\pi$ 的最大奇数即有 $m\pi/Y>3/5$。$\pi f$ 的模 $\pi$ 反演需包含 $g=1$ 的见证，原稿的每个 $g\mid f$ 已包含。Bertrand 对 $\lfloor1/(2\rho^2)\rfloor$ 给出的下端严格大于实切口，成立。
2. §5–6 几乎处处下界成立。Dirichlet 用 $\lceil X/Q\rceil$，小弧有 $q>Q$。每个长 $\le q/2$ 的块间距 $\ge1/(2q)$。按 $d$ 平方展开时对角 $O(DY)$，非对角每个差重数 $O(Y)$。取 $B>2A+2s+6$，Parseval 后对 $Y/L^{s+2}$ 用 Chebyshev 即给例外 $O(XD/L^A)$。大弧中每个素数盒与其余盒不交，乘积无重。乘积在可逆群上的均匀性给一次 Ramanujan 因子。奇异级数尾按 $a=(q,N),b=q/a$ 拆开，乘上 $(ab/Q)^{1/2}$ 后可和。主积分与截断级数已经分离，无需给每个中心的奇异级数作常数上界。§6 子积删行按整数倍计有效。
3. 第 17 行对角替换须保留 $w_1(N,N)\ne0$。若只要求代入实际 $p$ 时不为零，则 $w_1(p,N)=N-p$ 的对角值恒零，真素数项也会被清掉。
4. 上界可推广到每个中心和共用中心组，见 UNIVERSAL。统一构造修正时若使用 RESIDUE 查询式，应把 $D\mu(d)$ 换为 $w_d$，$H$ 中的 $D$ 换成 $\max |w_d|$。因修正保持非平方自由系数为零，原有剩余类表适用。

## RESIDUE 与 CARRY

分母恒等式、有限几何级数、连分数排除和大筛单例界均成立。(3) 检查小分母只给单向排除。原表有直接复原输入的更短方法，CARRY 同局部信息可用一个整数累加，见 RECOVER。SWAPS 的单目标类向量与全剩余类表不能互换。其三换三和二换二保持前者，黄金比例常数只限列明的两类交换。$X=1600,N=2400$ 的首个真三换三手算保持全部 $d\le40$，因左边小素因子 7、11、13 正好分到右边三个乘积。

## X53 的 GAP

以下接 [GAP](../X53/GAP.md)、[TRANSFER-REVIEW](../X53/TRANSFER-REVIEW.md) 与 [THRESHOLD-CHECK](../X53/THRESHOLD-CHECK.md)，原稿已继续压缩成固定常数的不等式。

五分之二界成立。枚举 $m=2,\ldots,7$ 得上界 $0,1,1,2,1,2$。其余 $m$ 用 $m/4+1$。在 $m=5,h=2$ 时交叉为 $\frac35(g(3)+g(5)-2g(2))$，单个限制消去整档。真实表示各有一个单独的 $r>N/2$ 列。其余高低交叉由 TRANSFER 的上下界同样给 $O_M((\log N)^{-1/2})$。

还可改善无条件限制时的误差。记 $E=\{r:m_r=5,h_r=2\}$。若 $3\mid N$ 则 $N-3r$ 无法为 3，故 $E$ 为空。若 $5\mid N$，则 $N-5r=5$ 至多一项。其余情形取 [Ford 定理 2.5](https://ford126.web.illinois.edu/sieve2023.pdf#page=19) 的三式 $n,N-3n,N-5n$，$\Delta=30N^3$。模 2 只有根 0，模 3、5 至多两根，更大素数至多三根，坏素数至少一根，故
$$
 |E|\ll N(\log\log N)^2/(\log N)^3.
$$
去掉真表示列后，若 $E$ 非空，仅一个特征值严格超过 $2/5$。按 TRANSFER-REVIEW (A)(B) 及末节，取 $a=2/5$，$w=\frac35(-2e_2+e_3+e_5)$，$D_{pp}=(p-1)^2/p$，则位移
$$
 (1+O(1/\log N))\frac{|E|w^TDw}{5a N}
 =\left(\frac{147}{125}+O(1/\log N)\right)\frac{|E|}{N}.
$$
该应用使用长度 $N$ 和 $J$ 的限制版。$w$ 的横跨项只含小素数，固定素坐标对偶估计和谱隙与 TRANSFER-REVIEW 相同。

## THRESHOLD

完整复核与一般加性函数的有限截断矩版本见 THRESHOLD-CHECK。
