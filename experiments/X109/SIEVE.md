# X109 · 一个偏差能迫出多少个互异根

[B] [推过，用 GRH 和反射标记条件 R]。与[旧反射多项式](../../notes/25-factor-polynomial.md)取同一种小素因子计数。旧插值删去原点因子后还要补原点重数。这里直接在离开实轴的一批区域计数。所需的两个分析输入及其代价如下。

## 校准与结论

沿 [MARKED](MARKED.md) 记 $I=[1/3,2/3], L=\log N,H=\log L,z=N^\beta$，$1/3<\beta<1/2$。中心素数对参考数为 $G_N=|I|\mathfrak S_N N/L^2$，$g_N$ 为实际有序中心素数对数除以它。定义
$$
 P_N(w)=G_N^{-1}\sum_{p\in NI,\ p\ {\rm prime}} (w/H)^{\omega_z(N-p)},
 \qquad A=1+\log((1-\beta)/\beta).
$$
只观察 $N-p$ 的不超过 z 的素因子，不删原点重数也不读它。

用 [MARKED (R)](MARKED.md) 或直接用其式 (1) 的固定层标定。固定 K 个相隔的小带命中已够，K 与 N、j 无关。令 $\gamma>0$ 为小带并的素数倒数质量占比。完全没有覆盖的小带过多会损失这一步。[Hughes 定理 12、引理 14](https://arxiv.org/pdf/2612.15815#page=5)给固定平移下的方法，[备注 44](https://arxiv.org/pdf/2612.15815#page=44)明确排除随尺度增长的平移。[Lü–Wang–Wu 备注 3](https://arxiv.org/pdf/2610.20242#page=3)提出同阶平移推广。$N-ah$ 的反射与余因子权作为一条独立假设。若取单个固定编号的小带，它的质量占比趋零。

[推过] 在这些条件下，下列两件事等价。

* 每个固定 $j\ge0$ 都有 $j![w^j]P_N\to A$。
* 在可任意远移的个别尺度，上半盘高处的互异根数为次线性。准确地说
$$
 \liminf_{T\to\infty}\frac1T
   \limsup_{\substack{N\to\infty\\2\mid N}}
    \#_{\ne}\{w:P_N(w)=0,\ |w|<T,\ \Im w>\sqrt T\}=0 .              \tag{Z}
$$

先 N 后 T。换回原变量，半径为 $T/H$，离实轴至少 $\sqrt T/H$。任意原点因子对 (Z) 的计数没有贡献。这些根不必是单根。

若 (Z) 对一列固定的 $\beta\uparrow1/2$ 成立，就有 $g_N\to1$。只要某个足够靠近 $1/2$ 的固定 $\beta$ 满足它，即得中心正下界。因为第零层恰由素数与两枚 $>N^\beta$ 的素数之积组成。令其中半素的归一化质量为 $T_\beta$。枚举较小的素数 q，固定它对 $v,N-qv$ 用两线性式上界筛，筛长 $N/q\gg\sqrt N$，局部因子至多常数倍 $\mathfrak S_N$。故对 $2/5\le\beta<1/2$，
$$
 0\le T_\beta\ll\sum_{N^\beta<q\le\sqrt N,\ q\ {\rm prime}}1/q
   =\log(1/(2\beta))+o(1).
$$
按 β 固定取极限，$g_N=A-T_\beta+o(1)$，再让 β 趋近半数即可。二次幂也被这条上界包含。标准无标记奇偶世界在第零层只留下两倍半素主项 $2(A-1)<A$，一定产生高处的根。

## 为什么可以取紧集极限

固定 j 的标定给每个子列极限系数
$$
 |j![w^j]P-A|\ll_{K,\gamma}(1+j)^{K-1}(1-\gamma)^j.
$$
这句还要用 [MARKED §2](MARKED.md) 的漏标上界。只需任何固定的指数缺口，K 再大也不改变类型。这里补从固定 j 到整函数的桥。

对 $j\le H$，$m=N-p$ 至多有 $j+2$ 种素因子。一枚完整素数幂至少为 $U=N^{1/(2(j+2))}$。若有 $q^e\ge U,e\ge2$ 整除 m，按倍数计共 $\ll N U^{-1/2}\log N$ 个地址。这个界从 $q\ge\sqrt U$ 与 $q<\sqrt U$ 分开求和即得，对所有这些 j 合起来归一化后仍趋零。否则取最大素因子 q，写 $m=qv$，$q\nmid v$。对每个 v 筛 $q,N-vq$，长 $N/v\gg U$，上界为
$$
 \ll (j+2)^2 G_N\,v^{-1}
 \prod_{\ell\mid v,\ell>2}\left(1+\frac1{\ell-2}\right).
$$
若 $(N,v)>1$，只可能是 $p\mid N$ 的例外，中央区间内这类 p 只有常数个。对其余 v，若 $q>z$，v 有 j 种小素因子和至多一枚大素因子。否则只有 $j-1$ 种小素因子。允许任意幂后，带局部修正的小素数总倒数权 $\le H+C$，大素数为 $O_\beta(1)$。除以 $H^j$ 后两部分都由 $C_\beta'/j!$ 控制，因为 $j\le H$。$j=0$ 时略去第二部分。对 $j>H$，在 $|w|\le M$ 直接用 $O(L^2)(M/H)^H=o(1)$。故紧集上一致有界，子列可再抽至局部一致收敛。筛法的维数和局部修正可对照 [Tao 的线性筛与 Chen 讨论](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)和 [Ford 的上界筛](https://ford126.web.illinois.edu/sieve2023.pdf#page=18)。

## 从层偏差到一批根

每个极限写成 $P=Ae^w+Q$，其中 Q 的指数型至多 $1-\gamma<1$。若有一个固定层失配，抽出 $Q\ne0$。由 [ROOTS](ROOTS.md) 的两个半径 Carleman 公式与角域对数导数引理，对每个充分大的 T，P 在上半盘 $\Im w>\eta T$ 有 $\ge cT$ 个互异根。对固定 T 逐个取互不相交的内圆，Rouché 传回同一子列，足以否定 (Z)。反向，所有层校准则只有极限 $Ae^w$，对每个固定 T 最终闭盘无根。

若只关心固定角度与计重根，见 [CAP](CAP.md) 的角度断点。该稿第二节的半素质量 B 指**整层**分配，标记条件只约束该层总的命中量。第三节的平滑 Laguerre 反例允许所有幂次校准仍漏掉常数项。它属于抽象系数表。

**判断。** (Z) 还禁止一切固定高层偏差。它比单纯排除 $g_N=0$ 支付更多信息。先用它检验别的禁根机制，停止直接优化圆盘大小。[BUCHSTAB](BUCHSTAB.md) 和 [WINDOW](WINDOW.md) 说明把层换成最小因子档后，无需反射标记假设也有同一过强现象。[有限读数](RESULTS.md) 则允许某些档长期偏离。
