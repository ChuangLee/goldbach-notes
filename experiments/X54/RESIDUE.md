# 一个分母保留真素补数，查询前只存单端算术级数的矩

[推过 · 待独立复核] 取 $X\ge 16$，$I$ 中的奇素数为 $P$。先固定 $P\subset (X/2,X]$，查询时只取满足 $X/2<N-p\le X$ 对每个 $p\in P$ 成立的偶数 $N$。例如 $P$ 取 $(5X/8,7X/8]$ 的全部素数，$11X/8\le N\le13X/8$，左端等号若碰到 $p=7X/8$ 则删此端点或让 $N>11X/8$。令 $G$ 是第一端在 $P$ 中的有序真表示数。它也是[三元零行数](RESULTS.md)的下界，因真补数自动经过粗数筛。

## 1　先清掉大因子所在的整批合数

令 $U=\lfloor\sqrt X\rfloor$。只对奇数使用下式。
$$
 B(x)=\sum_{d\mid x,\ d\le U}\mu(d),\qquad
 D=\prod_{\substack{\ell\le U\\\ell\ \text{奇素数}}}
        \ell^{\lfloor\log_\ell(X/3)\rfloor},\qquad
 F(N)=D\sum_{p\in P}\frac{B(N-p)}{N-p}.
$$
记 $\operatorname{den}$ 为既约正分母，包括 $\operatorname{den}(0)=1$。有精确等式
$$
          \operatorname{den} F(N)=\prod_{\substack{p\in P\\N-p\ \text{素数}}}(N-p).           \tag{1}
$$
若合数 $x=N-p$ 有素因子 $b>U$，则 $x=ab$ 且 $1<a\le U$。这时 $B(x)=\sum_{d\mid a}\mu(d)=0$。若 $x$ 是小素数的真幂，同样有 $B(x)=0$。其余合数的每个素幂块都不超过 $X/3$，于是 $x\mid D$。真素数 $x>X/2$ 的 $B(x)=1$，且 $x\nmid D$，不同的 $x$ 无法在约分时互相消掉。最后一项成立的原因是乘上各素分母的乘积后，模其中任何一枚只有一项非零。

由素数定理，
$$
 \log D=(1+1/\sqrt3+o(1))\sqrt X.
$$
一次和二次贡献分别为 $\vartheta(\sqrt X)+O(1)$ 和 $\vartheta(\sqrt{X/3})+O(1)$，三次以上 $O(X^{1/3}\log X)$。不使用 $B$ 而让每个奇合数直接整除统一分母时，所有 $\ell\in(X/6,X/3]$ 的 $3\ell$ 都在窗中，清分母的对数至少为线性量级。截断本身是已有的 sharp Möbius divisor sum。[Aquila 的摘要](https://hexagonmath.org/pdf/2611.01098v1#page=1)研究固定 radical 的反射行绝对矩，阈值取离开平方根的范围。这里用平方根处有符号的逐项整除性。

## 2　统一的非反射输入及可拒绝的小分母

取
$$
 H=2D(2+\operatorname{bitlength}U),\qquad Q=2^m.
$$
计所有 $p\equiv N\bmod d$ 至多 $X/d+1$ 个，有 $|F|\le (2D/X)\sum_{d\le U}(X/d+1)\le H$。对每个奇平方自由 $d\le U$ 的所有类，预存
$$
 S_{d,r,j}=\sum_{p\in P,\ p\equiv r\bmod d}p^{-j}\pmod Q,\qquad 1\le j\le m.
$$
这一张表的生成过程不读 $N$。因 $N$ 偶、$p$ 奇，有限几何级数给出
$$
 R_N=-D\sum_{j=0}^{m-1} N^j\sum_{\substack{d\le U\\d\ \text{奇}}}
 \mu(d)S_{d,N\bmod d,j+1}\equiv F(N)\pmod Q.                    \tag{2}
$$
若 $G\le g$ 且 $F=A/B_0$ 已约分，$B_0\le X^g$，$|A|\le H B_0$。由 $B_0R_N=A+bQ$，得到
$$
 \min_{1\le b'\le X^g,\ a'\in\mathbb Z}
           |R_N/Q-a'/b'|\le H/Q.                                      \tag{3}
$$
因此用连续分数求最近分数，若严格超过阈值便有 $G\ge g+1$。$g=0$ 只需检查居中剩余的绝对值是否大于 $H$。$Q>2H X^{2g}$ 时阈值内至多一个既约分数。这个唯一性来自两个不同有理数至少相距 $X^{-2g}$。即便小分数存在，也只将本次下界停在上一档。模有理重建的经典界见 [FLINT 引理 1](https://flintlib.org/doc/algorithms/number-theory/rational-reconstruction.html#uniqueness)。

[数值] [residue.py](residue.py) 把建表、查询、核验分开。对每批 $X$ 建一次表，核验时才逐项算 $x=N-p$、约分并查 $x$ 的素性。[原值](residue.json)中 $X=512,N=766$ 的下界停在 3，实有 3。$X=2048,N=3072$ 时下界 5，实有 24。造对手时删除全部 24 个真地址，再从头建表，所得分母为 1，下界 0。迁移到 $X=8192$，同一张表、37 个模数、1402 个非空剩余类、526 位模，五个目标均给下界 13，真值分别为 72、31、60、72、76。第一端实际只有 231 枚素数。直接存真素数列并遍历会更省。这里压低的是统一清分母的高度，AP 表仍保留大量原地址信息。

## 3　不查补数就能预先排出二元基线的全体可错地址

[推过] 固定整列 $P$，本节不对 $N-p$ 预筛。设 $M=|P|\gg X/\log X$。对每个 $\ell\le\sqrt X$ 素数，令 $U_\ell$ 为在 $P$ 中恰有一人的模 $\ell$ 剩余类数。把位于这类中的地址记在 $E$。同时有
$$
 \sum_{\ell\le\sqrt X} U_\ell/\ell\ll X/M,\qquad
 |E|\ll X^{3/2}/M.
$$
沿用[主文第 4 节](RESULTS.md)的不交弧估计，$\sum_{\ell\le\sqrt X}\sum_{a=1}^{\ell-1}|S(a/\ell)|^2\ll XM$。对单个模数用正交，得到 $\ell\sum_r(c_{\ell,r}-M/\ell)^2$。单例的贡献至少 $M^2/(4\ell)$，其中 $M/\ell\ge2$ 对充分大 $X$ 成立。相加即得两式。

每个合数行若通过二元零度检查，取其最小素因子 $\ell\le\sqrt X$ 就有 $p\in E$。所有中心合计，可能误收的 $(N,p)$ 至多 $\sum_\ell U_\ell(X/\ell+1)\ll X^2/M$。对完整 $P$ 可在查询前就去掉这批地址。但检查二元度时仍须用原来的完整邻居集。该界给出误收的所在位置和总量，未强迫有任何零行。

[灵感] 下一步要排除的是 (2) 的居中小整数，或 (3) 的小分母。优先看不同剩余类、不同精度中这些小值怎样同时提升。只检查绝对值或取更多 $j$ 的矩不能自动给所需的不等式。项目的 MF 模型固定了真素数位置后给补数行重赋权，缺失一张能按 (2) 复现该重赋权的共同 AP 表，记 blind。
