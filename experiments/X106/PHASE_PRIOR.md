# X106 · 绕行可用一个相位消掉，真边还能在平坦频谱下排成整行

[B] [推过，用 GRH] 同支撑对照和辅助模数。[灵感] 换估计对象。独立于主稿提出。记号接 X102 的 LIFTS 和 DILATE。下文用正向坐标 $x=[pb]_N$，目标函数应取 $H(x)=f(N-x)$。模 N 单位群用 $[1,N)$ 代表，$p\in{\cal P}_P,\ N^\delta\le P\le N^{.35}$，$\delta\in(0,1/3)$ 固定，$L=\log N$。

$$
 A_{z,P}H(b)=\sum_p(\log p)\frac{z(pb)}{z([pb]_N)}H([pb]_N),
 \qquad R_PH(b)=\sum_{p:\,pb<N}(\log p)H(pb).
$$

**判断。** 把保持真边的全群延拓做成解析可用的相位，只需一枚多项式导子的 Dirichlet 特征。即使所有可负担导子和高度上的输入谱、乘子谱都受平方根界控制，真边仍能排成坏行。下一步宜看同一 b 下不同 p 的相对符号，尤其能与 $H(x)=f(N-x)$ 的反射端因子分解相互制约的量。

## 1　先让同一批原件给出相反决定

每档取 $B=N/P$，在 $[.36B,.45B]$ 中选出全部不整除 N 的素数 b，按大小相邻两两配对，丢下末尾单枚。对该档所有 p 和保留的 b，令 $H(pb)$ 取 $\pm1$，每对 b 取相反号，其他位置为零。$pb\in NI$ 且 $b>p$，唯一分解保证跨档兼容。两表逐点绝对值相同，和均为零，支撑量 $\asymp N/L$。

* **共号表。** 每对 b 独立抽一枚公平符号，此档全部 p 共用。对每个保留的 b，整档所有边都是真边，任意 z 上 $|A_{z,P}H(b)|\asymp P$。每档有 $\asymp B/L$ 个这样的 b，故 DILATE (D) 形式的跨档异常量 $\frac1N\sum_P P\,\#\{b:|A_{z,P}H(b)|>\epsilon P\}$ 对小固定 $\epsilon$ 有正下界。
* **分号表。** 每一对 b 的每个 p 各自独立抽符号。任给预先规定的多项式规模相位族，存在一张表使所有相位、行、档同时满足 $|A_{z,P}H(b)|\ll\sqrt P\,L^2$。固定一行时各 $[pb]_N$ 互异，每枚独立符号最多占两格，系数平方和 $\ll P L$。对实虚部分用 Hoeffding，再并界即可。连续族 $z(n)=\chi(n)n^{it}$ 在相关整数上取单位值时也可覆盖 $|t|\le N^A$，对 t 取网距 $N^{-3}$，整行导数 $O(PL)$。

**两表还可同时有相同量级的强谱上界。** 固定任意 A，存在上述两表各一份，使
$$
 \sup_{\substack{r\le N^A,\ \chi\bmod r\\ |t|\le N^A}}
       \left|\sum_{x\in U} H(x)\chi(x)x^{it}\right|
                      \ll_{A,\delta}\sqrt N\, L^5 .
$$
这里的 $x^{it}$ 施在正向坐标 x。分号表直接用上面的并界。共号表逐档分成 p 和与 b 和的乘积。b 和由相邻对独立符号，统一 $\ll\sqrt B\,L$。非主特征的 p 和由 [Lagarias–Soundararajan 引理 5.3](https://arxiv.org/pdf/1102.4911#page=21) 和分部求和得 $\ll_A\sqrt P\,L^2$。主特征另有 $O(P/(1+|t|))$，而主特征的 b 和还可按相邻差分界为 $O(|t|+L)$，因各对区间不相交。删掉导子以外整除 r 或 N 的素数每档只花 $O_A(L)$。故主项乘积至多 $O(PL)$，足以求和。所有随机界可取多项式小的失败率。两表在实际整数行上赋权，所检验的是普遍谱上界，尚未赋予反射端指定的因子形状。

**二阶读数为何难见。** 若对完全乘性 Steinhaus 相位求平均，真边频率全为零，绕行中的 $p/[pb]_N$ 已约分且各异。于是
$$
 {\mathbb E}_z\|A_{z,P}H\|_2^2=
 \|H\|_2^2\sum_p(\log p)^2+
 \sum_b\left(|R_PH(b)|^2-\sum_{p:\,pb<N}(\log p)^2|H(pb)|^2\right).
$$
这里是计数范数。两表共同的首项 $\asymp NP$，括号总和至多 $O(NP/L)$，共号表取到这一阶。只知首项的相对 $o(1)$ 允许整行坏点存活。

## 2　把绕行压低的成本

取定 H，允许 Hilbert 向量，$\|H\|_\infty\ll L$。先让 z 在各素数上独立均匀取单位圆相位。给定 b,P，从绕行部分提掉公共 $z(b)$，余下每条权相位为 $z(p)\overline{z(y_p)}$，$y_p=[pb]_N$。因 $pb>N$，必有 $p\nmid y_p$。以每条绕行的 p 作顶点，向所有同图中整除 $y_p$ 的 q 画箭头。出度至多 $D=\lfloor\log N/\log P\rfloor$，每个导出子图有无向度至多 $2D$ 的点，故能分成 $2D+1$ 色。固定一色并给定色外全部相位，分母全定，分子各自独立。各色可分别用线性独立相位矩，再用三角不等式和 Cauchy。固定整数 $d\ge1$ 有
$$
 \|A_{z,P}H(b)-R_PH(b)\|_{L^{2d}(z)}\ll_{\delta,d}\sqrt P\,L^2.
$$
Hilbert 情形可直接展开范数偶矩，对内积取范数积。标量的独立覆盖大偏差见 [Janson 定理 2.1](https://api.newton.ac.uk/website/v0/events/preprints/NI02024#page=3)。对复合斜率，先合并重复的有理频率，再看 [Pisier 定理 6.5](https://arxiv.org/pdf/1607.01053#page=20) 的精确判据。离散群 $\mathbb Q_{>0}^{\times}$ 中每个子集含固定比例的拟独立子集，等价于对全部标量系数有统一亚高斯界。这里拟独立指没有指数在 $\{-1,0,1\}$ 中的非平凡乘积关系。

**一枚可接 GRH 的辅助特征。** 取 $d>4/\delta$，选素数 $q\asymp (2N^2)^d$ 且 $q>(N^2)^d$。对全体 $\chi\bmod q$ 平均，令 $z(p)=\chi(p)$，在素数 q 处另置 1。展开上式的 $2d$ 矩后，每侧的整数积小于 q，故同余等于相等，得到完全相同的矩。这个转移见 [Dong–Wang–Zhang–Zhao (2.2)](https://arxiv.org/pdf/2612.12677#page=4)。Markov 与并界使几乎所有这样的单枚非主 $\chi$ 同时在全部 b、P 有 $|A_{z,P}H(b)-R_PH(b)|\le P^{3/4}$。对每个 $\xi\bmod N$，$\xi\chi$ 都是非主，GRH 给
$$
 \max_\xi \left|\sum_p(\log p)\xi(p)\chi(p)\right|
                       \ll_\delta\sqrt P\,L^2 .
$$
因此**典型**辅助相位下的全群异常数条件与真边条件等价，阈值容许取任意固定 $\epsilon>0$。单说存在相位时，真边整档的目标行仍保留，混有绕行的行可能发生抵消。

## 3　独立的单参数版本

取 $z_t(n)=n^{it}$。每条边的频率 $\tau=\log(pb/[pb]_N)$ 在真边上为零，绕行上至少 $\log 2$。取积分为一的非负核 w，傅里叶支撑在 $(-\log2,\log2)$，便有 $\int w(t) A_{z_t,P}\,dt=R_P$。可用归一化的 sinc 平方，或 [Bachmann 等引理 2.3](https://arxiv.org/pdf/1102.0842#page=4) 的近指数衰减谱滤波。对同一 b 两个绕行 p、q，$\lfloor pb/N\rfloor/p$ 是不同的既约分数，故 $|y_p/p-y_q/q|\ge N/(pq)$，进而 $|\tau_p-\tau_q|\gg1/P$。[Montgomery–Vaughan 推论 2](https://personal.science.psu.edu/rcv4/personal/Publications/s2-8-1-73.pdf#page=2) 直接给长度 $\gg P$ 的时间平均绕行二矩上界。

[Diaconis–Shao–Soundararajan](https://arxiv.org/pdf/1309.0434#page=2) 的截面进位余循环给出代数先例。这里取正有理数中分子分母都与 N 互素的群，投到 U，截面取最小正代表。进位即 $ab/[ab]_N$，再施 z。量子谱滤波给保真投影，角色正交给可处理的单枚相位。二者都保留 §1 的整行反例。[Guth–Maynard 定理 1.1](https://arxiv.org/pdf/2405.20552#page=1) 及 [Chen–Gupta–Li 定理 1.1](https://arxiv.org/pdf/2507.08296#page=1) 数的是高度或特征上的大值。这里坏行可以来自许多小谱系数的同向叠加。建议将检验量移到反射端因子权对同一 b 的响应，先让它区分 §1 的两张表。
