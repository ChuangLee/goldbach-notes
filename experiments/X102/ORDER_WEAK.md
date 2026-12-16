# [B] 从短词大碰撞的匹配数到逐偶数下界

[证过] 条件定理和严格分离的合成对照。[灵感] 原始 Möbius 符号的匹配上界。沿用 [WORDS](WORDS.md) 的固定序列、两段与噪声。这里把一个窗口被多少个对端反复命中从输入里去掉。只记录同时容纳的、不重用任一窗口起点的大碰撞数。另见 [ORDER](ORDER.md) 的低阶子列反例。

## 1　新输入

令 $X=2^j,\ L=\log X,\ l=\log L,\ H=\lceil4L^3l^2\rceil$。令 $A=[X/8,X/4]\cap\mathbb Z,\ J=[3X/4,15X/8]\cap\mathbb Z$，$\mathcal A,\mathcal J$ 是各自的合法长度 H 窗口起点。$B(n)$ 就取 WORDS (1) 的平方自由粗合数权，$b(n)=\tanh(B(n)/l)$。对起点 $u,v$ 置
$$
          Z(u,v)=\sum_{i=0}^{H-1}
                    \log(1-b(u+i)b(v+H-1-i)).
$$
给定固定实数 $c>0$，在 $\mathcal A,\mathcal J$ 之间，只对 $Z(u,v)>cL$ 连边。记 $\nu_X(c)$ 为不共用任何端点的一组边的最大条数。窗口可以重叠，起点必须不同。实际构图时可只保留两段各自的**完整有序长词及其重数**，同样的长词有完全相同的邻居。

**假设 (M$_c$)。** $\nu_X(c)=o(X)$。

**条件定理。** 记 $S(N)$ 为二元 Goldbach 奇异级数，取每个 $X\le N<2X$ 的偶数。若 (M$_c$) 成立，则一致有
$$
           g_N=\frac{L^2}{S(N)|A|}
                      \sum_{x\in A}1_{\mathbb P}(x)1_{\mathbb P}(N-x)
                   \ge 1-\frac{c}{4 S(N)}-o(1).                     \tag{1}
$$

* 只取一个 $c=4$ 即可得 $g_N\ge 1-\pi/4-o(1)$，因 $S(N)\ge2\prod_{j\ge1}(1-1/(2j)^2)=4/\pi$。
* 对每个 $c>2$ 给 (M$_c$)，就保留了 WORDS (2) 的原下界。对每个固定 $c>0$ 都给则有 $g_N\ge1-o(1)$。
* 若一列偶数有 $g_N\to0$，则每个 $0<c<16/\pi$ 都在相应的二幂尺度上强制 $\liminf\nu_X(c)/X>0$。这由第一项证明沿任一违反该结论的子列再用一次得到。可将 $16/\pi$ 换成该列上 $4\liminf S(N)$。

由 WORDS (5)，$\mathcal R_X=\mathbb E_{u,v}\exp Z(u,v)$。(W) 经 Markov 使以上图的**全部**边数至多 $X^{3-c+o(1)}$。故 (W) 对每个 $c>2$ 蕴含 (M$_c$)。两条条件在合成信号上严格分开，见 §4。对 WORDS §4 的同一批随机素数符号，$\mathbb E\mathcal R_X^\sigma=1$，同理几乎必然对每个固定 $c>1$ 有 (M$_c$)。只需对可数个有理 c 验证，再用单调性。真实 B 的符号仍缺 (M$_c$) 的证明。

**可计算版本。** 按任意次序遍历边，若两端都尚未使用就保留。遍历结束记保留数为 R。被使用的 $2R$ 个端点覆盖所有边，故 $R\le\nu_X(c)\le2R$。于是 (M$_c$) 等价于任何一个这种贪心程序给出 $o(X)$，也等价于从每段各删 $o(X)$ 个长词实例后完全没有超阈值配对。不必解精确最大匹配。实际计算 Z 可用 $\log\cosh(z-w)-\log\cosh z-\log\cosh w$ 避免饱和，沿 $(u,v)\mapsto(u+1,v-1)$ 移窗每次只改两项。含起算在内一共 $O(X^2)$ 次标量运算，贪心只需 $O(X)$ 辅助空间。

## 2　任意删去稀少窗口的算术保证

这是从指数矩切到匹配数所需的新估计。对每个目标偶数 N，映到
$$
           v_N(u)=N-u-H+1\in\mathcal J .
$$
令 $Y_N(u)=|Z(u,v_N(u))|/(L S(N))$。对任意 $\mathcal E_N\subset\mathcal A$，都有
$$
  \frac1{|\mathcal A|}\sum_{u\in\mathcal E_N}Y_N(u)
       \ \ll\ \sqrt{\delta}+C_\delta
             \sqrt{|\mathcal E_N|/|\mathcal A|}+o_\delta(1)          \tag{2}
$$
对任意固定 $0<\delta<1/20$，常数与 N 及删去的位置无关。特别当各 $\mathcal E_N$ 的大小统一为 $o(X)$，先取 X 极限再令 $\delta\downarrow0$，费用趋零。单个窗口的上界不能直接给 (2)。

**证明。** 令 $w_N(x)=|B(x)B(N-x)|$。函数 $K(z,w)=\log(1-\tanh z\tanh w)$ 在两坐标轴为零，混合偏导为 $-\operatorname{sech}^2(z-w)$，所以 $|K(z,w)|\le |zw|$。于是
$$
       Y_N(u)\le\frac1{LS(N)l^2}\sum_{i<H} w_N(u+i).
$$
若 x 或 $N-x$ 含素因子 $\le X^\delta$，按 [X89 DIRECT §2](../X89/DIRECT.md) 与 WORDS (4) 相同的半次幂提取法，
$$
    \frac{L^2}{S(N)|A|}
       \sum_{\substack{x\in A\\P^-(x(N-x))\le X^\delta}} w_N(x)
                         \ll\sqrt\delta+o_\delta(1).
$$
每行至多重复 H 次，且 $H/(L^3l^2)=4+o(1)$，故此部分即使保留所有窗口也符合 (2)。

其余行 $w_N(x)\le C_\delta$，因为两端的素因子个数有固定上界。记
$$
      T_N(u)=\#\{0\le i<H:P^-((u+i)(N-u-i))>X^\delta\}.
$$
只需证明
$$
               \mathbb E_{u\in\mathcal A} T_N(u)^2
                              \ll_\delta (H S(N)/L^2)^2 .            \tag{3}
$$
再对 $\mathcal E_N$ 作 Cauchy 即可。写 $z=X^\delta$，固定 $1\le h<H$，考察
$$
               x,\quad N-x,\quad x+h,\quad N-x-h .
$$
模 p 排除的余类集合为 $\{0,N,-h,N-h\}$，数目记 $\nu_p$。忽略 $p=2,3$。对 $p\ge5$ 用 $g(p)=\nu_p/p\le\min(4/p,4/5)$，由 [Ford 定理 2.4 及条件 $(\Omega_0)$，页 18](https://ford126.web.illinois.edu/sieve2023.pdf#page=18)，四项同时 z 粗的 x 的个数
$$
 \ll X\prod_{5\le p\le z}(1-\nu_p/p)
                 +\sum_{d\le z}4^{\omega(d)}
 \ll_\delta \frac{X S(N)^2}{L^4}\,
                 \prod_{p\mid h(N-h)(N+h)}(1+C/p).                   \tag{4}
$$
这里每个平方自由模数的取整误差至多 $4^{\omega(d)}$。不整除 $h(N-h)(N+h)$ 的素数，若 $p\nmid N$，局部因子 $1-4/p\le(1-1/p)^4$，若 $p\mid N$ 则为 $1-2/p\le(1-1/p)^2$。其余因子总可付 $1+C/p$。由 Mertens 和 $\prod_{p\mid N}(1-1/p)^{-1}\ll S(N)$ 即得 (4)。二项同证给单行数 $\ll_\delta X S(N)/L^2$。

式 (4) 的附加乘积在 $1\le h<H$ 的平均有绝对上界。对 $p>H$，因三个非零整数的对数之和 $O(L)$，全部代价至多 $\exp(O(L/(H\log H)))$。对 $p\le H$ 分别令
$$
              R_t(h)=\prod_{\substack{p\le H\\p\mid h-t}}(1+C/p),
                             \qquad t=0,N,-N .
$$
按平方自由除数展开，各 $R_t$ 的三次矩均
$$
   \ll \prod_{p\le H}(1+C'/p^2)+
                       H^{-1}\prod_{p\le H}(1+C'/p)\ll 1 ,
$$
因为在长 $H-1$ 的整数段内每个指定余类的比例至多 $1/d+O(1/H)$。Hölder 即可。此处与 [ORDER](ORDER.md) §1 的奇异乘积平均相同，不需要控制某个特定 h 的最大值。展开 $T_N(u)^2$，对角由二项筛给 $O_\delta(H S(N)/L^2)$，其余由 (4) 平均给 $O_\delta(H^2 S(N)^2/L^4)$。因 $H S(N)/L^2\to\infty$，得 (3)。
## 3　匹配只取一条真实配对线

对给定 N，所有 $(u,v_N(u))$ 两端的起点都不重复。令 $\mathcal E_N$ 为其中超过 $cL$ 的起点，则 $|\mathcal E_N|\le\nu_X(c)$。由 (2)，(M$_c$) 推出
$$
       \frac{\mathbb E_{u\in\mathcal A}Z(u,v_N(u))}{L S(N)}
                            \le \frac c{S(N)}+o(1).                   \tag{5}
$$
另一方面，直接由 WORDS (4)、(6) 的同一校准，
$$
       \frac{\mathbb E_{u\in\mathcal A}Z(u,v_N(u))}{L S(N)}
                         =4(1-g_N)+o(1).                            \tag{6}
$$
确实二次项的平均为 $-H\sum_{x\in A}B(x)B(N-x)/(|A|l^2)$ 加 $H^2 X^{-1+o(1)}$ 以内的边沿误差。四次项按 WORDS (4) 归一后为 $O(l^{-2})$。$g_N=O(1)$ 可由 (4) 及对绝对乘积使用同一包络得到。故 (5)、(6) 给出 (1)。没有交换趋零的 $\delta$ 与估计常数。

**另一项直接后果。** 若只给出 $\Pr_{u,v}\{Z(u,v)>c L\}=o(1/X)$，则总边数 $o(X)$，自动有 (M$_c$)。因此在原 H 下，(2) 也去掉了只靠逐窗最坏界或单点 Cauchy 时多出的对数幂。甚至对任何 $H\gg L^2,\ H=X^{o(1)}$，将阈值写成 $\theta H/(L^2l^2)$，同一证明给 $g_N\ge1-\theta/S(N)-o(1)$。该推广仍用 WORDS (1) 相应的粗筛截点，仅表示确定性的充分条件。随机基线的指数优势要另看阈值与 L 的比较。

## 4　严格分离，连总边数也可接近二次

本例在 [ORDER](ORDER.md) 的合成类中工作。保留真实合数地址限制和总体稀疏度，改变符号及非零地址的选择。原始 $B(n)$ 的取值公式没有用于本例。所有窗口均沿用 §1 的长度、噪声和阈值。

先取 ORDER §§1–2 构造的 $E\subset A$，$|E|\sim |A|/L^2$，每个 $x\in E$ 使 $x,X-x$ 都是平方自由的 H 粗合数。任一长度 H 窗在 E 上的命中数 $\le(H/D+2)\lfloor D/L^2\rfloor\ll H/L^2$，D 取 ORDER 的块长。选 $A_0\subset A$ 为任一长度 $M=\lfloor X/L^5\rfloor$ 的整数段，$J_0=X-A_0\subset J$。在 $A_0$ 内取全部使 $x,X-x$ 均为平方自由 H 粗合数的位置 $E_0$。有
$$
                              |E_0|\gg M/(\log H)^2 .                 \tag{7}
$$
确实模 2 排除一类，其余 $p\le H$ 排除两类，因 $X=2^j$。容斥截到相邻奇偶阶 $\lfloor\sqrt L\rfloor+O(1)$，取整误差 $(2H)^{O(\sqrt L)}=X^{o(1)}$，Euler 乘积尾任意省对数，如 ORDER §1。素数端用上界筛或经典素数定理的误差得到 $O(M/L)$，平方因子 $p>H$ 的端用 $O(M/H+\sqrt X)$，均为小量。

把 E 在 $A_0$ 内的部分换成 $E_0$，得 $E'$。在 A 上 $U=1_{E'}$。在 J 上令 $V(X-x)=1$ 于 $x\in E'\setminus A_0$，$V(X-x)=-1$ 于 $x\in E_0$，其余为零。两侧非零地址数仍都为 $(1+o(1))|A|/L^2$。任一正的 Z 都要求右窗与 $J_0$ 相交，故所有正阈值图的匹配数至多 $M+H=o(X)$。浓密段在 (2) 对应的窗口平均中无影响。实际上其余位置每窗命中数 $O(H/L^2)$，浓密段只影响 $O(M+H)$ 个左窗或右窗，最坏归一幅度 $O(L^2)$，沿任何匹配的平均代价 $O(L^{-3})$。

但在 $A_0,J_0$ 内分别全长取窗，每侧每个固定相对位置的命中率均 $\gg(\log H)^{-2}$，因为丢掉的仅为两端至多 $2H$ 个位置。独立抽窗后，反向同时命中的个数 r 均值 $\gg H/(\log H)^4$。由 $0\le r\le H$，比例 $\gg1/(\log H)^4$ 的窗对有 $r\gg H/(\log H)^4$。对这些窗，
$$
   Z=r\log(1+\tanh^2(1/l))\gg\frac{H}{l^2(\log H)^4}\gg L .
$$
最后一个比值实际趋于无穷。故任意固定 $c>0$，高边数至少
$$
          \gg\frac{X^2}{L^{10}(\log H)^4}=X^{2-o(1)},\qquad
                         \log\mathcal R_X/L\longrightarrow\infty .
$$
本例满足所有固定 c 的 (M$_c$)，同时违反 (W) 和全部边数 $o(X)$。若把 $J_0$ 上的负号全换成正号，所有非零地址、幅度、总数仍完全相同，正阈值图立即为空。这也隔离了大量边来自少数起点的效应。

## 5　独立查核

先读过 WORDS、ORDER、MIRROR-WORDS，本文的审查基于已有题面。复核没有发现影响两个条件定理的错误。

* WORDS §2 的不互素模把素数端限制到模的一个素因子，模长 $O(X^{2/5})$，与内段不相交。两模的余积原点及符号正确。§3 取 $v=N-u-H+1$，右窗正好从 $N-u-H+1$ 到 $N-u$，两端均合规。§4 反复使用同一份素数符号也正确，每个非空项若有非零期望须左右子乘积相等，严格段序排除了它。一般指数 $\alpha$ 可写 $\alpha\ge0$ 以直接沿用 §3 最后按 $g_N\ge1$ 分情况的说法，或直接用本文 (6) 恢复任意固定的 $\alpha$。
* ORDER §1 的二次局部密度在 $t=t'$ 时仍是单点概率，取 $\nu_p(0)=2$ 即可。D 为 6 的幂令 2、3 的位移条件相容，$p>K$ 的容斥对 i 和 j 独立。周期混合时要先按 i,j 模 W 的固定类求二矩，再无条件删少量素数及平方行，原文次序可行。§2 连续词匹配指不带位置名称的有序子列重数。§3 每个出入度至多一的有向图在展开后仅整圈保留，自环至多 $2u$，其代价 $2u\tanh^2(1/l)\le(.4+o(1))L$，非自环总成本 $o(L)$。两文使用的合成 ±1 和真实 B 在结论上分开。
* 直接外部输入是 [Kevin Ford，Sieve methods lecture notes，2023，第 18 页定理 2.4 及 $(\Omega_0)$](https://ford126.web.illinois.edu/sieve2023.pdf#page=18)。核对了筛余项只需在 $d\le z$ 上求和。本文不要求 GRH。
## 6　复现入口

执行 `python3 -B order_check.py --verify`。结果见 [order_check.json](order_check.json)。前三例在真实整数段上按 WORDS (1) 枚举因子和符号，取 $X=2^{17},2^{20},2^{24}$，每侧只取 202 个地址，分别把 H 及粗筛限调整为 13、19、29。末例是独立的正负号浓密段，用于检查端点重用。程序用移窗更新 Z，按部分和线与逐项求和核对，再比较每个阈值上的边数、贪心、精确最大匹配以及单一和的最大命中数。阈值是 Z 的原值，不除以 L。

例如 $X=2^{24}$ 例中取 $Z>.03$，有 1096 条边、138 条最大匹配、同一和最多 58 条。末例取 $Z>2$，有 6304 条边、贪心 74 条、最大匹配 83 条。这里只核查读数及算法，有限 H 和阈值没有用于判断渐近假设。
