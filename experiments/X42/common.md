# [B] X42 · 一族候选表的共同目标

[推过] 从一张表可被若干个和击中，到多张表被同一个和击中。保留[两张表就失效的边界](insight.md)。下面只付一段重合的质量。所有对数均取自然对数。

## 运算结果

$X$ 趋于无穷，固定 $0<\eta<1/2$，$0<d<1/8$。令

$$
L=\log X,\quad w=\log L,\quad P(u)=\prod_{p\le u}p,\quad W=P(w),\quad F=W/\varphi(W).
$$

取 $E=[X,5X/4]\cap2\mathbb Z,\ J=[(3/4+d)X,(1-d)X]$。对任意 $B\subset J\cap\mathbb Z$，只要求各 $y\in B$ 与 $P(X^\eta)$ 互素。固定 $B$，问每个 $s\in E$ 的

$$
R_B(s)=\#\{y\in B:s-y\text{ 是素数}\},\quad
b_a=\#\{y\in B:(a-y,W)=1\},\quad
g_a=\prod_{\substack{p\le w\\p\nmid a}}\left(1-\frac1{p-1}\right).
$$

$R_B$ 用到的另一位必在 $[dX,(1/2-d)X]$ 内。$b_a$ 只需一份模 $W$ 的分组总数。对每个固定 $A>0,\epsilon>0$，每张表除了 $O_{A,\epsilon,\eta,d}(X/L^A)$ 个 $s$ 外都有，取 $a=s\bmod W$，

$$
\boxed{\left|R_B(s)-F b_a/L\right|\le\epsilon F g_a X/L^2.}\tag{1}
$$

例外个数的界统一，名单依赖于表。$W=L^{1+o(1)}$，$F\asymp\log w$，$1\ge g_a\gg1/F$ 对偶数成立。

- 限在 $W\mid s$ 上，$g_0=1$，$b_0=|B|$。先交任意不超过 $L^D$ 张表，每张在 $J$ 至少有 $\delta X/L$ 处，$D,\delta>0$ 固定。取 $A>D+3$。除了相对比例趋于零的目标，**同一个** $s$ 在**每张**表各有至少 $(\delta/2) F X/L^2$ 对。可取任意更高的固定对数幂压小相对例外。
- 若 $B$ 在 $J$ 的模 $W$ 总数与真素数相同，则 Siegel–Walfisz 给 $b_a\sim g_a |J|/L$ 一致成立。此时所有偶数上均有正的预报主项，同样允许预先给出 $L^D$ 张表后再求共同命中。这里 $|J|$ 为区间长度。
- 任一给定目标仍可以被挖空。取真素数，在上端删去该目标所有配对的较大端，共 $O_\eta(X\log\log X/L^2)$ 处。用 [X38 的补位](../X38/threshold.md)恢复上端总量，保留中段 $\delta X/L$，取 $\delta<(1/4-2d)$。固定各模类的更强版本可用 [X38 的盒子](../X38/box.md) 在小 $\eta$ 档另做。公式 (1) 允许这一个点落在例外里。

## 一次反向操作

设 $S\subset E$ 全在同一个偶类 $a\bmod W$，$|S|\ge X/L^K$，$K$ 为任一常数。证明

$$
\frac1{|S|}\sum_{s\in S}R_B(s)=F b_a/L+o(Fg_a X/L^2).\tag{2}
$$

若 (1) 失败太多次，按模类和偏差符号分组，至少一组可作这里的 $S$，用 $K=A+3$ 即矛盾。允许 $S$ 依赖 $B$。

### 1. 用有限筛替换下端

对每个固定 $H$ 可取固定 $C=C(H)$ 和 $z=L^C$，令 $\nu(n)=P(z)/\varphi(P(z))\cdot 1_{(n,P(z))=1}$。用
$$
\sup_\alpha\left|\sum_{n\le X}(\Lambda(n)-\nu(n))e(\alpha n)\right|\ll_H X L^{-H}.\tag{3}
$$
[Tao–Teräväinen 附录 B](https://arxiv.org/pdf/2107.02158#page=55) 的展示选一个小固定幂和一个幂次节省。这里节省随 $K$ 变，故明确给出调参。

用 [Tao Notes 8 命题 18、24](https://terrytao.wordpress.com/2015/03/30/254a-notes-8-the-hardy-littlewood-circle-method-and-vinogradovs-theorem/) 取足够大的固定 $R=R(H)$，$Q=L^R$。Dirichlet 逼近给 $(a',q)=1$, $q\le X/Q$, $|q\alpha-a'|\le 2Q/X$。也可把 $2Q$ 放入弧宽。所有 $q\le Q$ 的弧上，$\Lambda$ 的主项为
$\mu(q)\int_1^X e((\alpha-a'/q)t)\,dt/\varphi(q)$，误差 $\ll_H X L^{-H}$。这些弧外 $\Lambda$ 已足够小。取 $C>R$。

对 $\nu$ 在容斥中截到 $j=\lceil c_H\log L\rceil$ 个不同素因子。Bonferroni 给的总绝对误差至多
$$
\frac{P(z)}{\varphi(P(z))}X\frac{(\sum_{p\le z}1/p)^{j+1}}{(j+1)!}\ll_H XL^{-H-3R}.
$$
截后每个除数 $\le D=z^j=X^{o(1)}$。主弧上先对相位 $a'/q$ 分周期，局部均值为 $\mu(q)/\varphi(q)$，因为 $q$ 的所有素因子都已筛到，单位类均匀。完整周期均值与截断均值之差由同一个阶乘界控制。截断的每个除数项周期至多 $Dq$，总代价 $O((\log z)D^2q(1+Q))=X^{o(1)}$，包括分部求和。

弧外用上面的 Dirichlet 逼近，$Q<q\le X/Q$。忽略符号，除归一化因子外只需
$$
\sum_{h\le D}\min(X/h,1/\|h\alpha\|)\ll (X/q)\log(2D)+(D+q)\log(2q).
$$
把 $h$ 按长 $q$ 分块。每块相对块首看，除常数个离零最近的频率，倒数和 $O(q\log(2q))$，因 $|\alpha-a'/q|\le 2/q^2$。第一块的 $h\le q/4$ 直接按非零分子计，其余例外用 $X/h$。加上 $\log z$ 因子仍足够。这给 (3)。

Plancherel 使替换前后双和的差 $\ll XL^{-H}\sqrt{|B||S|}$。取 $H>K+5$ 即为 $o(|S|X/L)$。素数幂中指数至少二的项逐 $s$ 至多 $O(\sqrt X\log^2 X)$。$s-y\asymp X$ 时 $\log(s-y)=L+O_d(1)$，最后用非负性把对数权换回计数。

### 2. 在允许位置上求均方

小素数先给出 $F1_{(a-y,W)=1}$。其余部分记作
$$
T(y)=|S|^{-1}\sum_{s\in S}\prod_{w<p\le z}\frac{1_{y\not\equiv s\bmod p}}{1-1/p}.
$$
取固定但可任意小的 $0<\beta<\eta$，记
$$
V=\{y\in J\cap\mathbb Z:(y,P(X^\beta))=(a-y,W)=1\},\quad
M=|J|g_a\prod_{p\le X^\beta}(1-1/p)\asymp g_a X/(\beta L).
$$

在 $V$ 上展开 $1,T,T^2$。每一项每个素数至多禁三类。$p\le w$ 的禁类为 $0,a$，若相同合并。$w<p\le z$ 再禁 $s$ 或 $s,t$，同样去重。$z<p\le X^\beta$ 只禁零。[筛法基本引理，Tao 引理 17、推论 19](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) 取水平 $X^{1/3}$，相对误差 $O(e^{-1/(3\beta)})$，取整余项 $\ll X^{1/3+o(1)}$，含两个归一化积也足够。每个主项除以 $M$，只余 $w<p\le z$ 的局部比值。对一次项是
$$
\frac{1-\#\{0,s\}_p/p}{(1-1/p)^2},
$$
对二次项是
$$
\frac{1-\#\{0,s,t\}_p/p}{(1-1/p)^3}.
$$
$\#\{\cdot\}_p$ 表示不同余类数。无碰撞时 $1+O(1/p^2)$。有碰撞时 $1+O(1/p)$。对角 $s=t$ 的平均代价至多 $(\log z)^{O(1)}/|S|$。

### 3. 坏目标可自行聚集

令 $h(n)=\sum_{p\mid n,\ p>w}1/p$，$n\ne0$。对每个固定 $D_0>0$，
$$
X^{-1}\sum_{n\le 2X}\exp(D_0 w h(n))
\le 2\prod_{w<p\le 2X}\left(1+\frac{e^{D_0 w/p}-1}{p}\right)
\ll_{D_0}1.
$$
展开非负整除和即可，因 $w\sum_{m>w}m^{-2}=O(1)$。对任意固定 $\tau>0$，$h(n)>\tau$ 的整数少于任意固定负对数幂比例，取 $D_0$ 足够大。对 $s,t,s-t$ 逐个使用这条界，每个非零差至多出现 $|S|$ 次。故除去可忽略的对，局部比值的积在 $\exp(O(\tau+1/w))$ 与其倒数间。例外积也至多 $(\log z)^{O(1)}$。先令 $X$ 趋于无穷，再送 $\tau$ 到零。于是
$$
\sum_{y\in V}(T(y)-1)^2\ll M\left(e^{-1/(3\beta)}+o(1)\right).
$$
$B$ 的相容部分包含于 $V$。Cauchy 给其上绝对总偏差 $\ll M(e^{-1/(6\beta)}+o(1))$。让 $\beta$ 最后趋于零，得到 $o(g_a X/L)$。乘回 $F$，结合 (3) 即为 (2)。

## 再迭代一次，选表的信息下界

[推过] 令 $s$ 在 $E$ 的 $W$ 倍数中均匀，允许策略依赖 $s$ 和随机数选一张满足中段质量约束的 $B$。若让 $R_B(s)<(\delta/2) F X/L^2$ 的概率至少固定 $\epsilon>0$，则
$$
I(s;B)/\log\log X\longrightarrow\infty.
$$
把实际联合分布与两边独立的乘积分布都映到失败事件一位。独立时的失败率 $q\ll_A L^{-A}$ 对每个固定 $A$ 成立。由对数和不等式，$I(s;B)\ge\epsilon\log(1/q)-\log2$。取任意大的固定 $A$ 即得。相关视角见[数据依赖事件的概率比较](https://arxiv.org/abs/2001.06399)。

这条推论对多轮选表同样适用。若最后的表只依赖一份可含随机数的通信记录，给定记录后与 $s$ 条件独立，则记录含有的目标信息至少这么多。逐次读取的条件互信息相加得到全记录的互信息。按固定装载一整张表计价、按最短算法描述计价、按机器耗电计价都是不同的问题。有适应性的一张表仍能挖空指定和。
