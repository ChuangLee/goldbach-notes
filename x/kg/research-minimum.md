# [B] M50 · 最小因子的一列读数能锁住多少层

[推过] 接 [X17 的异号世界](research-gram-X17.md)、[X19 的合数分层](research-even.md) 和 [M49 的共同行](../../experiments/M49/RESULTS.md)。新入口只用合数，允许每层独立选倍率。**若最小因子累计偏差的增长率为零，所有倍率只余一枚奇偶参数，素数层与三因子层相等。** 另一路连半素数输入也删掉。真实算术待攻项为下文 (D) 搭配 (H) 或 (B)，以及末节的标记条件。

[实验与入口](../../experiments/M50/RESULTS.md) · [临界反模型和破它的一枚标记](../../experiments/M50/shadow.md) · `python3 x/kg start minimum -k 1`。

## 每层只取一个校准点

取充分大偶数 $N$，$p\in I=(N/4,N/3]$ 为素数，$n=N-p,\ X=N/12$，$S=\mathfrak S(N)$ 用 [X17](research-comb.md) 的归一化。每行质量 $\log p\log n/(SX)$。$G_N$ 记 $n$ 为素数的质量，等于 X19 的 $G/(SX)$。先固定整数 $u\ge3$。对 $k\ge2$，$C_{N,k}(u)$ 是 $n$ 平方自由、恰有 $k$ 个素因子且最小因子 $>N^{1/u}$ 的总质量。始终 $k<u$。普通参考取
$$
 d\nu_k={dt_1\cdots dt_{k-1}\over k!\prod_{i=1}^k t_i},\qquad
 A_k(u)=\nu_k\{\min t_i>1/u\},\qquad t_i>0,\quad \sum t_i=1 .
$$
$A_1(u)=1$ 对 $u\ge1$，以下为零。坐标是按随机次序排列的因子对数占比。参考用普通整数的素数定理积分，见 X19 (G)。定义
$$
 m_{N,k}={C_{N,k}(2k)\over A_k(2k)},\qquad
 D_N(U)=\sum_{u=3}^{U}\sum_{2\le k<u}|C_{N,k}(u)-m_{N,k} A_k(u)|.
$$

对每个固定 $U$ 先让 $N$ 趋于无穷。要攻的两个输入为
$$
 \mathcal L=\limsup_{U\to\infty}
 {\log(1+\limsup_{N\to\infty}D_N(U))\over\sqrt{\log U}}=0, \tag{D}
$$
$$
 \liminf_{N\to\infty}m_{N,3}>0. \tag{H}
$$
(H) 只要 $p+qrs=N$，$q,r,s$ 互异且都 $>N^{1/6}$ 的正比例下界。也可换为 $\limsup m_{N,2}<2$，或要求两项 $m_{N,2},m_{N,3}$ 归一化后的二元熵下极限为正，空表熵作零。

**输出**。单用 (D)，对每个固定 $k\ge2$ 有
$$
 m_{N,k}=1+(-1)^k(1-G_N)+o(1). \tag{P}
$$
因此 (D) 加 (H) 给该区间正比例表示。反向，若某列 $G_N\to0$ 且 (H) 成立，该列的 $\mathcal L$ 严格为正。各层校准点相互独立，(D) 既不要求 $C_{N,k}(u)$ 在固定 $u$ 处等于参考，也不限定某层先验总量。两倍偶层与全空奇层通过 (D)，卡在 (H)。

## 粗筛给一个已知的总量

对任意一列 $N$ 提取对角子列，使所有固定整数读数与 $G_N$ 收敛。下标 $N$ 省略，置 $m_1=\lim G_N$。写
$$
 T(u)=m_1+\sum_{2\le k<u} C_k(u),\qquad
 Q(u)=\sum_{k\ge1} m_k A_k(u).
$$
对整数 $u$ 大，有 $T(u)=\alpha u+O(u e^{-cu})$，其中 $\alpha=e^{-\gamma}$，$c>0$ 绝对。这里只用 [Bombieri–Vinogradov，定理 8 与 Goldbach 序列](https://arxiv.org/pdf/math/0412220#page=13) 和 [Ford 讲义，筛基本引理 3.6](https://ford126.web.illinois.edu/sieve2023.pdf#page=38)。例如取水平 $N^{1/3}$，筛素数 $p\equiv N\bmod \ell$，$\ell\nmid N$，密度 $1/(\ell-1)$，筛积为 $(1+o(1))S\alpha u/\log N$，先固定 $u$。素数源的区间主量为 $X/\log N$。两项对数可换成 $\log N$，相对误差 $O(1/\log N)$。漏掉的大平方归一化代价 $O(N^{-1/u}\log^2 N)$。固定小 $u$ 可用更大固定 $u$ 的总量界。整个过程用不到 X19 的 C、T、U 三项。

### 先从一列离散读数恢复解析输入

以下同样允许 $\mathcal L=L_0<\infty$。记 $D(U)$ 为子列极限。整数处 $\sum_{3\le u\le U}|Q(u)-\alpha u|\le D(U)+O(1)$。由非负性 $m_k A_k(h)\le Q(h)\ll h$，取 $h=\lceil e^k\rceil$。乘 $\sum t_i=1$ 消去积分中最后一个分母，限制其余 $k-1$ 个坐标到 $[1/h,1/k]$，得
$$
 A_k(h)\ \ge\ {(\log(h/k))^{k-1}\over (k-1)!}\gg {e^k\over k^{3/2}}.
$$
于是 $m_k\ll k^2$，无需另付层容量。

对实数 $u$ 延拓 $Q$。按最小坐标求导得 $A_k'(u)=A_{k-1}(u-1)/(u-1)$，$k\ge2,\ u>k$。同时
$$
 A_k(u)\le {(\log u)^{k-1}\over (k-1)!},\qquad A_2(u)=\log(u-1)\quad (u\ge2).
$$
故每个开单位区间上，$u>4$ 时 $|Q''(u)|\ll (1+\log u)^2/u$，由两次递推、一次指数级数求和即得。端点连续，分段线性插值给
$$
 E(U)=\int_1^U |Q(u)-\alpha u|\,du\ll 1+D(\lceil U\rceil)+\log^3(2U).
$$

### 一次换元，把筛选尺度变成层号

令 $E_1(s)=\int_1^\infty e^{-su}du/u$，$s>0$，$H(z)=\sum_{k\ge1}m_k z^k/k!$。在 $k$ 份积分里以总和 $u$ 和各自占比为变量，得
$$
 \int_1^\infty e^{-su}A_k(u){du\over u}={E_1(s)^k\over k!},\qquad
 H(E_1(s))=\int_1^\infty e^{-su}Q(u){du\over u}.
$$
这一步保留所有层独立的倍率。在 $s\downarrow0$ 时，$\int_1^\infty(Q-\alpha u)du/u$ 绝对收敛。把其常数项取走，余量至多
$$
 s E(1/s)+\int_{1/s}^\infty |Q(u)-\alpha u|{du\over u}
 \ \ll_\epsilon\ s\exp\big((L_0+\epsilon)\sqrt{\log(1/s)}\big).
$$
第二项按二进区间求和，利用 $\sqrt{x+y}\le\sqrt x+\sqrt y$。因 $E_1(s)=-\gamma-\log s+s+O(s^2)$，主项 $\alpha e^{-s}/s$ 与 $\exp(E_1(s))$ 相差常数加 $O(s)$。于是存在常数 $c_0$ 使
$$
 R(x)=H(x)-e^x-c_0
 \ll_\epsilon \exp\big(-x+(L_0+\epsilon)\sqrt x\big),\qquad x\to+\infty. \tag{1}
$$

### 只剩一个可能的奇点

令 $r_k=R^{(k)}(0)$，$k\ge1$ 时 $r_k=m_k-1$。
$$
 B(\zeta)=\sum_{k\ge0}{r_k\over\zeta^{k+1}}\quad (|\zeta|>1),\qquad
 B(\zeta)=\int_0^\infty R(x)e^{-\zeta x}dx\quad(\Re\zeta>-1).
$$
两式先在 $\Re\zeta>1$ 一致，再由交集连通而粘合。只剩 $\zeta=-1$。故 $F(z)=B(-1+1/z)$ 在零处可去，且是整函数。映射把单位圆变成 $\Re z=1/2$。

* $\Re z\le1/4$ 时，$|-1+1/z|^2-1=(1-2\Re z)/|z|^2$。用 $r_k=O((1+k)^2)$ 求和，$F(z)\ll(1+|z|)^6$。
* $\Re z>1/4$ 时，置 $b=\Re z/|z|^2$，由 (1) 估计 $\int_0^\infty e^{-bx+(L_0+\epsilon)\sqrt x}dx$。对 $\sqrt x$ 配方给
$$
 |F(z)|\ll_\epsilon (1+b^{-2})\exp((L_0+\epsilon)^2/(4b)).
$$
特别地 $\limsup_{t\to+\infty}t^{-1}\log |F(t)|\le L_0^2/4$。这一不等式在[反模型](../../experiments/M50/shadow.md)取等号。

当 $L_0=0$，$|\arg z|\le\pi/4$ 内 $F$ 为零指数型。对任意 $\eta>0$，在右半平面看 $F(z)e^{-\eta z}/(1+z)^6$。中心扇形及虚轴上有界。两翼各宽 $\pi/4$，增长至多 $\exp(O(|z|^2))$，用 [Phragmén–Lindelöf 扇形原理](https://www.math.purdue.edu/~branges/Hilbert%20Spaces%20of%20Entire%20Functions.pdf#page=11) 得有界。再除以 $1+\delta z$，在右半圆取最大模，先放半径到无穷，再令 $\delta\downarrow0$，得到与 $\eta$ 无关的虚轴上界。令 $\eta\downarrow0$。两半平面合并，$F$ 至多六次。

$F(0)=0$，所以 $B$ 只是 $(\zeta+1)^{-1}$ 的多项式，$r_k=(-1)^k P(k)$。由所有 $m_k\ge0$，实多项式 $P$ 只能是常数。代 $k=1$ 并对任意子列使用此结论，得到 (P)。

## 只在越来越窄的小因子带找绝对标尺

[推过] 接 [A 的 R19c](../il/R19.il) 与 [X19](research-even.md)。在 (D) 下，读出奇偶参数只需靠近零的一串幂次区间。置 $h=\lceil u^{3/4}\rceil$，
$$
 R_N(u)=\frac{C_{N,2}(u+h)-C_{N,2}(u)}{\log((u+h-1)/(u-1))}.
$$
这里数 $n=qr$ 中较小的素因子 $q$，幂次只在 $(1/(u+h),1/u]$。则
$$
 \limsup_{N\to\infty}|G_N+R_N(u)-2|\le u^{-1/4+o(1)}\qquad(u\to\infty).
$$
因此可用以下条件替代 (H)。
$$
 \liminf_{u\to\infty}\limsup_{N\to\infty} R_N(u)<2. \tag{B}
$$
若在一串 $u$ 上 $\limsup_N|R_N(u)-1|\to0$，就得到 $G_N\to1$。

**从累计误差读一条窄带。** 在任一联合极限中，(D) 给 $D(2u)=u^{o(1)}$ 的上界。令 $b=\lceil\sqrt u\rceil$。在 $[u-b,u]$ 和 $[u,u+b]$ 分别挑一个误差至多 $D(2u)/b$ 的整数。用 $C_2$ 的单调性、$m_2=O(1)$ 与 $A_2'(\xi)=1/(\xi-1)$ 夹住中心，
$$
 |C_2(u)-m_2 A_2(u)|\ll D(2u)/b+b/u\le u^{-1/2+o(1)}.
$$
在 $u+h$ 同做，除以 $\asymp u^{-1/4}$ 的普通带质量，再用 (P)。界对联合极限一致，每个 $u$ 可单独取使左侧达到上极限的子列。一般可取 $h=\lceil u^{1/2+\epsilon}\rceil$，$0<\epsilon<1/2$ 固定，误差为 $u^{-\epsilon+o(1)}$。

**次序。** 对每个固定 $u$，仍先要 $N\to\infty$。这让第二项输入只关心越来越小的固定正幂。把 $q$ 换成 $\exp((\log N)^c)$ 要另做两极限交换。R19c 若能给这一系列区间内带 $p\in I$ 截断的半素数层渐近，就有 (B)。单一 $q\asymp N^c$ 区间与整个幂次带的区别见[实验笔记](../../experiments/M50/RESULTS.md)。

## 第二条入口只留三因子及以上

[推过] 把最小因子读数施加在商上。先冻结有理开区间 $J\Subset(0,1/2)$，每次标记一枚 $q\mid n$，$t=\log q/\log N\in J$。所有合规 $q$ 都算，令 $r=n/q$。定义 $C_{N,j|J}(v)$ 为原质量除以 $W_J=\int_J dt/[t(1-t)]$，限制 $n$ 平方自由，$r$ 有 $j$ 枚因子且最小因子 $>(N/q)^{1/v}$。$j=1$ 的极限记 $H_J$，它读取半素数。下列**输入不含 $j=1$**。取同一子列上的固定尺度极限。

1. 固定 $J_0=(1/5,1/4)$。在 (D) 把 $C_k(u)$ 换成 $C_{j|J_0}(v)$，$m_k$ 换成**未标记**的 $m_{j+1}$，$j\ge2$。要求同样的零增长率。
2. 对每个固定 $J$，沿某列整数 $v\to\infty$ 有 $\sum_{j=2}^{v-1}|C_{j|J}(v)-C_{j|J_0}(v)|\to0$。
3. 沿某列整数 $u\to\infty$ 有 $\sum_{k=3}^{u-1}|C_k(u)-m_k A_k(u)|\to0$。

三项要求对每个联合极限成立。第二、三项只要下极限为零，各自挑尺度。仍以 (H) 为奇层输入。

**为什么成立**。标记总量满足同一粗筛式，细节见[标记的模数](../../experiments/M50/shadow.md#固定标记)。第一项把 (1) 用于平移一层后的系数，得到所有 $m_{j+1}=1+(-1)^j(H_{J_0}-1)$，$j\ge2$。这里的解析论证只要求系数非负，并未用校准点的选法。第二项与两份总量的 $o(1)$ 误差给 $H_J=H_{J_0}$。因此二因子最小坐标在 $(0,1/2)$ 上的极限密度为常数 $H_{J_0}$ 倍。端点 $1/2$ 无原子，固定小因子 $q$ 后对 $r,N-qr$ 用两线性式上界筛，在 $t$ 远离零时给 $O_J(dt/[t(1-t)])$ 的上界，见 [X19 (G)](research-even.md)。可先在 $[1/u,1/2]$ 取紧区，再向右逼近。于是 $C_2(u)=H_{J_0} A_2(u)$。

在第三项所选尺度，全部合数的质量等于该交替倍率预测加 $o(1)$。普通 $\sum A_k(u)=\alpha u+o(1)$，$\sum(-1)^k A_k(u)=-\rho(u-1)=o(1)$，$\rho$ 是 Dickman 函数。和真实总量比较给 $m_1=m_3$。这条入口以一个固定标记下的快速估计换掉半素数层的直接估计。

**分工**。一次总和再取绝对值会把合数总数读回来。保留逐层绝对值，让下一台程序直接找最大误差发生的 $k,u$ 和标记区间。第二条路的第一项只给一个 $J_0$，不要把它升成每个剩余类的统一渐近。
