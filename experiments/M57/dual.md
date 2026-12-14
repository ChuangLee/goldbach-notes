# [B] M57 · 为什么出现 π/(3√3)

[推过] [正向](RESULTS.md)的数由两个操作共同决定。一个约束在单位圆盘内，另一个把小响应传回左半平面。它们切出的圆弓形为这个变换给出精确上限。

## 先把问题从数论中取出

$X\to\infty$。取任意依赖 $X$ 的有限或绝对可和实权 $w_m$，$\sum w_m=1$。取任意 $J_X$ 满足 $J_X/X\to\infty$。令

$$
 b_r=\sum_{m\ge r}w_m,\quad q(0)=1,\quad
 q(j)=\sum_{m<j}(-1)^m{j-1\choose m} w_m,\qquad
 Q_X=\max_{1\le j\le J_X}|q(j)|.
$$

以 $D_X\sim\mathrm{Poi}(X)$ 衡量三种费用。
$$
 T_X=\sum_m |w_m|\Pr(D_X\le m),\qquad
 C_X=\sum_r |b_r|\Pr(D_X=r),\qquad
 A_X=\sum_m|w_m|.
$$
$T_X$ 先对深度取绝对值，$C_X$ 先合并同阶费用。$C_X\le T_X$。约束 $T_X=o(1)$，或者更换成 $C_X=o(1),\ \log A_X=o(X)$，都有
$$
          \limsup_{X\to\infty}\frac{-\log Q_X}{X}\le b_*=\frac{\pi}{3\sqrt3}.       \tag{8}
$$

两种费用下的可达指数上确界都是 $b_*$。取[主稿](RESULTS.md)的完整解析系数，固定 $s$。在半径 $1+s$ 上估计系数给 $A_X=O_s(1+X)$，因每项至多 1 且 $m>8X$ 处几何衰减。按 (4) 同一计算，$T_X\le (2/s)\exp(-s^2X)$，按 (5) 有 $Q_X\le e^{-\beta_s X}$。令 $s\downarrow0$ 即可。要一份有限向量时，在 $\max(J_X,\lceil8X\rceil)$ 截断再归一化，前 $J_X$ 个正秩只变同一个趋于 1 的倍数。实际筛只读前 $\lceil8X\rceil$ 个附加深度和深度零，更大行另用层质量估掉。这里的最优性针对上述**秩响应与费用**，筛对真实或重排行施加的全部条件还可以联合使用。

### 小费用迫使单位圆附近有质量

令 $g(w)=\sum_m w_m w^m/A_X$。在开单位圆盘上 $|g|\le1$。固定 $\epsilon>0$。在 $T_X=o(1)$ 下，$m>(1+\epsilon)X$ 的绝对权和是 $o(1)$，故前面至少有一项归一化后绝对值 $\gg_\epsilon1/X$。另一种假设下，在 $r\le(1+\epsilon)X$ 能选到 $|b_r|=o(1)$，所以 $|\sum_{m<r}w_m|=1+o(1)$，归一化后至少有一项 $\ge e^{-o(X)}$。于是由 Cauchy，对每个固定 $0<r<1$ 都有
$$
          \max_{|w|=r}|g(w)|\ \ge\ r^{(1+\epsilon)X} e^{-o(X)}.       \tag{9}
$$

### 只知道有限个秩也可把小量送到一整条弦

反设沿子列 $Q_X\le e^{-\beta X}$，$\beta>b_*$。取 $0<a<a'<1/2$。令 $T(w)=-w/(1-w)$，它自身为逆。在 $|w|<1,\ \Re w<a'$ 上，$|T(w)|$ 一致小于某个固定 $\rho<1$。令
$$
 L(w)=\frac{1-T(w)}{A_X}\sum_{j=1}^{J_X}q(j)T(w)^{j-1}.
$$
此区域 $L=O_\rho(e^{-\beta X})$。式 (5) 的形式幂级数恒等式对任意权都成立，故 $g-L$ 在原点至少有 $J_X$ 重零点，且在此区域一致有界。把该区域共形映到单位圆盘，原点送到原点，应用高阶 Schwarz 引理。任一固定 $a<R<1$ 下，在紧集 $|w|\le R,\ \Re w\le a$ 上误差至多 $O(e^{-cJ_X})$，$c>0$ 只依赖所取区域。故整条弦上 $|g|\le e^{-\beta X+o(X)}$。这一步允许在所读秩外有任意高的响应。

### 从弦走向弧

在 $|w|<R,\ \Re w>a$ 中，设
$$
 d=\sqrt{R^2-a^2},\qquad A=\arctan\frac{R-a}{d},\qquad
 \omega(w)=1-\frac{\Re\arctan((w-a)/d)}{A}.
$$
$\omega$ 是弦的调和测度。弦上为 1，弧上为 0。后者也可由下式直接看出
$$
 \frac{d}{d\theta}\Re\arctan\frac{r e^{i\theta}-a}{d}
 =-\frac{d r (R^2-r^2)\sin\theta}{|R^2-2aw+w^2|^2},\quad w=r e^{i\theta}.
$$
用二常数定理，$|g(w)|\le \exp\{(-\beta X+o(X))\omega(w)\}$。在 $|w|=r,\ a<r<R$ 时，$\omega$ 在正实点最小，弦左侧已有更强估计。与 (9) 比较，
$$
              \beta\omega(r)\le -(1+\epsilon)\log r .
$$
先令 $R\uparrow1,\ a\uparrow1/2$，再令 $r\uparrow1$ 和 $\epsilon\downarrow0$。此时 $\omega(r)/(1-r)\to3\sqrt3/\pi$，得到 (8)。这一端点正是构造中 $F$ 在 $1$ 的斜率与弦上落差的比。

## 两次换元与一个未闭合区间

[Polyanskiy–Suresh–Wu 第 14 页](https://arxiv.org/pdf/1702.05574v3#page=14)用 Möbius 换元与三线定理比较相切圆盘。[De–O’Donnell–Servedio 定理 4.1](https://arxiv.org/pdf/1703.01474#page=7)也控制单位圆盘和内部圆上的值。这里成本约束保留的是靠近次数 $X$ 的系数，边界变成相交的弦与弧。[Akopyan](https://www.mathnet.ru/eng/sm8952)研究边界两段的最优恢复。我们的上限用通常的二常数定理。

正向的函数也有经典编号。[DLMF 18.23.7](https://dlmf.nist.gov/18.23#E7) 中取 $z=w/R,\ \cos\varphi=1/(2R),\ x=\gamma XP/(2d)$，把参数 $\lambda$ 取到 0 的形式极限。所得 Meixner–Pollaczek 生成函数的对数导数正好是 $\gamma XP/(P-w+w^2)$。再乘 $e^{-2\beta_s X}/(2-w)$。程序分别从这条微分方程和 $T$ 变换后的方程生成深度与秩。$P=1$ 极限下，$F(T(z))+F(z)=2F(0)$ 在零附近恒成立，两侧未平滑指数函数归一化后互为倒数。

[数值] [rank.json](rank.json) 里 $X=1024,\ s=1/512$，筛可用的 $0\le m\le8192$ 上，深度费用约 $3.758609$，合并后的阶费用约 $0.541402$。这两项用实际截断权，未经再归一化。有限点在过渡区，指数来自上面的统一估计。

[推过] 只约束 $C_X=o(1)$，放开 $A_X$，仍有
$$
       \limsup -X^{-1}\log Q_X\le\log 2.
$$
因二项反演给出 $b_r=\sum_{j=0}^r(-1)^j{r\choose j}q(j)$，从而 $|1-b_r|\le(2^r-1)Q_X$。仍取 $r\le(1+\epsilon)X$ 使 $|b_r|=o(1)$。

[灵感] 下一步把 $b$ 和 $q$ 放进指数生成函数，$B(z)=\sum b_r z^r/r!$，$Q(z)=\sum q_j z^j/j!$，则 $B(z)=e^z Q(-z)$。目标只剩在 $(b_*,\log2]$ 内搜索指数大的正负深度，检查阶费用和实际大层尾能否同时支付。
