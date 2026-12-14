# X21 · 余因子上同一组素数行的二阶矩

## X21　把所有粗合数交给一张表

[B] [推过] 接 [A 的 R19c](../il/R19.il)、[X17 下筛](research-comb.md)、[X17 居中](research-gram-X17.md)、[X19](research-even.md) 与 [M50 最小因子](research-minimum.md)。下面把二因子和所有更高合数层一起上界。取一个固定的八次根筛限。开放的算术输入只比较**同一余因子上的两个素数行**。另有[带权版本](research-rows-sieve.md)，允许给稀有余因子更高的相对权重。

### 从 R19 的问题到观测尺度

[推过] hub 36 的“几乎所有余因子”有一个盲区。若要测 $p+qw=N$ 的半素数层，$w$ 为素数的列在同尺度只占约 $1/\log w$。在抽象列模型里令稀有集质量为 $\rho$，素数行均值在该集为 2，外面取 $(1-2\rho)/(1-\rho)$，半素数行均值恒为 1。两个全局均值和交叉积都恰为 1，稀有集上的素数行仍翻倍。素数行二阶矩超额恰为 $\rho/(1-\rho)$。这是对平均读数的反模型。它没有给整数配置，也没有模拟 R19 的逐行全矩阵。

[A] 的 hub 38 也选中了素数对素数的同块读数 LDpp。[M50](research-minimum.md) 已回覆 X19 的区间外预算，$3\log(1.04/0.98)=0.17827\ldots$，剩 $0.08309\ldots$。下面另走一条路，保留**一个 N、一段连续的 w、一个有符号总超额**。不把某个固定指数的渐近外推到一族移动区间。

### 仅含合数行的猜测

固定充分大偶数 $N$，$a=1/4,b=3/4,I=(aN,bN], X=N/2,L=\log N$，$S=\mathfrak S(N)$ 如 [X17](research-comb.md)。$G$ 数 $n\in I$ 且 $n,N-n$ 都为素数的有序表示。设
$$
 z=N^{1/8},\quad \theta=99/200,\quad
 W=\{w\in\mathbb N:N^{1-\theta}\le w\le bN/z\},\qquad
 Q_w=\{q\text{ 素}:qw\in I\},\qquad m_w=|Q_w|.
$$
不要求 $w$ 是素数。$q$ 在整个区间取值，尤其不要求 $q$ 是最小素因子。记
$$
 T_w=\sum_{q\in Q_w}1_{\mathbb P}(N-qw)\log(N-qw),\quad
 F_w=\frac{T_w}{S m_w},\quad B_w=\frac L X m_w,\quad
 h_w=\begin{cases}
 \prod_{\ell\mid w}\frac{\ell-1}{\ell-2},&(w,N)=1,\\
 0,&(w,N)>1 .
 \end{cases}
$$
空列略去，$\ell$ 为素数。互素时 $w$ 为奇数。$S h_w$ 是在 $q$ 已为素数时线性式 $N-wq$ 的局部基准。取非负权 $\rho_w$，第一版恒为 1。定义
$$
 P_\rho=\sum_W B_w\rho_w F_w^2,\quad
 M_\rho=\sum_W B_w\rho_w F_w h_w,\quad
 Y_\rho=\sum_W B_w\rho_w h_w^2,\qquad V_\rho=P_\rho-2M_\rho+Y_\rho .
$$

[灵感] **RFplain** 只问
$$
 \limsup_{N\ {\rm even}}(P_1-Y_1)\le1/10. \tag{P}
$$
$P$ 以 $1/m_w$ 加权，保留不同 $w$ 之间的相消。交叉项下界 $M_\rho\ge Y_\rho-o(1)$ 的 [BV 核算](research-rows-sieve.md) 入树待复核。由此 (P) 给 $\limsup V_1\le1/10$。$P_1$ 内 $q=q'$ 项最多 $O(L^3/z)$。四个素数满足 $q' p-q p'=N(q'-q)$。若从方程回读还须保留公共整数 $w$、区间与权。与 [Lü–Wang–Wu 命题 4.2](https://arxiv.org/pdf/2610.20242#page=18) 的联系在反射的双线性结构，那里使用的小膨胀范围和筛过的系数没有给出 (P)。

### 反向构造预算

[推过] 设 $P^-$ 为最小素因子，候选列
$$
 H=\{w\in W:(w,N)=1,\quad P^-(w)>z,\quad P^-(w)>aN/w\}.
$$
只要求 $\rho_w\ge1$ 在 $H$ 上成立。这里 $h_w=1+O(1/z)$。选择整列使所有难估的素数行保持在原区间里。

1. 由 [X17 (1)](research-comb.md) 的 [BV](https://arxiv.org/pdf/math/0412220#page=13) 和[线性筛下函数](https://arxiv.org/pdf/2405.19063#page=5)，$n\in I,\ P^-(n)>z,\ N-n$ 素的总质量在单位 $S X/L^2$ 下至少 $4\log3-o(1)$。每行也可加权 $\log(N-n)/L=1+O(1/L)$。合数 $n$ 写成 $qw$，取 $q=P^-(n)$，保留平方。若 $w\in W$，则 $w\in H$。公共因子会整除 $N-n$，而 $w=o(N)$。若 $w\notin W$，必有 $w<N^{1-\theta}$，$q>aN^\theta$。
2. 漏掉的行有 $aN^\theta<q\le\sqrt{bN}$，$w$ 也必为素数，因为 $q^3>bN$。对每个 $q\nmid N$ 用 [X20 的 U](research-mark-limit.md) 中在素数 $w$ 上筛 $N-qw$ 的步骤。取 $R=N/q$，模数小于 $R^{1/2-\epsilon}$，筛限为该水平的平方根，常数趋于 4。区间长 $X/q$。对 $\ell\nmid Nq$ 只筛单位类 $N/q\bmod\ell$，故逐 $q$ 上界是 $(4+o(1))S(Nq) X/(q\log^2 R)$，先固定 $\epsilon$ 再令其趋零。$q\mid N$ 时无行，其他 $q$ 有 $S(Nq)/S=1+o(1)$。因 $L/\log R\le2+o(1)$，总费用至多
$$
 16\log(1/(2\theta))+o(1)=16\log(100/99)+o(1).
$$
3. 整列的普通质量 $\sum_H B_w$ 至多 $8\omega(8)-1+o(1)$，其中 $\omega$ 为 [Buchstab 函数](https://arxiv.org/pdf/2306.03347#page=2)。确切地说，对 $q>z,\ q\le P^-(w)$，每个乘积只登记一次，普通粗整数删去素数后就是这个上界。若 $q\le z$，则 $q\asymp z,\ w\asymp N/z$ 且 $w$ 粗，只有 $O(N/L^2)$ 对。若 $q>r=P^-(w)$，则 $r<q<3r$。写 $w=rv$。这里 $r\le q\le bN^\theta$，所以 $v\gg N^{1-2\theta}>1$，且 $v$ 粗。用粗数上界 $\ll N/(qrL)$ 求和，内层 $\sum_{q/3<r<q}1/r\ll1/L$，也只多 $O(N/L^2)$ 对。这两笔只在**普通列质量**上花费。对 $2\le u\le3$，$\omega(u)=(1+\log(u-1))/u\le0.57$，可用 $\log(1/0.57)<0.57$ 的切线。此后由 $(u\omega(u))'=\omega(u-1)$ 保持上界。因此列质量上限可取 $C=89/25=3.56$。

把 $(F_w-h_w)_+$ 在 $H$ 上按 $B_w$ 求和，用 Cauchy。
$$
 \liminf \frac{G L^2}{S X}
 \ \ge\ J-\sqrt{C\,\limsup V_\rho},\qquad
 J=4\log3-16\log(100/99)-C>0.673643. \tag{R}
$$
同一推导允许把 $V_\rho$ 换为 $\sum B_w\rho_w(F_w-h_w)_+^2$。当上极限至多 $1/10$，右侧大于 $0.07698$。这个常数针对 X17 的宽区间。X19 的 $e_2$ 使用更窄的另一段。

**反方向**。若某子列 $G=o(SX/L^2)$，则在这条子列上，所有允许的 $\rho$ 同时满足
$$
 \sum_W B_w\rho_w(F_w-h_w)_+^2\ge J^2/C-o(1)>0.12747-o(1).
$$
加上交叉项下界后，原始块 $P_\rho-Y_\rho$ 也须同量超支。这指出无解世界必须在**合数行**上留下的正偏差。`python3 x/rev/gen/X21/relay.py` 用有理上下界重放常数。

### 再去掉二次矩

[推过] 写 $D_w=F_w-h_w$，对任何 $t\ge0$ 定义
$$
 K(t)= C t+\sum_W B_w\rho_w(D_w-t)_+ .
$$
由 $D_w\le t+(D_w-t)_+$，若存在有界 $t_N\ge0$ 使 $\limsup K(t_N)\le 3/5$，就有 $\liminf G L^2/(SX)\ge J-3/5>0.07364$。无解子列上每个有界阈值都给 $K(t)\ge J-o(1)$。最小值等于质量至多 $C$ 的任意子测度能拿走的最大正超额，按 $D_w$ 降序截断并允许最后一列分割。只查一段上尾，可以容忍极少数很尖、二次矩很大的列。`relay.py --tail FILE` 接受 `{"cap":"89/25","cells":[["1","2/3"],["4","1/5"]]}`，每行给质量及带符号偏差。

**下一次变异**。把 $q$ 的两次出现写成 $(q,q')$，保留 $1/m_w$。先算对角和局部项，再找一个能对 $q'\ne q$ 的有符号和给常数精度的输入。若只得到整个矩阵的定性 $o(1)$ 相对误差，转入[短除数平方](research-rows-sieve.md)。
