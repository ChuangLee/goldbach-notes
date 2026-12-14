# [B] M57 · 一个名次就要交出幂次代价

[推过] [M50 临界族](../M50/shadow.md) → [M53 层内变差](../../x/kg/research-escape.md) → [X23 总体恢复](../../x/kg/research-prior.md)。这次把指数从 $1/8$ 推到

$$
             b_*=\frac{\pi}{3\sqrt3}=0.604599788078\ldots
$$

再把读数压成一个二值事件。另一方向从这个数出发倒找输入，得到[同一类深度混合的精确极限](dual.md)。[前例与变量对照](../../x/kg/surveys/M57-rank.json)。

**[接回真实合数行](transfer.md)**。放开临界族，用一个固定有界行权，新增一条带三项待补条件的路线。三组可交换的精度中，一组允许跨层合并后的累计校准误差为 $O(H^{1/256})$，同时要求行权偏差为 $O(U^{1/2})$。

## 共同输入与输出

沿用 M53 的全部假设。$a>0$ 固定，素数层为空。每层一份对称非负测度 $\mu_k$，坐标为正且和为 1，各坐标几乎处处互异。对**每个整数** $u$ 保留 M50 的最小坐标表 $C_k(u)$，对同一份测度允许所有标记幂次和 $<1/2$ 的剩余粗筛约束。各标记与余下坐标都大于同一绝对门槛 $1/U$。先固定参数取 $N$ 的极限，再让整数 $U$ 增大。写

$$
 \eta_k=\mu_k-m_k\nu_k,\quad V_k(U)=\int_{\min>1/U}|d\eta_k|,\quad
 X=\log U,\quad M=\lceil 8X\rceil,\quad K=M+2,\quad h=2K.
$$

$\nu_k$ 是普通参考，$m_k$ 是 M50 的 Laguerre 倍率。以下总变差取绝对质量，不除以二。所有行按坐标从小到大排序，$J=(1/(2h),1/h]$。第 $j+1$ 枚不存在时事件取假。

**结论**。记 $B_j=\{t_{(j+1)}\in J\}$。对任意 $\beta<b_*$，充分大 $U$ 时，在 $1\le j<M$ 中有一个名次使

$$
 \left|\sum_{3\le k\le M}\int_{\min>1/U}{\bf1}_{B_j}\,d\eta_k\right|\ \ge\ U^\beta . \tag{1}
$$

该名次允许依赖整张表与 $U$，同一张表的各行共用它。只保留下面的层区间，仍有同样结论，且可用同一 $j$ 同时达到两种读数。

$$
 X/4\le k-1\le 2.02X,\qquad 1\le k-j\le 4\lceil X/\log X\rceil . \tag{2}
$$

因此删去任意固定前缀后，$\sum V_k(U)$ 的对数除以 $\log U$ 的下极限至少为 $b_*$。这里约束的是保留临界族的任何共同重排。是否存在通过全部标记的重排，仍是独立的可行性问题。

## 先把各阶费用放回同一行

在 $J$ 首标一枚，深度 $m$ 的操作再排除最多 $m$ 枚更小坐标。取实权 $w_0,\dots,w_M$，容许负值。把这些操作加起来记为 $\Phi$，作用于 $\eta$。第 $r$ 阶有序标记积分的系数是 $(-1)^r b_r/r!$，$b_r=\sum_{m=r}^M w_m$。一行中首标前有 $j$ 枚时的乘数为

$$
 q(0)=S=\sum_{m=0}^M w_m,\qquad
 q(j)=\sum_{m=0}^{j-1}(-1)^m {j-1\choose m} w_m\quad(j>0).
$$

此处将超过 $M$ 的权视为零。两端点都是整数最小门槛。按 M53 式 (3)，所有 $j=0$ 项合起来恰为 $-S d_K$，$d_K\ge a e^{-a}/(2h)$。在第二层，$J$ 中的坐标必为最小，所以正秩只读第三层及以上。坐标互异保证每个正秩在单行至多出现一次。

标记和 $z\le(M+1)/h=1/2-1/h$。对 $U\ge4h$ 和 $0<\xi<1$，[M53 式 (2)、(6) 下方](../../x/kg/research-escape.md)给出

$$
 |\Phi|\le 8(h^2+e^{a/\xi}) U^{-1+\xi}
       \sum_{r=0}^M |b_r|\frac{((1+\xi)X)^r}{r!}. \tag{3}
$$

具体地，$v=U(1-z)\ge U/2$，剩余筛参数 $\ge U/h$。粗筛误差至多 $4h^2/U$。常倍率表的差至多 $4e^{a/\xi}(1+\xi)^r U^{-1+\xi}$，由 $p_i\le e^{a/\xi}\xi^i$ 和 M50 的概率生成函数界得到。外层 $1/(1-z)\le2$，首标对数宽 $\log 2$，每枚较小标记对数宽至多 $X$。

**第一个跳跃**。在 X23 的泊松深度 $\lambda=cX,\ 0<c<1$ 下，给所有深度同一份 $J$，保留 $m\le M$，令 $Y\sim{\rm Poi}((1+\xi)X)$ 与 $L\sim{\rm Poi}(cX)$ 独立。(3) 去掉前面的常数与多项式后，恰为

$$
 e^{2\xi X}\Pr(Y\le L\le M)
 \ \le\ \exp\{[2\xi-(\sqrt{1+\xi}-\sqrt c)^2]X\}.
$$

用 [Dyer–Owen 引理 1](https://artowen.su.domains/reports/zipfpoisson.pdf#page=8)。对每个 $c<1$ 可取小的固定 $\xi$。正秩用 [PSW 第 25 页](https://arxiv.org/pdf/1702.05574v3#page=25) 的 $e^{-cX/2}$ 界。下面的大层估计照用，故单用泊松就可到 $1/2$。逐阶把 $\Pr(L\ge r)$ 换成 $\lambda^r/r!$ 会丢掉这个比较。

## 一个同时控制两处的解析函数

[推过] 取 $0<s\le1/4$，令
$$
 R=1+2s,\quad P=R^2,\quad d=\sqrt{P-1/4},\quad \gamma=1-2s,
 \qquad F(w)=\int_1^w \frac{P}{P-t+t^2}\,dt .
$$
在 $|w|<R$ 与 $\Re w<1/2$ 的并上取 $F(1)=0$ 的解析支。两极点为 $1/2\pm i d$。定义

$$
 \beta_s=-\gamma F(1/2)=\frac{\gamma P}{d}\arctan\frac1{2d},\quad
 g(w)=\frac{\exp(\gamma X F(w))}{2-w}
     =\sum_{m\ge0}w_m w^m .
$$

筛只使用前 $M+1$ 项。$s\downarrow0$ 时 $\beta_s\to b_*$。这对共轭极点在临界半径时恰好落在单位圆和直线 $\Re w=1/2$ 的交点。

* 在 $|w|=r<R$，$\Re F(w)$ 的最大值在正实点。上半圆沿角度的导数为 $-Pr(P-r^2)\sin\theta/|P-w+w^2|^2$。所以 $|w_m|\le1$。另取 $r=1+s$，$F(r)\le s$，故 $|w_m|\le e^{\gamma s X} r^{-m}/(1-s)$。
* 在 $\Re w<1/2$，$\Re F(w)\le F(1/2)$。用 $F(w)=(P/d)[\arctan((w-1/2)/d)-\arctan(1/(2d))]$，第一项的实部非正。

第一条给 $|b_r|\le (2/s)e^{\gamma s X}(1+s)^{-r}$ 和 $|S-1|\le (2/s)e^{-3sX}$。后一式用 $g(1)=1$ 和 $\log(1+s)\ge s/2$。代入 (3)，取 $\xi=s^2/4$。因
$$
 -1+\xi+\gamma s+\frac{1+\xi}{1+s}\le-s^2/2,
 \quad |\Phi|\le (16/s)(h^2+e^{a/\xi})e^{-s^2X/2}. \tag{4}
$$

第二条给出正秩界。先用无穷系数列，令 $T(z)=-z/(1-z)$，则

$$
 \sum_{j\ge1} q_\infty(j)z^{j-1}
       =\frac{g(T(z))}{1-z}
       =\frac{\exp(\gamma X F(T(z)))}{2-z}. \tag{5}
$$

等式先在零附近按二项展开，再解析延拓。$T$ 把开单位圆盘送到 $\Re w<1/2$，故右侧模至多 $e^{-\beta_s X}$。因子 $1/(2-w)$ 消掉了原来的 $1/(1-z)$。按 Parseval，在所有实际用到的 $j\le M$，有

$$
       \sum_{j=1}^M |q(j)|^2\le e^{-2\beta_s X}.
$$

这些秩只依赖 $w_0,\ldots,w_{M-1}$。行的完整读数、各阶标记费用和单个秩的响应由同一列权产生。

## 一个名次的下界

在 $k>M$ 的行上直接用 $|w_m|\le1$，每个正秩乘数至多 $2^k$。由 M53 的 $V_k(U)\le4 X^{k-1}/(k-1)!$（$k\ge3$），全部正秩尾的绝对值至多
$$
 8\sum_{n\ge M}(n+1)\frac{(2X)^n}{n!}
 \le16(M+1)(e/4)^M\le16(M+1)e^{-2X}. \tag{6}
$$

记 (1) 绝对值内的有符号和为 $v_j$。现有
$$
 \Phi=-S d_K+\sum_{j=1}^{M-1} q(j)v_j+\text{尾}.
$$
(4)、(6) 给 $\left|\sum q(j)v_j\right|\gg_a 1/h$。因此
$$
       \max_{1\le j<M}|v_j|\gg_a
       \frac{\exp(\beta_s X)}{h\sqrt M}. \tag{7}
$$
固定任意 $\beta<b_*$，可先选 $s$ 使 $\beta_s>\max(\beta,0.6)$。这证明 (1)。

**显式读数**。在 $a=2,\ s=1/512$，沿全部 $\log U\ge2^{41}$ 的整数 $U$，(1) 可以取 $\beta=3/5$。用 $d_K>1/(8h)$，$|S-1|<1/2$，(4)、(6) 各小于 $1/(64h)$。于是 (7) 右侧可取 $e^{\beta_s X}/(32h\sqrt M)$。取 $h\le32X,\ M+1\le16X$，再宽放到分母 $2^{18}X^3$。程序 [rank.py](rank.py) 的 `finite` 将四项损失分别换成 $2^{12}e^{-3sX}$、$2^{36}X^3e^{2^{21}-s^2 X/2}$、$2^{19}X^2e^{-2X}$ 和 $2^{18}X^3e^{-(\beta_s-3/5)X}$，第二、三项已经乘了 $64h$。用 $(\log X)/X\le41/2^{41}$ 验全部余量。$\beta_s$ 的有理包围来自
$$
 \beta_s=\gamma\int_{1/2}^1\frac{dt}{1-t(1-t)/P}
       =\frac\gamma2\sum_{i\ge0}\frac{(i!)^2}{(2i+1)!\,P^i}.
$$
[有理记录](rank.json) 另列 12 组有限权。它们只测变换，显式门槛处无需枚举 $U$。

## 标出是哪几层，再问它泄露多少信息

若 $n=k-1$，则 $V_k\le4\exp[Xf(n/X)]$，$f(y)=y(1-\log y)$。$f(1/4)<0.597,\ f(2.02)<0.600$。去掉 (2) 第一条外的层，至多丢 $O(Xe^{0.600X})$。

设 $r=\lceil X/\log X\rceil$。若 $B_j$ 发生且 $k-j\ge4r$，至少 $4r$ 枚坐标大于 $1/(2h)$。其中最小的 $r$ 枚之和至多 $1/4$。用这 $r$ 枚作无序标记，丢掉预先指定的名次。保留公共门槛后，M53 的标记上界为 $O(U)$ 乘 $\prod dt_i/t_i$，因标记和不超过 $1/4$，且 $A(v)\ll U$。普通参考同样成立，$m_k\le2$。两表在这些行上的质量之和至多
$$
 O(U)\frac{(\log(2h))^r}{r!}=\exp(o(X)).
$$
所以达到 (7) 的同一 $j$ 在 (2) 内仍有 (1) 的下界。该定位只用标记和最小表。

最后，在 $3\le k\le M,\ \min>1/U$ 上，两表的共同质量 $W\le2U$。等概率选表 $H$，再在所选表上按质量抽一行。$C$ 为层数和包含最小坐标的整数分箱。$C$ 与 $H$ 独立。对同一个二值事件，按 [Sason 命题 3](https://arxiv.org/pdf/1502.06428#page=3) 或 Pinsker 得
$$
 W\, I(H;{\bf1}_{B_j}\mid C)
 \ \ge W\, I(H;{\bf1}_{B_j})
 \ \ge \frac{|v_j|^2}{2W}.
$$
于是最大**质量乘条件互信息**的增长指数下极限至少为 $2b_*-1=0.2091995761\ldots$。单行的条件互信息以自然对数计，仍至多 $\log 2$。跨过 $1/2$ 后，连按质量加总的一位读数信息也必须幂次增长。

## 重放

```sh
sh experiments/M57/replay.sh
python3 experiments/M57/rank.py --weights 64 32 > /tmp/M57-weights.json
python3 experiments/M57/probe.py --h 32768 --inv 16 > /tmp/M57-probe.json
python3 x/kg start rank-price -k 4
python3 x/kg start rank-transfer -k 4
python3 x/kg prior survey:M57-rank -k 12
```

`depth` 是每种截断深度的权，`order` 是用到各阶的净权，`response` 从正秩 1 开始。重放分开检查精确二项变换、两侧递推、整行读数、费用、有限余量和舍入。下一跳看[两个费用之间的缺口](dual.md)。
