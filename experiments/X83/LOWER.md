# X83　一张 Walsh 表精确读出所有经验多数

2026-12-16 [B]。证过。给出 [SHARP.md](SHARP.md) (1) 及均匀自由博弈子样本的直接下界。沿用 [AND.md](../X73/AND.md) 的 Walsh 列字典，每行只读一个比特。D5 的更强算法下界仍要用码的对偶距离。

设 $m\ge1,B\ge2$，置
\[
 r=1+\lfloor\log_2 m\rfloor,\quad L=\lfloor\log_2 B\rfloor,\quad
 K=rL.
\]
列问题 $y$ 在 $\mathbf F_2^r$ 上均匀，列回答 $b\in\{\pm1\}^L$。行问题 $(l,h,\sigma)\in [L]\times[r]\times\{0,1\}$，行回答为 $u\in\mathbf F_2^r$ 且 $u_h=\sigma$，共 $2^{r-1}$ 个。剩余标签复制。收益
\[
 V_{(l,h,\sigma),u;y,b}=b_l\,\chi_u(y),\qquad \chi_u(y)=(-1)^{u\cdot y}.
\]
若需要布尔表，统一把 $V$ 换成 $(1+V)/2$，以下偏差均减半。

## L1　极大仿射过程

只用 $\sigma=1$ 的 $K$ 行。给定任意 $K$ 个比特 $\tau_{lh}$，取 $u^l=(\tau_{lh})_{h\le r}$，整列回答 $b_l(y)=\chi_{u^l}(y)$。Walsh 正交给 $Z_{lh}(F)=\tau_{lh}$，所有选择同时实现。

把 $s$ 个位置尽量均匀分给 $K$ 行，可有重复。每一组把高斯或符号之和记作 $G_{lh}$。上述有限终叶里可达 $\sum_{l,h}(G_{lh})_+$。有 $d$ 项的组满足 $E G_+=E|G|/2\gtrsim\sqrt d$，由二阶矩 $d$、四阶矩至多 $3d^2$ 及 Hölder 即得。故
\[
 E\sup_F\sum_i g_i Z_i(F)\gtrsim
 \min\{s,\sqrt{sK}\}\asymp
 \min\{s,\sqrt{s\log(2m)\log B}\}.
\]
特别地两侧字母表对数可比时与 SHARP (1) 匹配。$m\ge B$ 时由 [ASYMMETRIC.md](ASYMMETRIC.md) 同样匹配。

## L2　任意经验行分布的精确解

同时用两个 $\sigma$。给定任意联合列策略，两个相反行的最优回答为 $u,v$，必有 $u\ne v$。有
\[
 Z_{lh0}+ Z_{lh1}
 = E_{y,b} b_l(\chi_u(y)+\chi_v(y))
 \le E_y|\chi_u(y)+\chi_v(y)|=1 .
\]
每个 $Z$ 至多一。行权为任意非负 $w_{lh\sigma}$ 时，加权收益至多 $\sum_{lh}\max_\sigma w_{lh\sigma}$。逐对挑选较大者的 $\sigma$ 写成 L1 的串。其对应行得一，另一行得零，同时实现全部上界。故总体均匀值为 $1/2$，任意 $q$ 行子样本的值为
\[
 \frac12+\frac1{2q}\sum_{lh}|n_{lh0}-n_{lh1}|.
\]
这里 $n$ 是各行类型的出现次数，列仍是原均匀分布。独立再抽列时，固定已选的行列策略对抽列的期望值保持，重新优化后条件期望只会增加。

## L3　抽样偏差

有放回时，令 $d_{lh}=n_{lh0}+n_{lh1}$。条件于每一组出现次数，其差是 $d_{lh}$ 个独立公平符号之和。单组出现次数为二项分布，均值 $z=q/K$，二阶矩至多 $z+z^2$。Hölder 得
\[
 E\sqrt{d_{lh}}\ge (E d_{lh})^{3/2}/\sqrt{E d_{lh}^2}
 \ge z/\sqrt{1+z}.
\]
上界为 $\min(z,\sqrt z)$。L2 由此给出期望偏差
\[
 \Theta\big(\min(1,\sqrt{K/q})\big).
\]
无放回的同阶实例可把每行复制同样多次，使行总体 $N_R$ 充分大。两种抽样可在出现重复物理行之前完全耦合，失配概率至多 $q(q-1)/(2N_R)$。取 $N_R\gg q^2\max(1,\sqrt{q/K})$ 的足够大倍数即得。独立抽列可再复制列。

在 $K$ 足够大、$q\gtrsim K$ 时，由改变单个行问题使经验最优值改变至多 $2/q$，有放回的偏差以 $1-\exp(-\Omega(K))$ 的概率达到常数倍 $\sqrt{K/q}$。无放回复制数量可再放大使失配概率任意小。若 $q$ 小于 $K$ 的充分小常数倍，也可用
\[
 \sum_{lh}\min(n_{lh0},n_{lh1})\le\sum_{lh}n_{lh0} n_{lh1}
\]
的期望至多 $q(q-1)/(4K)$，经 Markov 得常概率下界。中间区间仍由有界差分覆盖。独立抽列的上面一段只用到了期望性质。若两侧同时各抽 $q$ 个问题，有放回时改变任一个问题至多影响 $2/q$，同一有界差分论证仍可在 $q\gtrsim K$ 使用。取足够大倍数复制即可转回无放回。

## L4　口径

在自由博弈里，这给出标准子游戏估计器需要 $\Omega(\log(2m)\log B/\epsilon^2)$ 个被抽行的直接例子。若把这一族直接交给任意算法并告诉其来源，总体值是已知的 $1/2$，不能据本例推出一般估计器下界。针对一般算法应使用 AND D5 的不同先验。
