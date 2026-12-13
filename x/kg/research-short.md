# X18 · 换一次对数的原点，把两边都截短

## X18　只向一个固定区间问一次符号

[B] [推过 · 待独立复核]。从 [X17](research-gram-X17.md) 的单边符号、[旧长除数账](../../notes/14-long-quotient.md) 和 A 的 `ca94a5` 出发。最有价值的候选进展是**把一个带符号的充分条件截到平方根以下，普通素数侧仍用 Bombieri–Vinogradov**。解析关键在[中央区间估计的独立工作稿](research-middle.md)。图谱保留这条估计作为单独的待审输入。这里没有得到真实素数上的符号上界。

**更短的后续版本**见[单个截止点](research-hinge.md)。那里把 $t_d\chi(t_d/H)$ 换成一条直线的正部，并与 Aquila 已有的平方根以下窗口对照。两篇共享本稿与中央估计的风险。

### 一条短路径

设 $N$ 是充分大的偶数，$L=\log N$，$I=(N/4,N/3]$，$X=|I|=N/12$ 指实长度。$p\in I$ 只数素数，$n=N-p$。在此区间 $(p,N)=1$。$\mu$ 是 Möbius 函数，$S=\mathfrak S(N)$ 沿用 [X17 的归一化](research-comb.md)。选固定光滑开关 $0\le\chi\le1$，在 $x\le1$ 为零，$x\ge2$ 为一。令

$$
 t_d=\log(\sqrt N/d),\quad D=\sqrt N e^{-H},\quad
 T_d=\sum_{\substack{p\in I\\d\mid N-p}}(\log p)\mu(N-p),\qquad
 Y_H=\sum_{d\le D}\mu(d)t_d\chi(t_d/H)T_d.
$$

所有 $d$ 共用一个区间、一个剩余类 $p\equiv N\bmod d$、一个预先固定的权。没有对端点、剩余类或系数取最大。关键公式为

$$
 G=\sum_{p\in I}(\log p)1_{\mathbb P}(N-p)\log(N-p)
   =SX-Y_H+O\left(SX(H/L)^{1/100}\right)+o(SX). \tag{1}
$$

工作范围 $\sqrt L\le H\le 10^{-3}L$，常数与 $N,H$ 无关。三个入口的量词分开使用。

- **随规模移动**。取 $H=\sqrt L$。若所有充分大偶数上 $Y_H\le 3SX/4$，则 $G\ge(1/4-o(1))SX$。
- **固定幂差**。存在未数值化的 $\eta_*>0$。对每个固定 $0<\eta\le\eta_*$，取 $H=\eta L$，同一上界给出 $G\ge SX/8$。此时 $D=N^{1/2-\eta}$。也可以直接要求 $\sum_{d\le D}\mu^2(d)|T_d|\le SX/L$，因为 $t_d\le L/2$。这是更强、较易对照文献的充分条件。没有指定 $\eta_*=0.01$ 或其他可见尺度。
- **反向**。若 $G=o(SX)$，则对**整个**范围同时有 $Y_H/(SX)=1+O((H/L)^{1/100})+o(1)$。特别地，任何一列例外偶数都要在所有 $H=o(L)$ 上维持正偏差。把每个 $H$ 对应的无解世界分别挑选会丢掉这条约束。

### 关键动作

对 $n>1$ 使用 $\sum_{d\mid n}\mu(d)=0$。所以在 $\Lambda(n)$ 的除数展开中可把对数原点放在任意位置。取 $\ell=\log(N/n)$，有

$$
 \mu^2(n)\Lambda(n)
 =\mu^2(n)\sum_{d\mid n}\mu(d)(t_d-\ell),\qquad
 t_{n/d}=\ell-t_d.
$$

选这个原点使翻过去的权恰好为 $-t_d$，彻底去掉签名项里的移动端点。$n$ 平方自由时 $\mu(n/d)=\mu(n)\mu(d)$。平方不自由时下列等式两侧全零。定义

$$
 B_H(n)=\sum_{d\mid n}\mu(d)\chi(t_d/H)
  \{\mu^2(n)(t_d-\ell)-\mu(n)t_d\}.
$$

精确余项是

$$
 R_H(n)=\mu^2(n)\sum_{d\mid n}\mu(d)(t_d-\ell)
  [1-\chi(t_d/H)-\chi((\ell-t_d)/H)].
$$

因而 $\mu^2\Lambda=B_H+R_H$。中央区间只须估计 $\sum_{p\in I}\log p\, |R_H(N-p)|$。$B_H$ 第二项求和已经是 $-Y_H$。第一项可由现成定理独立支付。这个操作也解释了为什么只把一个锐截止从 $\sqrt N$ 向左挪、继续沿用旧的 $\log d$，会留下过大的误差。

### 普通侧的常数

记 $c_d=t_d\chi(t_d/H)$、$b_d=\chi(t_d/H)$。先对 $\mu^2(n)=\sum_{r^2\mid n}\mu(r)$ 截到 $r\le L^{40}$。大平方尾所涉及的 $n$ 有 $O(N/L^{40}+\sqrt N)$ 个。每个 $n$ 的绝对代价 $\ll L^2\tau(n)^2$，由 Cauchy 和 $\sum_{n\le N}\tau(n)^4\ll N L^{15}$ 可丢掉。模数 $m=[d,r^2]\le DL^{80}$，$(m,N)>1$ 时该项为空。用[经典 BV 的最大端点形式](https://arxiv.org/pdf/math/0412220#page=13)和分部求和，主项为

$$
 \int_I \sum_{(dr,N)=1}
 \frac{\mu(d)\mu(r)}{\varphi([d,r^2])}
 (c_d-b_d\log(N/(N-x)))\,dx.
$$

误差的模数重数至多 $\tau(m)^2$，用 BV、平凡界 $O(NL^2/m)$ 及上述四次矩吸收。主项中恢复 $r$ 尾也只损失 $o(N)$。确实
$\sum_{d\le D}1/\varphi([d,r^2])\ll \tau(r^2)L/\varphi(r^2)$，按 $(d,r^2)$ 分类即可。

主项的 $d^{-s}$ 级数是

$$
 F_N(s)=\prod_{p\nmid N}\left(1-\frac1{p(p-1)}-p^{-1-s}\right)
       =\zeta(1+s)^{-1}K_N(s).
$$

只对 $p\nmid N$ 用这个局部式。$p\mid N$ 在 $K_N$ 中贡献 $(1-p^{-1-s})^{-1}$。故 $K_N(0)=S$，$F_N(0)=0$，$F'_N(0)=S$。具体收尾可把 $K_N$ 的系数与 $\mu(j)/j$ 卷积。对任意固定 $A$，$K_N$ 系数绝对值的 $(1+\log d)^A$ 加权总和为 $O_A((1+\log L)^{O_A(1)})$。这是因为 $p\nmid N$ 的修正系数绝对和为 $O(p^{-2})$，而 $\sum_{p\mid N}(\log p)^j/p\ll_j(1+\log L)^j$ 对 $j\ge1$ 成立，在 $L^2$ 处分开即可。用经典素数定理的 $\sum_{j\le x}\mu(j)/j\ll_A(1+\log x)^{-A}$，分部求和给 $\sum_{d\le x}[d^{-s}]F_N(s)\ll_A(1+\log L)^{O_A(1)}(1+\log x)^{-A}$。因此远在 $d\ge N^{1/2-0.002}$ 的截断与光滑过渡只产生 $o(1)$，普通侧为 $SX+o(X)$。

### 如何使用旧结果

- [Huang–Li 的条件归约](https://arxiv.org/pdf/2005.03811#page=15) 使用互补除数和 Möbius 扭曲。本稿借用这个动作，在翻面前减去常数对数。$T_d$ 是未居中、固定窗口的读数。不能把文献中扣去均值的误差原封不动当作它。若有 $T_d=T_1/\varphi(d)+E_d$（仅 $(d,N)=1$），同样的 Euler 积计算给 $Y_H=(S+o(1))T_1+\sum_{(d,N)=1}\mu(d)c_d E_d$。这里的级数局部因子换成 $1-p^{-s}/(p-1)$。因此还须留出 $T_1$ 的余量。
- [Aquila 的条件估计，Theorem A](https://hexagonmath.org/pdf/2612.00985v1#page=1) 即使取其增强的前提，逐段节省也只写到 $c<1/2$。直接取绝对值、乘 $O(L)$ 的对数权并求和给 $O(NL^{2-c})$ 档，未达到这里的目标。[同作者的假世界](https://hub.valency.io/works/W_rnrhj3aa) 警告不能随意把幂次再降到 $4/15$ 以下。本稿没有这种外推。
- A 的 [R18](../il/talk-R18.il) 问到 $U=c_y1_{(\cdot,\prod_{p\le y}p)=1}$，$y=\exp(L^{1/3})$。在完整区间上，$U*U(N)$ 与 $U*\Lambda(N)$ 均为 $SN+O_A(NL^{-A})$，短容斥与 BV 同 [X17](research-gram-X17.md)。直接对 $\Lambda-U$ 作 Cauchy 仍损失对数。X18 只在**有中央因子的位置**用 Cauchy，保留最小素因子产生的有符号差。

### 停手点

当 $H=o(L)$ 时，(1) 也能以所求表示数算回 $Y_H$，所以单独改写成这个标量没有降低难度。真正可试的变化是**固定幂差，且只看一个区间的对角剩余类**。即使取得式 (1)，仍需独立地约束真实素数上的 $T_d$。下一步先保留 $d$ 间的符号，只防止正向累积。若把 $T_d$ 改成任意符号再取绝对值，就退回较贵的入口。
