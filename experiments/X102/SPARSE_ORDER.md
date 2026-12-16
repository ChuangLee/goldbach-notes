# [B] 从一份稀疏随机查询恢复所有反射的最大值

[证过] 下面的压缩误差与条件定理。[灵感] 真符号下存在好查询的概率。沿用 [WORDS](WORDS.md) 的 B、H、A、J、$S(N)$ 与 $g_N$。和 [ORDER_WEAK](ORDER_WEAK.md) 区别在于这里允许随机挑选远隔的位置。H 仍只是原信号的粗筛参数，下面的 m 是位置抽数。本稿把所有反射误差改作一份稀疏词与一个平移词库之间的最大得分。末尾列出它与完整最大值的精确关系。

## 1　两份可以分开制作的数据

设 $X=2^j,\ L=\log X,\ l=\log L$。取 $U=1_A B$，$V=1_J B$，补零成圆周群 $\mathbb Z/(2X)\mathbb Z$ 上的实列。记
$$
           M=\sum_{x\in A}|U(x)|,\qquad
           m=\lceil L^2l^2\rceil,\qquad
           \psi(t)=\max(-l,\min(l,t)).
$$
若 $M=0$，下文得分全取零。否则，甲独立有放回地抽 $m$ 次，每次按权 $|U(x)|/M$ 选择 $x\in A$。输出
$$
       R=\big(M,\ (x_i-x_1,\operatorname{sgn}U(x_i))_{1\le i\le m}\big).
$$
乙将 V 反向，保留全部循环平移。逐条计算分数并取最大值
$$
        Q(R,V)=\max_{z\bmod 2X}
            \frac{-L^2M}{m|A|}\sum_{i=1}^m
                \operatorname{sgn}U(x_i)\psi\big(V(z-(x_i-x_1))\big).
                                                                        \tag{1}
$$
无须给乙 x 的绝对起点或某个指定偶数，只给相对间距及每次一位符号。计算量是 $2Xm$ 个查表项，另加甲生成抽样概率所需的一遍完整 U。覆盖所有平移很要紧。

**假设 (S$_b$)。** 对固定 $0<b<4/\pi$，存在固定 $C>0$，每个充分大的二幂 X 上有
$$
                           \Pr_R\{Q(R,V)\le b\}\ \ge\ X^{-C}.        \tag{2}
$$
允许将右端换成 $\exp(-o(L\sqrt l))$。这是对甲的有限抽样概率。理论上可按独立抽样乘积精确枚举。小概率下直接试验未必高效。

**条件定理。** (2) 推出每个偶数 $X\le N<2X$ 都有
$$
                     g_N\ge1-b/S(N)-o(1).
$$
例如 $b=1$ 给 $1-\pi/4-o(1)$。任意 $b>1/2$ 时，(W) 推出 (2)，甚至 (2) 的左侧趋于一。反向仅需原始最大值得分本身低于 b 一个固定量。因而这条条件在渐近上与直接给所有反射一个统一上界很接近，优点是甲侧有效信息稀少，且只需好查询概率不太低。

## 2　全平移同时逼近

记
$$
     D(s)=-\frac{L^2}{|A|}\sum_{x\in A}U(x)V(s-x),
                  \qquad s\bmod 2X .
$$
两段之和落在 $[7X/8,17X/8]$，长 $5X/4<2X$，故每个可能命中的 s 唯一对应一个整数和 n。奇数和没有贡献，因为 B 为 H 粗。偶数和上由 WORDS (4) 的包络证明及固定内窗覆盖，
$$
        \sum_{x\in A}|U(x)||V(s-x)|^k
                      \ll_k |A|S(n)/L^2 \qquad(k\ge1\ {\rm 固定}).   \tag{3}
$$
用 $S(n)\ll n/\varphi(n)\ll\log\log X=l$，且 $M\ll X/L$。为看后一式，取 $p\in[X,5X/4]$ 的所有素数，每个非零 U 对应偶数 $n=x+p\in[X,2X)$。对固定 n，DIRECT 包络允许把 V 换成素数指示。按 n 求和，$\sum_{n\le2X,\ 2\mid n}S(n)\ll X$，由展开 $n/\varphi(n)=\sum_{d\mid n}\mu^2(d)/\varphi(d)$ 即得。再除回 $\gg X/L$ 个素数即可。

为分析 (1)，把平移重新编号为 $s=z+x_1$。对每个**预先固定**的 s，
$$
   Y_i(s)=-\frac{L^2M}{|A|}\operatorname{sgn}U(x_i)\psi(V(s-x_i))
$$
是独立同分布的。由 (3) 的 $k=4,2$ 两种情形，
$$
 \begin{aligned}
  |\mathbb E Y_i(s)-D(s)| &\ll S(n)/l^3\ll l^{-2},\\
  \mathbb E Y_i(s)^2 &\ll L S(n)\ll Ll,\qquad |Y_i(s)|\ll Ll.
 \end{aligned}
$$
对没有命中或奇数和，左侧均为零。令 $\eta=l^{-1/4}$。Bernstein 不等式给每个 s 上样本平均与期望之差超过 $\eta$ 的概率至多
$$
               2\exp(-c m\eta^2/(Ll))\le 2\exp(-c L\sqrt l).
$$
因此
$$
    \Pr\big\{|Q(R,V)-\max_s D(s)|>2\eta\big\}
                  \le 4X\exp(-cL\sqrt l)=X^{-\omega(1)}.             \tag{4}
$$
这说明一个人为挑出的单独好样本不够，(2) 的概率却足够令 $\max_s D(s)\le b+o(1)$。对目标 N，WORDS (4) 给 $D(N)/S(N)=1-g_N+o(1)$，证毕。若 $\max_s D(s)<b-\rho$ 有固定 $\rho>0$，则 (4) 反过来令 (2) 左侧趋于一。

## 3　为何原 (W) 蕴含这条稀疏查询条件

任一可能的 n 可只让两个原区间部分重叠。记 $r_n$ 为满足 $u+v+H-1=n$ 的合法起点对数，$r_n\le |A|$。对 $r_n>0$，由 (W) 和 Jensen，
$$
  \sum_{u+v+H-1=n} Z(u,v)
         \le r_n((3+o(1))L-\log r_n)\le |A|(2+o(1))L .              \tag{5}
$$
这里 $Z$ 取 ORDER_WEAK 的对数分数。用 $r_n\log(|A|/r_n)\le |A|/e$ 得末步。若 $r_n=0$，左侧为零。沿这条反射，落在交集的每个内点被计 H 次，边缘至多 $2H$ 个地址。若整个交集不足 H，全部计入边缘。按 WORDS (6) 展开，结合 (3) 及左右互换版，
$$
 \frac{1}{|A|L}\sum_{u+v+H-1=n} Z(u,v)
       =\frac{H}{L^3l^2}D(s)+O(S(n)/l^2)+o(1)
       =4D(s)+o(1).
$$
最后一步由 $S(n)\ll l$。故 (W) 给 $\max_sD(s)\le1/2+o(1)$，再用 (4) 即得 §1 的比较。ORDER_WEAK 的 (M$_c$) 也可对部分交集照其 (2) 使用，从而恢复由 $D(s)/S(n)$ 表示的相对上界。这里没有替换原始反射的算术信息，权重抽样使同时近似所需的地址数从无权抽样的 $L^3l^2$ 量级降一整次对数。
