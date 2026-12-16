# 双端 Möbius 读数可以删去一整个正方形

[B] [证过] 恒等式及短权落点。[推过] 真整数的渐近式，使用 [X75 GATE](../X75/GATE.md) (6)、[X75 CROSS](../X75/CROSS.md) §§1–3 和 [X75 PAIRED](../X75/PAIRED.md) (1)、(2)、(14)。[数值] 逐整数分解与错位对照。

## 1　只给合数对，两个标记都非空

N 逐个取大偶数，$L=\log N$，固定闭内窗 $I\subset(0,1)$，$1-I=I,\ |I|>0$。可固定 $I=[1/5,4/5]$。记
$$
 [F,G]=\frac1{N|I|S(N)}\sum_{\substack{x+y=N\\x/N\in I}}F(x)G(y),
 \qquad g=[\Lambda,\Lambda],\qquad
 S(N)=\prod_{p\mid N}\frac p{p-1}\prod_{p\nmid N}(1-(p-1)^{-2}).
$$
$g$ 换成只算真有序素数对的对数权时只差 $O_I(N^{-1/2+o(1)})$。取 $1/2<q<17/33$，例如 $q=.515$。每个固定 $A>0$ 选足够大的 $B=B(A)$，令
$$
 R=\sqrt N/L^B,\qquad Q=N^q,\qquad
 B_D(x)=\sum_{em=x,\ m>D}\mu(m)\log e,\quad C=B_R-B_Q .
$$
则
$$
 \boxed{\qquad
          g=1+[B_Q,B_Q+2C]+O_{I,q,A}(L^{-A}).
 \qquad}                                                           \tag{1}
$$
这是一个标量。写开后在 $em+fr=N$ 及 $em/N\in I$ 上只读
$$
 \sum_{\substack{e,f>1,\ m>Q,\ r>R}}
       \mu(m)\mu(r)\log e\log f\,(1+1_{r\le Q}).                     \tag{2}
$$
这里 (2) 未归一。两端都是合数，**没有 $e=1$ 或 $f=1$ 的空标记**。余项 $m>N^q,\ r>\sqrt N/L^B$，且 $N/(ef)>N^{q-1/2}/L^B$。四个变量保留真实整数及原始乘积，未用平方自由限制或 $(e,f)=1$。若只知道 (2) 大于 $-(1-\varepsilon)N|I|S(N)$，某个固定 $\varepsilon>0$，对全部充分大的偶数成立，式 (1) 就给每个这些 N 至少 $\gg_{\varepsilon,I}NS(N)/L^2$ 对有序表示。

**证明。** 先把 [X75 CROSS](../X75/CROSS.md) (1) 中的 $\frac12\log x-\log m$ 换为 $\log x-\log m$，不用粗筛。因 $\sum_{m\mid x}\mu(m)=0$，仍有 $\Lambda(x)=A_R(x)+B_R(x)$，$A_R$ 是 $m\le R$ 短截。CROSS §§2–3 的 BV、CRT 与 Euler 积仍给
$$
 [A_R,\Lambda]=[A_R,A_R]=1+O_A(L^{-A}).
$$
各自取相同主项理解。BV 只用 $R$ 内的模，取足够大的 B。非互素模数在素数幂端只涉及整除 N 的素数；总共 $O(L^2)$ 个位置，每处乘除数界足够。CRT 地板误差至多 $O_I(L^2R^2)$，此处用未归一尺度。Euler 计算只改动单个卷积的常数项，乘 $\sum_{n\le Y}\mu(n)/n\ll_E L^{-E}$，$Y\ge N^{1/4}$，可令 E 任意大。故 $g=1+[B_R,B_R]+O_A(L^{-A})$。

关键是 $[C,C]\ll_A L^{-A}$。在两个 $R<m,r\le Q$ 的完整独立区间展开，$C$ 有系数 $\mu(m)(\log x-\log m)$。对 $\log x$ 和 $\log y$ 分部求和，在各自内部子窗用 GATE (6) 的任意系数双模校准，代价至多固定 L 幂。可用任意精度把双和换成 CRT 主项，即对两个截点分别取差。对每一对 $D_1,D_2\in\{R,Q\}$，用 CROSS (6)–(7) 的 $z=1$ 计算，卷积余长至少 $N^{1/4}$，各主项都为 $1+O_A(L^{-A})$。故两次作差主项消失。现在
$$
 [B_R,B_R]=[B_Q,B_Q]+2[B_Q,C]+[C,C]
$$
即得 (1)。这里删掉的是两个余项都落在 $(R,Q]$ 的正方形，保留下来的 (2) 没有那一块。若换非对称窗，只需把 $2[B_Q,C]$ 换为 $[B_Q,C]+[C,B_Q]$。

## 2　两个余项都超过固定幂，一枚标记允许为空

取 $q$ 同上，$0<2\delta<q-1/2$，$\psi$ 为固定光滑开关，$v\le1$ 时为零，$v\ge2$ 时为一。置
$$
 \begin{split}
 Z_\delta(x)&=\sum_{em=x}\mu(m)(\tfrac12\log x-\log m)
          \psi\left(\frac{\log m/\log x-1/2}{\delta}\right),\\
 H_Q(x)&=-\sum_{em=x,\ m>Q}\mu(m)\log m,\qquad J=2Z_\delta-H_Q .
 \end{split}
$$
于是后一端的确切权为
$$
 J(y)= \sum_{fr=y,\ r>Q}\mu(r)\log f+
  \sum_{fr=y,\ r\le Q}\mu(r)\log(f/r)
                    \psi\left(\frac{\log r/\log y-1/2}{\delta}\right).
                                                                    \tag{3}
$$
在 $N$ 足够大时 $y>Q$。故这端只用 $f>1$，不含素数行。前端允许 $e=1$。现在 $m>N^q,\ r>y^{1/2+\delta}$，且 $N/(ef)\gg_I N^{q-1/2+\delta}$。对任意 $0<\sigma<(3-2\sqrt2)/2$，有
$$
 \boxed{\quad \limsup_{N\to\infty,\ 2\mid N}
              |g-1-[H_Q,J]|\ll_{I,\psi,\sigma}\delta^\sigma . \quad} \tag{4}
$$
因而若新估计只给固定正余量，可先把 $\delta$ 固定得充分小。X75 FIXED (F2) 中两端都可能用空标记，此处把空标记集中在一端，同时把该端整个 Möbius 因子推到 $>N^q$。

**证明。** 先证 $g=1+[Z_\delta,Z_\delta]+O(\delta^\sigma)+o(1)$。在平方自由行写 $s=\log m/\log x$，$D f=\sum_{m\mid x}\mu(m)f(s)$。固定 $\delta$ 时 $Z_\delta/\log x$ 为固定光滑核，和 $\Lambda$ 配对或自配对都可删除非平方自由行，见 [X89 DIRECT](../X89/DIRECT.md) §2。具体地，含小于 $N^\eta$ 的素因子的行按光滑权上界付 $O_{\delta,I}(\sqrt\eta)$，含较大平方因子的行按行数和除数界删除，再令 $\eta\downarrow0$。在平方自由行上把 $Z_\delta/\log x$ 换为
$$
 Z_* = D\!\left[-(s-\tfrac12)_+\right]
     =P-D\!\left[(\tfrac12-s)_+\right]
$$
时，差核为 $(s-1/2)_+(1-\psi((s-1/2)/\delta))$，具备 PAIRED (2) 的缩放形式。具体用 $v=1-2s$，尺度 $2\delta$，固定轮廓 $(-v)_+(1-\psi(-v))/2$。在 (1)、(2) 的双端绝对界中，换一端付 $O(\delta^\sigma)$，换两端的交叉误差付 $O(\delta^{2\sigma})$。恢复 $\log x/L,\log y/L=1+O_I(1/L)$ 也由绝对界控制。PAIRED (14) 给半截正部与 P 或自身配对都取主项一，因此 $[Z_\delta,Z_\delta]=g-1+O(\delta^\sigma)+o(1)$。

最后 $K=Z_\delta-H_Q$，由 $\sum_{m\mid x}\mu(m)=0$ 有
$$
 K(x)=\sum_{m\mid x,\ m\le Q}\mu(m)
       \left[(\tfrac12\log x-\log m)
          \psi\left(\frac{\log m/\log x-1/2}{\delta}\right)
                  -\tfrac12\log x\right].
$$
$-\frac12\log x$ 一段用 GATE (6)、CROSS §3 消去，因为没有 $-\log m$ 系数。其余段支撑在 $m\gg_I N^{1/2+\delta}$，同法用有号 Möbius 的长段和消去。对开关随 x 的变化，先把 $\log x$ 冻结在长 $L^{-C}$ 的内窗上，C 任意大；固定 $\delta$ 的导数界和固定除数矩支付误差，所用子窗数为固定 L 幂。于是 $[K,K]=o(1)$。代入恒等式
$$
          [Z_\delta,Z_\delta]=[H_Q,2Z_\delta-H_Q]+[K,K]
$$
即得 (4)。非对称窗把第一项按两种方向平均。

## 3　范围和核对

(1)、(4) 都把未知项留为有号真整数读数。二者的下界没有由双端短模校准推出。在 (1) 中若直接要求两个余项都越过 Q，还剩 $2[B_Q,C]$。由 $[A_Q,C]=o(1)$ 可改写成 $2[\Lambda,C]+o(1)$，正是需要真素数与越界短模的新估计。[TWOSCALE](TWOSCALE.md) 的反例只覆盖选长 $1/30$ 以内的全余项扭曲；(1) 和 (4) 已超出其范围。

标准库运行 `python3 -B nonempty.py --verify`，重算 [nonempty.json](nonempty.json)。取 $N=16384,65536,131072,200002,524288$，逐项按 $em=x$ 累加，同时用真素数幂再造 $\Lambda$。每个点的 $A_R+B_Q+C=\Lambda,\ J+H_Q=2Z_\delta,\ K+H_Q=Z_\delta$ 误差小于 $10^{-11}$，每个素数点 $B_Q,C,J$ 均恰零。有限例用 $R=\sqrt N/2$ 和五次开关，$\delta=.006$，只检验代数，未把有限 R 当作 BV 的截点。结果中的 full、kept、removed 分别是原式、保留项、双端短模消去项，都只除以 N。shifted 将配对地址换成 $N-x+1$，保留原来的两列。$N=524288$ 时 (1) 三项分别为 $.001226631,\ .014508227,\ -.013281596$，错位项 $.041190219$。有限样本中删去项可大于原式绝对值，渐近结论依靠上述校准。
