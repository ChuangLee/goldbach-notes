# X112 · 固定分布水平下，真主项中心不能全空

[B] 推过。由强 A 回到真素数表时用 GRH。记 $P=1_{\mathbb P}$，$I=[N/3,2N/3]$，$M=\mathfrak S(N)N/\log^2N$。只讨论同一列满足 $\sum_I P(x)P(N-x)\ge g_0 M$ 的偶数，$g_0>0$ **不随参数 $\tau$ 缩小**。

## 1　固定正水平

给定 $0<\kappa<1/2$，假设对 $0\le B\le1$ 有
\[
 \sum_{\substack{d\le N^\kappa\\(d,N)=1}}\mu^2(d)
 \left|\sum_{x\in I,\ x\equiv N\bmod d}(B-P)(x)\right|=o(M).
\]
设某个 $1/3<\tau<1/2$ 使对每个小的固定 $e>0$，
\[
 \sum_{x\in I,\ P^-(x)\le N^{\tau-e}} B(x)=o_e(M).
\]
固定 $1/2<\sigma<1$。若 $H_\sigma(Y)\le Y^{(1-\sigma)/\tau+o(1)}$，第二条直接由 $N^\sigma H_\sigma(N^{\tau-e})$ 得到。若同时给强 A（所有本原特征含模一，任意 $\Re s\ge1/2+\epsilon$ 有一致多对数界）与上述 H 幂界，则第一条可取任一固定 $\kappa<\tau$。以 [EULER §2](EULER.md) 的光滑移线，宽度取 $N^{-1/2}$，Mellin 核至高度 $N^{1/2}$ 用一次分部得 $O((1+|t|)^{-1})$，以上再多分部，即得各本原扭曲 $N^{1/2+o(1)}$。非本原处，令 $\chi^*$ 为诱导源，平方自由 $d$ 有
\[
 \frac1{\varphi(d)}\sum_{\chi\bmod d}\chi^*(x)\overline{\chi(N)}
 =\frac{1_{d/(d,x)\mid N-x}}{\varphi((d,x))}.
\]
这是因 $r\mid(d,x)$ 时局部只剩主特征。对每个污染点，右端的额外贡献按 $d$ 求和至多 $d_2(x)d_2(N-x)=N^{o(1)}$，$d_2$ 为除数个数。H 给 $P^-(x)\le N^\kappa$ 污染质量幂次节省，故合计够用。

取 [HAHN §§2–4](HAHN.md) 中水平 $0<\eta<\min(\kappa,1/4)$ 的单枚权 $W_N(N-x)$。第一条给带符号差 $o(M)$。因 $0\le W_N\le1$，丢掉第二条中的位置只费 $o_e(M)$。其余合数 $x=uv$ 只能是两素，$N^{\tau-e}<u\le v$。按 [HAHN 式 (1)](HAHN.md) 固定 $u$ 再筛 $v$，取整总误差 $O(N^{1/2+2\eta})=o(M)$，得到
\[
 \sum_{x\in I} W_N(N-x)(B-P)_+(x)
 \ll_\kappa M\!\!\sum_{\substack{N^{\tau-e}<u\le\sqrt N\\u\ {\rm prime}}}\frac1u+o_e(M).
\]
筛权的参数与隐常数只依赖水平。因 $B\le1$，负差只在真素数上，且真双素行的权为一。带符号差为 $o(M)$，故加权负差总量亦受上述上界控制。先取 $N\to\infty$ 后令 $e\downarrow0$，故
\[
 \limsup\frac1M\sum_{x\in I}P(x)P(N-x)(1-B(x))
 \ll_\kappa\log(1/(2\tau)).
\]
若同表反射全空，每对至少删一点，左侧至少 $g_0/2$。但 $\log(1/(2\tau))=O(1/2-\tau)$，所以 $\tau$ 充分接近半长时矛盾。无需清空中央外侧。允许分布水平或 $g_0$ 随 $\tau\uparrow1/2$ 退化时，此判据留有余地。

## 2　直接用 D 补行的障碍

设中央段上 $B-P=-P(x)P(N-x)+A(x)$，其中 $A$ 非负，只在 $H(x)D(N-x)$ 上录入。每个 $D$ 值的首因子 $r\le N^b$，固定 $b<1/2$，每个 $H$ 值的首因子大于 $N^b$。则每条补行必有 $x\equiv N\bmod r$ 且 $r\nmid N$。这个单位类的删除项恒零，因为 $N-x\gg N$。在该段上 $B-P$ 又全部支撑于与 $r$ 互素的点，故强 A（含模一）直接逐类给 $N^{1/2+o(1)}$。对 $r$ 求和，总补行 $\le N^{1/2+b+o(1)}=o(M)$，与模一总量矛盾。这里可取 $b$ 略大于 $\tau/2$ 且小于 $\tau$。若只知平均分布到高于 $b$ 的固定水平，同样矛盾。

此障碍检查的是中央段。小端保留旧表、对面清空等处理若不进入中央段，结论原样保留。
