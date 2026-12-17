# X48 复核稿 · 小素因子补集给出中窗的定量比例

2026-12-15　[推过 · 待复核]　与同目录的 [短轴稿](research-X48-short.md) 配套。下文只在 Dirichlet GRH 下使用其第 2–7 节，另引 Zhou 等的部分明确标出。Wang 的大谱方法已有原文，下面记录的是复核时得到的组合推论。

## 1　核心比较

记 $L=\log X$，$X<N\le2X$，$N$ 偶，$0<c<1/2$ 固定，$I=(cN,(1-c)N)$。设 $P$ 为素数指示，$Z(T)=1_{P^->T}$，$Z_\gamma=Z(N^\gamma)$，$H_\gamma=Z_\gamma-P$。此稿下标 $\gamma$ 是指数，故 $Z_\gamma$ 对应 X48 的 $Z_{1/\gamma}$。在第 4 节及以后另用 $R_i=H_{1/i}$。计重层 $B_{j,T}$、局部实密度 $b_{j,T}$ 和奇异级数沿用配套稿。记
$$
 p(y)=1/\log y,\qquad z_\gamma(y)=\sum_{j\ge1} b_{j,N^\gamma}(y),\qquad
 h_\gamma(y)=z_\gamma(y)-p(y).
$$
这里 $\gamma>0$ 固定，$y\in I$，所以只有固定多层。记 $h(\gamma)=\sum_{j\ge2}A_j(1/\gamma)$，有 $h_\gamma(y)=(h(\gamma)+O_\gamma(1/L))/L$。

对固定 $0<\gamma<1/2$，任意固定 $A>0$，一端 $V$ 取任一固定正幂筛限、固定 $\Omega$ 的计重层或其有限线性组合，密度记 $\rho_V$。则除 $O(X^\gamma L^D)$ 个偶数外，
$$
 \sum_{x\in I} V(x)Z_\gamma(N-x)
 =
 \mathfrak S(N)\int_I \rho_V(y)z_\gamma(N-y)\,dy+O(XL^{-A}).
 \tag{1}
$$
$D$ 可依 $A$ 和固定参数。固定多个 $V$ 可同时成立。两窗可以任意给定 $J,K\subset[c_0X,2X]$，此时积分及求和区域换为 $J\cap(N-K)$。令 $L_N=\log N$，将有序配对按 $D_N=\mathfrak S(N)|I|/L_N^2$ 归一化，写作 $[A,B]$，$G=[P,P]$。$|I|$ 用长度或整点数相差可忽略。

用 (1) 依次取 $V=P$ 和 $V=H_\gamma$，由反射得到
$$
 [P,P]-[H_\gamma,H_\gamma]=[P,Z_\gamma]-[H_\gamma,Z_\gamma]
 =\frac{L_N^2}{|I|}\int_I
 \left(p(y)p(N-y)-h_\gamma(y)h_\gamma(N-y)\right)\,dy
 +O(L_N^{-A}).
 \tag{2}
$$
最后一式已在 (1) 中预留额外对数幂。由于 $[H_\gamma,H_\gamma]\ge0$，
$$
 G\ge1-h(\gamma)^2-O_\gamma(1/L_N)
 \qquad\text{例外数 }\ll X^\gamma L^D. \tag{3}
$$
若只要固定裕度，可把下一节的辅助参数 $J_0$ 取充分大的常数，令普通筛误差小于裕度。要保留 (2) 的各阶误差，则用下面缓慢增大的 $J_0$。

## 2　证明 (1) 时用的辅助筛

固定一个大于 $A+30$ 的数 $B$，必要时继续增大。取
$$
 J_0=\left\lceil C_B\frac{\log L}{\log\log L}\right\rceil,\quad
 z=X^{1/J_0},\quad
 R=\lfloor X^{1/(2J_0)}\rfloor,\quad
 P_0=\prod_{p\le z}(1-1/p).
$$
以 $T\ge X^\eta$ 表示 $V$ 的筛限，$\eta>0$ 固定，故最终 $z<T$。固定 $0<\tau<\min(\eta/2,1/8)$，取普通筛水平 $D_0=X^\tau$。下文 $D_0$ 与例外集中的对数幂 $D$ 无关。

### 2.1　所需的初等筛余

对每个素数 $p\le z$ 设坏事件的模型概率 $g(p)$ 为 $1/p$、$0$ 或 $1/(p-1)$，最后一种只用于奇素数。假设交集计数为 $M g(d)+r_d$，$d$ 为这些素数的无平方乘积，$g$ 乘性延拓。则没有坏事件的质量为
$$
 M\prod_{p\le z}(1-g(p))\big(1+O(L^{-B})\big)
 + O\left((1+\log\log X)\sum_{d\le D_0}|r_d|\right).
 \tag{4}
$$
这里 $C_B$ 可依 $\tau$ 选足够大。

将素数分组到 $(z^{2^{-j-1}},z^{2^{-j}}]$，$j=0,1,\ldots$，直到没有素数。每组 $\sum g(p)\le C$，由 Mertens 或 Chebyshev 加部分求和得到。也有 $\prod(1-g(p))\gg1$，因为各概率至多 $1/2$。设 $s=\log D_0/\log z$，$r_j=\lfloor s/16\rfloor+j$。组内交错容斥截到 $2r_j$ 项阶数得上界 $U_j$，截到 $2r_j-1$ 得下界 $L_j$。逐整数有 $0\le1_{\text{组内全过}}\le U_j$，误差至多 $U_j-L_j$。故全局上界为 $\prod U_j$，下界为此积减 $\sum_j(U_j-L_j)\prod_{b\ne j}U_b$。支撑满足
$$
 d\le z^{\sum_j2r_j2^{-j}}=z^{4\lfloor s/16\rfloor+4}\le D_0.
$$
若只到有限组，上式等号换为不超过。每个 $d$ 的系数至多 1 加组数。在独立模型中，组内上下误差相对真实通过率至多 $O(C^{2r_j}/(2r_j)!)$，其和 $\ll\exp(-c_1s\log s)$。乘积的相对误差据此也是此量级。$s=\tau J_0$，选 $C_B$ 足够大即得 (4)。

### 2.2　两个使用位置

在 $V$ 一端使用配套稿 (2)–(4)，记精确密度 $\rho=1_K D_{\ell,1}^{(T)}$。为简便令 $V$ 也已乘 $1_K$，另一端为 $J$。对 $x\equiv N\bmod d,\ d\le D_0$，$V$ 在任意子区间的主项为 $\int\rho/\varphi(d)$，条件是 $(d,N)=1$，余项 $O(\sqrt X L^{O(1)})$。由于 $D_0<T$，不互素时计数恰为零。对 $N-x$ 筛至 $z$，(4) 中 $g(p)=1/(p-1)$ 当 $p\nmid N$，否则为零。局部乘积满足
$$
 \prod_{p\le z}(1-g(p))=\mathfrak S(N)P_0\big(1+O(L/z)\big).
$$
这里 $2\mid N$，未纳入的 $p\mid N$ 至多 $O(L)$ 个。以 $K\cap(N-J)$ 限定 $x$，得
$$
 \sum_{x\in K,\ N-x\in J}V(x) Z(z)(N-x)
 =
 \mathfrak S(N)P_0\int_{N-J}\rho(x)\,dx +O(XL^{-B+O(1)}). \tag{5}
$$
筛余 $D_0\sqrt X L^{O(1)}$ 有固定幂节省。若采用 $V$ 的有限线性组合，逐层用 (5)。

第二处对 $d\le R$，筛 $m\equiv N\bmod d$ 中的 $m$ 自身。$(d,N)>1$ 时没有通过者。否则只对 $p\nmid d$ 取 $g(p)=1/p$。在子区间内，每个交集的计数为长度除以相应的乘积模数，余项 $O(1)$。于是对任意子区间 $J'$，
$$
 \sum_{\substack{m\in J'\\m\equiv N\ (d)}} Z(z)(m)
 =
 \frac{|J'|P_0}{\varphi(d)}(1+O(L^{-B}))
 +O(D_0 L^{O(1)}).\tag{6}
$$
主项中的 $1/\varphi(d)$ 来自 $(1/d)\prod_{p\mid d}(1-1/p)^{-1}$。第 3 节将按 $d$ 求和，所以 (6) 的相对误差必须保留这个分母。

## 3　短轴补集与辅助筛相消

先把 $N^\gamma$ 冻在一个阈值 $Y\asymp X^\gamma$，定义
$$
 W(m)=1_J(m)(Z(z)(m)-Z(Y)(m)).
$$
写 $m=up$，$p=P^-(m)$。全部限制就是 $z<p\le Y$、$p\le P^-(u)$、$up\in J$。不限制 $u$ 的素因子个数。对每个 $u$，允许的 $p$ 仍是素数与一条整数区间之交。故配套稿第 6 节模态展开逐字适用，短轴 $z/2<H\le Y$。高行里每个非零 $|h|\le X$ 的候选素因子数和单模态乘积的重数均 $\ll L$，只比固定正幂的情形多一对数幂。

这里 $J_0$ 增长，不能直接套 Wang 定理 6.1 的固定常数版本。核对配套稿第 7 节的直接证明如下。

* $V$ 一端不变，窄窗均方中的 $X^{-\eta}$ 仍是固定幂。取 $\xi=1/(4J_0)$，$e_0=\xi/8$。$X^\xi=\sqrt{X^{1/(2J_0)}}$，故低弧分母小于 $R,T$。低弧积分界 $X^{4\xi}L^{O(1)}$ 依旧成立。
* 对每个固定 $B'>0$ 及 $b>0$，一致有 $\max_{n\le 8X}\tau(n)L^{B'}=o(X^{b/J_0})$。这是标准上界 $\log\tau(n)\ll (\log X)/\log\log X$ 及 $J_0=o(\log\log X)$ 的直接结果。因而模型包络的 $\tau(d)$ 和任意固定对数幂可由 $X^{e_0}$ 吸收。删弧所用的 $\sigma^{-2}X^{1+2e_0}(L/m_0+X^{-\xi}\max\tau)$ 仍比 $X$ 小任意固定对数幂，这里 $m_0\ge4Y/v$。$\sigma,v$ 均按配套稿取固定负对数幂。
* 高行平方积分界改为 $XL^{O(1)}(1/H+1/T)$，仍节省任意固定对数幂。低行仍由 $v/\sigma^2$ 控制。于是对任意固定 $B'$，除 $O(YL^{O_{B'}(1)})$ 个目标，
$$
 \sum_m W(m)V(N-m)=
 \sum_m W(m)\rho(N-m)g_R(N-m)+O(XL^{-B'}).
 \tag{7}
$$
上述检查直接处理增长参数，未把增长的层数塞入固定层的 Mellin 常数。

主卷积按配套稿 (7) 的 $w_d$ 分解。对 $Z(z)$ 用本稿 (6) 和 BV 部分求和，对 $Z(Y)$ 用配套稿第 5 节。后一项只有固定多层，因 $Y\asymp X^\gamma$。由 $\sum_{d\le R}|w_d|/\varphi(d)\ll L^{O(1)}$，前者相对误差只多付对数幂。绝对误差总计 $\ll R(D_0+\sqrt X)L^{O(1)}$，有固定幂节省。两项主积分的系数同为 $\sum_{d\le R,(d,N)=1}w_d/\varphi(d)$。用截断奇异级数替换时，失去的尾部是
$$
 \ll \sum_{q>R}\frac{(q,N)\log^2(2q)}{q^2}
 \ll R^{-1}\tau(N)L^{O(1)}.
$$
按 $d\mid N$ 分组即可证明。这里不能只写成 $R^{-1}X^{o(1)}$，上段对 $\tau$ 的定量估计保证节省全部对数幂。

设 $b_Y(m)=\sum_{j\ge1}b_{j,Y}(m)$。得到
$$
 \sum_m W(m)\rho(N-m)g_R(N-m)
 =
 \mathfrak S(N)\int_J \big(P_0-b_Y(y)\big)\rho(N-y)\,dy
 +O(XL^{-B+O(1)}).
$$
用 (5) 减去 (7)，含 $P_0$ 的项抵消。最后用配套稿 (2) 把 $\rho$ 换成 $\rho_V$，得所求。这里 $B'$ 先取大于 $A+10$，再选 $B$ 吸收主卷积的固定对数损失。$C_B$ 一经选定即固定，以上对数幂常数均可增加。移动端点和 $Y=N^\gamma$、$T=N^\beta$ 的还原只需配套稿第 8 节的多对数网格，$z$ 在整个 dyadic 段不动。这证明 (1)。

## 4　数值比较与极限

### 4.1　中窗比例

取 $\gamma=1/3$，$N^\gamma$ 以上不可能有三素因子积落在 $I$，故 $H_\gamma=B_{2,N^{1/3}}$。此时
$$
 \frac{h_\gamma(y)}{p(y)}
 =\log\left(2+\frac{3\log(y/N)}{L_N}\right).
$$
令 $a=\log2$，$c_I=(1-2c)^{-1}\int_c^{1-c}\log t\,dt<0$。由 (2)，
$$
 G-[H_\gamma,H_\gamma]=1-a^2
 -\frac{2c_I(1-a^2+3a/2)}{L_N}+O(L_N^{-2}).
 \tag{8}
$$
故严格中窗 $c=1/3$ 上，除 $O(X^{1/3}L^D)$ 个目标，充分大时
$$
 G\ \ge\ 1-\log^2 2=0.519546986\ldots .
$$
定量一阶项为正。若按 $\log p\,\log q$ 加权，先对两端同时乘 $(\log x)/L_N$，配套稿的 BV 部分求和或两窗网格均可给带权 (1)。式 (8) 中的 $1-a^2+3a/2$ 在带权版本换为 $3a/2$。若只比较固定裕度，也可直接用 $\log(cN)/L_N\to1$。

当 $\gamma\in[1/4,1/3]$，令 $u=1/\gamma$，可使用
$$
 h(\gamma)=\log(u-1)+\int_3^u\frac{\log(v-2)}{v-1}\,dv
 \le\log(u-1)+(u-3)^2/4.
$$
在 $\gamma\ge1/3$ 则 $h(\gamma)=\log(u-1)$。下表按这些解析式向下截取，保留固定裕度，例外数均为 $O(X^\gamma L^D)$。

| $\gamma$ | (3) 的限下界大于 |
|---:|---:|
| .310 | .33924 |
| .318 | .409 |
| .329 | .49148 |
| .330 | .49814 |
| 1/3 | .51954 |
| .355 | .64343 |
| .374 | .73467 |

例如在 $(.001N,.999N)$ 内用 $\gamma=.329$，再将素数对乘真实对数权，因 $.998\times .49148>.49$，全窗的 $49\%$ 低表示目标数至多 $O(X^{.329}L^D)$。这项只比较相同的定量阈值。若只问极小固定比例或存在性，Wang 已有更小的例外指数。

### 4.2　复核四条应用

令 $r_i=i\omega(i)-1$，$R_i=H_{1/i}$，本段写 $Z(i)=Z(N^{1/i})$。对 $1/i,1/j\le\gamma$，由 (1) 在 $V=P,Z(i)$ 等行的结果，
$$
 [R_j,P]=r_j+1-G+o(1),\quad
 [R_i,R_j]=r_i r_j-1+G+o(1),\quad
 [Z(i),Z(j)]=(1+r_i)(1+r_j)+o(1).
$$
这里取了所有必要参数的例外集之并。各式实际都可保留积分主项。代 (3) 即得以下比较，数字按 X48 的 cover.json 和 majority.json 中 $r_i$ 的相应单侧端点算得。

| 目标差 | 扣除 $o(1)$ 前下界 | $\gamma$ | 保守正裕度 |
|---|---|---:|---:|
| $2[R_i,R_i]-[Z(i),Z(i)]$，$i=13/2$ | $r_i^2-2r_i-1-2h^2$ | .355 | .007 |
| $7[R_i,R_i]-4[Z(i),Z(i)]$，$i=8$ | $3r_i^2-8r_i-4-7h^2$ | .310 | .014 |
| $3[R_7,R_5]-4[R_7,P]$ | $3r_7r_5-4r_7-7h^2$ | .318 | .034 |
| $21[R_8,R_5]-29[R_8,P]$ | $21r_8r_5-29r_8-50h^2$ | .314 | .046 |

以上是保留 $G$ 的精确代数，因此若有更好的 $G$ 估计也能直接替换。另一方面，在仅给 $[P,Z_\gamma]$ 与 $[H_\gamma,Z_\gamma]$ 的极限边际时，$0\le h\le1$ 允许
$$
 \begin{pmatrix}1-h^2 & h+h^2\\ h+h^2 &0\end{pmatrix}
$$
这张 $P,H_\gamma$ 表。故 (3) 对这两条边际的松弛已取到端点。它是模型见证，未构造实整数反例。

### 4.3　只读差带 S 行

取 $H=H_{1/3}$、$S=Z(8)-Z(3)$，$h=\log2$，$d=r_8-h$。固定真实 $N$，令 $\Delta=[S,P]-[S,H]$。直接展开得
$$
 10[S,P]\le12[S,H]+[S,S]
 \ \Longleftrightarrow\
 11\Delta\le[S,Z(8)],\qquad
 G-[H,H]=[P,Z(8)]-[H,Z(8)]-\Delta .
$$
因此若三条单端筛界为 $[P,Z(8)]\ge a-o(1)$、$[H,Z(8)]\le bh+o(1)$、$[S,Z(8)]\le bd+o(1)$，则 $G-[H,H]\ge a-bh-bd/11-o(1)>0$。这里按 X48 普通半水平用 $a\ge4.394393599$、$b\le4.588921217$、$r_8\le3.491746052$ 即够。

由短轴分解，$S$ 的最小素因子在 $(N^{1/8},N^{1/3}]$，配套稿第 6 节可以直接取 $Y=(2X)^{1/3}$。配对 $\Delta$ 与 $[S,Z(8)]$ 均只需对固定层作和差。于是除 $O(X^{1/3}L^D)$ 个目标，$12[S,H]+[S,S]-10[S,P]=d(12h+d-10)+o(1)>0$。这里并不需要辅助筛。

在保全 $S$ 行的交换中，一对 PP 和一对 HH 改成 PH 与 HP 会同时保持 $[P,Z(8)]$ 与 $[H,Z(8)]$，也保持 $G-[H,H]$。上述下界若成立，HH 对的数量必先耗尽。若利用 $Z(8)$ 之外的地址，PP 与 H外可改成 PH 与 P外，$[P,Z(8)]$ 此时下降，$[H,Z(8)]$ 上升。故纯标签模型能否移空 PP，取决于保留哪些边际和可用地址。

## 5　Zhou 等的四次矩能否保留严格中窗

可以。以下是额外使用 [Zhou、Zou、Yang、Miao、Yang，Proposition 6.2](https://hexagonmath.org/pdf/2612.01454v1#page=25) 的推论。该文明确陈述的 Theorem 1.1 只对无截窗 $\Lambda*\Lambda$。其 Proposition 6.2 的四次矩已经足以转成任意固定比例区间。具体可避免让该文的光滑常数依赖网格。

取 $Y=4X$，$Q=\lfloor\sqrt Y\rfloor$，$\psi$ 为原文固定光滑截断，在 $[0,1/2]$ 等于 1。令 $w$ 为支撑在 $[1,Y]$ 且 BV 范数有界的权，$T_w=\widehat w$ 是其整数采样之和。在与原文相同的 Farey 分片 $\alpha=a/q+\beta$ 上定义
$$
 M_w(\alpha)=\frac{\mu(q)}{\varphi(q)}T_w(\beta),\qquad
 D_w(\alpha)=\widehat{w\Lambda}(\alpha)-M_w(\alpha).
$$
有 $q\le Q,\ |\beta|\le 2/(qQ)$。写 $g_Q$ 为配套稿第 4 节的 Ramanujan 模型，截到 $Q$。一致地，
$$
 \|\widehat{w g_Q}-M_w\|_\infty\ll Q L^{O(1)}. \tag{9}
$$
对所有不等于 $a/q$ 的约分 $b/s$，按 $s\asymp D$ 分组。每组内分数互距 $\gg D^{-2}$，而 $|T_w(\alpha-b/s)|\ll\min(Y,\|\alpha-b/s\|^{-1})$。每组除最近项外，除以 $\varphi(s)$ 后的总和 $\ll DL^{O(1)}$。最近项若 $s<Q/4$，距离 $\ge1/(2qs)$，代价 $q L^{O(1)}$；若 $s\ge Q/4$，用 $Y/\varphi(s)$ 即可。总计得 (9)，而且对非选定分数是绝对值求和的上界。

已知 $\|D_{\psi(\cdot/Y)}\|_4^4\ll Y^{19/8+\epsilon}$。由 (9) 可先换成 $\widehat{\psi(\cdot/Y)(\Lambda-g_Q)}$。若 $w$ 支撑在 $[c_0X,2X]$，则上述 Fourier 和卷积 $T_w$ 恰给 $\widehat{w(\Lambda-g_Q)}$。由 $\|T_w\|_1\ll L$，Young 不等式与 (9) 得
$$
 \|D_w\|_4^4\ll Y^{19/8+\epsilon}. \tag{10}
$$
允许 $w=1_J$ 或 $w=1_J L/\log n$，隐常数与窗口端点无关。

为处理混合项，在 $1/Y\le h\ll1/Q$ 上有
$$
 \sum_{a\bmod q}^{*}\int_{|\beta|\le h}
 \left|\widehat{w\Lambda}(a/q+\beta)-\frac{\mu(q)}{\varphi(q)}T_w(\beta)\right|^2 d\beta
 \ll qYh L^{O(1)}. \tag{11}
$$
复用配套稿 (3)–(5) 的单轴 $\Lambda$ 版即可。具体把 $\sum w(n)\chi(n)\Lambda(n)\delta_n-\epsilon_\chi w(y)\,dy$ 作 Mellin 变换，用 Lagarias–Soundararajan 引理 5.3 和 BV 部分求和，再用配套稿 (5) 的 $L^2$ 对偶。主特征的积分与 $T_w(\beta)$ 相差 $O(1)$，因为 $|\beta|<1/2$。对 $a$ 展开时可先把主系数换成 $c_q(a)/\varphi(q)$ 并扩大到所有剩余类，用加性与乘法正交得 $q/\varphi(q)$ 乘所有特征的平方和。非单位 $\Lambda$ 项只含底数整除 $q$ 的素数幂，总质量 $\ll L^2$。这证明 (11)。

在 $1+Y|\beta|\asymp B$ 分层，$|M_w|\ll YL^{O(1)}/(qB)$。结合 (11) 可得 $\int |M_w D_{w'}|^2\ll Y^2 L^{O(1)}$，因为每个 $(q,B)$ 的贡献 $\ll Y^2 L^{O(1)}/(qB)$。对主模型乘积，以
$$
 \sum_{q\le Q}\frac{\mu(q)^2}{\varphi(q)^2}\sum_{a\bmod q}^{*}
 T_w(\alpha-a/q)T_{w'}(\alpha-a/q)
$$
替换 $M_w M_{w'}$。由 (9) 的非选定项绝对值界，点态误差 $\ll Q^2L^{O(1)}$，平方积分 $\ll Y^2L^{O(1)}$。此模型的第 $N$ 个 Fourier 系数为
$(w*w')(N)\sum_{q\le Q}\mu(q)^2 c_q(N)/\varphi(q)^2$，尾部按第 3 节估计。于是由 (10) 及 Cauchy、Parseval 得
$$
 \sum_{X<N\le2X}
 \left|((w\Lambda)*(w'\Lambda))(N)-\mathfrak S(N)(w*w')(N)\right|^2
 \ll_\epsilon X^{19/8+\epsilon}.
$$
去掉素数幂每个目标仅损 $O(\sqrt X L^{O(1)})$。选择 $1_J L/\log n$ 等权并用网格还原移动端点，给出非加权中窗 $G$ 的连续密度主项，任意固定对数阶误差和 $O_\epsilon(X^{3/8+\epsilon})$ 例外。在此量级上可以要求 $G=1+o(1)$，所以只能给较小固定比例且例外指数大于 $3/8$ 的结果不会改善这个输入。

### 5.1　两端固定层的直接合成

把每个 $\Omega=2$ 层改写为
$$
 B_{2,N^\beta}=Z_\beta-P-\sum_{j\ge3} B_{j,N^\beta}
$$
于固定中窗内成立。两端都这样展开后，有 $Z_\beta$ 的项用 (1)，有 $\Omega\ge3$ 的项也可直接用配套稿的层估计，余下 $P,P$ 用 (10)–(11)。若 $\beta\ge1/2$ 则该二因子层在中窗为空。对任意两端筛限指数 $\alpha,\beta\le3/8$，或者只对其中的二因子层限制该上界，得到任意对数阶的全层渐近与 $O_\epsilon(X^{3/8+\epsilon})$ 例外。对 $(3/8,1/2)$ 的二因子筛限，指数相应放宽至 $\max(3/8,\alpha,\beta)+\epsilon$，其中只计真正的二因子端。若有一端是 $k\ge3$ 层，配套稿直接给 $1/k$，无须该四次矩。

具体地，$[R_8,B_{2,N^{1/5}}]-(5/4)[R_8,P]$ 可用本节得 $r_8(\log4-5/4)+o(1)>0$。仅用 (1)–(3)，利用三因子及以上的已知层，可得该差为 $r_8(\log4-5/4)-(9/4)(1-G)+o(1)$，需要 $G$ 超过约 $.7885$。用 $\gamma=.388$ 可以做到，例外指数弱于加入 Zhou 等的 $3/8$。

## 6　查新边界

* [Alpha Squared Labs 的主分支 README](https://raw.githubusercontent.com/alpha-squared-labs/Lean-Goldbach/main/README.md) 第 56–71 行和 [CubeRootExceptionalSet.lean](https://raw.githubusercontent.com/alpha-squared-labs/Lean-Goldbach/main/LeanGoldbach/CubeRootExceptionalSet.lean) 第 183–204 行，给全窗、真实对数权、$49\%$、$69/200+\epsilon$；另述纸面 $1\%$、$.343+\epsilon$。未重编译。第 4 节的 $\gamma=.329$ 在同量词阈值上更小。
* [Wang 的原稿](https://hexagonmath.org/pdf/2612.00686v1#page=1) 给全窗极小正比例时 $X^{.12348}\log^C X$ 的例外，第 37 页净模型余量约 $8.5\cdot 10^{-5}$。[Droll 的原稿](https://hexagonmath.org/pdf/2611.01394v1#page=1) 摘要给全窗 $1/768000$ 倍 $N/\log^2N$ 时 $83/641+\epsilon$。以上不能直接给严格中窗 $.51954$。该方法在其他参数处可取得多大比例尚未穷尽。
* [Zhou 等](https://hexagonmath.org/pdf/2612.01454v1#page=25) 的原文无窗定理强在双侧偏差与 $3/8$。本稿第 5 节的截窗是推论。$1/3$ 例外外的固定比例与 $3/8$ 例外外的相对近似是两种不同指标。
* [Yoon, Prop 3.2, (3.3)](https://zenodo.org/api/records/22725473/files/goldbachsurvivalpaper.pdf/content) 的反射等式与 (2) 共有 $G-HH$ 的消去结构，未给以短轴补集估算边际的例外集。第 4.3 节的一条差带不等式也是这条恒等式与半水平筛界的组合。
* 未定位到署名 Lang 的同结论原文。检索截至 2026-12-15，方向包括 Goldbach exceptional set、low representation count、weighted main term、GRH、Lang、$.345$、$.343$、$.519$ 等。这里指已读版本的比较。
