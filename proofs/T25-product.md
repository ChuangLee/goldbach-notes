# T25　对复形的乘法判据

## 1　一个可在约化后使用的引理

对复形可用一个算子表示。取 $T:A\to V/B,\ x\mapsto[x]$，则 $\ker T=A\cap B$，$\operatorname{coker}T=V/(A+B)$。下述引理对任意线性算子适用。对偶的选择决定它能检测哪一种余核。

**[草稿，待独立审稿] 引理（两条乘法恒等式）。** 在域 $k$ 上给定 $T:E\to Q$，选取 $Q^\dagger\subseteq Q^*$ 和 $E^\dagger\subseteq E^*$，使限制转置 $T^\dagger\ell=\ell\circ T$ 将 $Q^\dagger$ 映入 $E^\dagger$。给定 $k$-空间 $W$、子空间 $U_0,U_1$ 和双线性映射 $m:E\times Q^\dagger\to W$。记 $q_i:W\to W/U_i$。假设

1. $x\ne0,\ \ell\ne0$ 时 $m(x,\ell)\ne0$。
2. 有双线性映射 $b:Q\times Q^\dagger\to W/U_0$、$c:E\times E^\dagger\to W/U_1$，对**全部** $x,\ell$ 有
   $$
   q_0m(x,\ell)=b(Tx,\ell),\qquad q_1m(x,\ell)=c(x,T^\dagger\ell).
   $$
3. $U_0\cap U_1=0$。

则 $\ker T=0$ 或 $\ker T^\dagger=0$。取全代数对偶可得单射或满射。取 Hilbert 空间的连续对偶、$T$ 有界，可得单射或稠密像。两种情况下分别以代数余核、约化余核 $Q/\overline{T(E)}$ 计 $h^1$。两维数有限时 $h^0=\max(\chi,0)$。

**有限矩阵的换域条款。** 设 $D$ 为整环，$K$ 为含其分式域的域，$\varphi:D\to k$ 是保幺同态。若一个 $K$ 上的矩形矩阵可经可逆基变换写成 $D$ 上的矩阵 $N$，而 $\varphi(N)$ 在**全对偶**下满足上述三项，则原矩阵在 $K$ 上有最大可能秩。$D=K=k$ 时就是在原域上检验。坐标变换只要求在 $K$ 上可逆。

**证明。** 取 $x\in\ker T,\ \ell\in\ker T^\dagger$。条件 2 将 $m(x,\ell)$ 同时放进 $U_0$ 与 $U_1$。由条件 3 它为零，由条件 1 两个因子至少一个为零。这对所有这样的 $x,\ell$ 都成立，故两核至少一个为零。全对偶中 $\ker T^\dagger=(Q/T(E))^*$，非零向量空间有非零线性泛函。Hilbert 连续对偶中，湮灭子通过 Riesz 表示对应于 $\overline{T(E)}^\perp$。有限维数的公式由 $\chi=h^0-h^1$ 得出。换域时令 $d$ 为行、列数较小者。特殊纤维有一个 $d$ 阶子式非零，对应的 $D$ 中行列式因而非零，在 $K$ 中仍非零。$d=0$ 时结论也成立。∎

**[草稿，待独立审稿] 同一个证明给出的界。** 放宽条件 3，记 $L=U_0\cap U_1$。若两核都非零，则 $\dim\ker T$ 和 $\dim\ker T^\dagger$ 各自至多为 $\dim L$。固定另一核的一个非零向量，条件 1 给出从本核到 $L$ 的单射，即得。两条恒等式可以在原空间上验算，全程无需预知任一核或子式。以下 $U_i$ 只由 Fourier 频率的正负，或由微分在两个坐标片上的正则性决定。

## 2　Coburn 引理与余核约定

**[已知定理+出处]** $0\ne a\in L^\infty(\mathbb T)$ 时，$T_a=P_{\ge0}M_a|_{H^2}$ 与 $T_a^*=T_{\bar a}$ 的核至少一个为零。$a\ne0$ 只要求其非零集有正测度。Karlovych–Shargorodsky 引理 1.1 明写此式，指出它出现在 Coburn 1966 定理 4.1 的证明里。这里用到的 Hardy 边界唯一性是非零 $H^2$ 函数的边值几乎处处非零，常作为 F. & M. Riesz 定理的推论使用。Douglas 命题 7.24 正是用这一条。 [Karlovych–Shargorodsky，§1](https://link.springer.com/article/10.1007/s00020-023-02725-8) · [Douglas，命题 7.24](https://djvu.online/file/d8pUXZ5EEqPTt)

**[草稿，待独立审稿] 逐项代入。** 所有函数空间都取圆周上的边值，积分用归一化弧长。令 $E=Q=H^2$，用 $h=\bar g\in\overline{H^2}$ 表示连续**线性**泛函 $u\mapsto\int uh$。于是 $E^\dagger=Q^\dagger=\overline{H^2}$，$T=T_a$，$T^\dagger h=P_{\le0}(ah)$。最后一式由 $\int P_{\ge0}(af)h=\int af h=\int f P_{\le0}(ah)$ 得到。此约定把通常的共轭线性 Riesz 标识吸收进了 $h$。

1. $W=L^1,\ m(f,h)=afh$。乘积属于 $L^1$。当两因子非零时，边界唯一性使 $fh$ 几乎处处非零，故 $afh$ 在正测度集上非零。
2. 取 $U_0=\bar z\,\overline{H^1}$（严格负频），$U_1=zH^1$（严格正频）。令 $b(y,h)=[yh]_0,\ c(f,v)=[fv]_1$。第一条恒等式用 $(af-P_{\ge0}(af))h\in U_0$，第二条用 $f(ah-P_{\le0}(ah))\in U_1$。两条乘积包含可先乘单侧三角多项式，再用 $L^2\cdot L^2\subset L^1$ 取极限。
3. 同时属于两窗的 $L^1$ 函数一切 Fourier 系数为零。其 Fejér 均值为零且在 $L^1$ 中收敛到原函数，故交为零。引理即给 Coburn 的结论。

上面用到的边界唯一性也可直接核对。对非零 Hardy 函数 $f$ 先除掉原点的零因子 $z^j$，从而设 $f(0)\ne0$，边值模不变。对不经过零点的圆 $|z|=\rho<1$，除去该圆盘中各零点的有限 Blaschke 因子。这些因子边界模为一且在原点模不大于一，对所得无零函数的对数模用调和平均值公式，得 $\int\log|f(\rho e^{it})|\,dm\ge\log|f(0)|$。径向 $L^2$ 范数一致有界，$\log^+u\le u^2$，故 $\int\log^-|f(\rho e^{it})|\,dm$ 也一致有界。由 Fourier 系数知径向函数在 $L^2$ 中趋于边值，可选一列这样的半径使之几乎处处收敛。Fatou 引理给出边值的负对数可积，故其零集测度为零。

写成题目的对时，可以取 $A=H^2_-=(H^2)^\perp,\ B=aH^2$。映射 $f\mapsto af$ 由边界唯一性为单射，故 $\ker T_a\simeq A\cap B$。正频投影将 $L^2/A$ 识别为 $H^2$，将 $(A+B)/A$ 识别为 $\operatorname{ran}T_a$。题目次序 $A=H^2,\ B=aH^2_-$ 则用 $P_{<0}M_a|_{H^2_-}$，反酉 $Jf=\bar z\bar f$ 将它换成 $T_{\bar a}$。闭像时，商掉像与商掉像的闭包一致。

**[草稿，待独立审稿] 原题若处处使用代数余核，有显式反例。** 在 $H^2\simeq\ell^2(\mathbb N_0)$ 上令 $S$ 为单方移位，取 $a=\bar z(1-\bar z)$。则 $T_a=(I-S^*)S^*$。$I-S^*$ 单射，因为平方可和的常序列只有零。$S^*$ 满射且核一维，故 $\dim\ker T_a=1$，像为 $(I-S^*)H^2$。此像稠密，因为 $I-S$ 单射。它为真子空间，因为 $y_j=1/(j+1)$ 属于 $\ell^2$，而 $x_j-x_{j+1}=y_j$ 将迫使 $x_0-x_{N+1}=\sum_{j=0}^N1/(j+1)$ 发散。因此代数余核也非零。对题目次序换成共轭符号即可。∎

## 3　任意域上射影直线的线丛

**[已知定理+出处]** 在 $\mathbf P^1_k$ 上，$\mathcal O(n)$ 的 $h^0,h^1$ 分别为 $(n+1)_+,(-n-1)_+$，记 $a_+=\max(a,0)$。两个标准仿射片及其交均仿射，其 Čech 复形计算线丛上同调。任一线丛在两片上都平凡（$k[z]$ 为 PID），过渡函数是 Laurent 环的单位 $u z^n$，吸收 $u\in k^\times$ 即得这些 $\mathcal O(n)$。 [Stacks Project，引理 30.8.1](https://stacks.math.columbia.edu/tag/01XS)

**[草稿，待独立审稿] 逐项代入。** 取 $V=k[z,z^{-1}],\ A=k[z],\ B=z^n k[z^{-1}],\ E=A,\ Q=V/B$，令 $T$ 为取商映射。固定配对 $\langle v,h\rangle=[z^{-1}]vh$，也就是 $vh\,dz$ 的留数系数。$Q$ 的基是 $z^j,\ j>n$ 的像，故其**全代数对偶**为 $Q^\dagger=z^{-n-2}k[[z^{-1}]]$。同理 $E^\dagger=z^{-1}k[[z^{-1}]]$，$T^\dagger h=h_{<0}$，即删去 $h$ 的所有非负次项。

1. 令 $W=k((z^{-1}))$，$m(f,h)=fh$。Laurent 级数域内两个非零元素之积非零。
2. 令 $U_0=z^{-2}k[[z^{-1}]]$，$U_1=k[z]$。公式 $b([v],h)=[vh]_0$ 与代表无关，因为 $Bh\subset U_0$。令 $c(f,v)=[fv]_1$。由于 $h-h_{<0}$ 是多项式，有 $[fh]_1=[fT^\dagger h]_1$。
3. 两窗的指数分别至多 $-2$、至少 $0$，交为零。引理给出消没。直接数交里 $0\le j\le n$ 及商里 $n<j<0$ 的基，得到上述两维数及 $\chi=n+1$，包括 $n=-1$ 时双消没。

在核上，$h$ 成了次数 $\le -n-2$ 的多项式，正是 $\mathcal O(-n-2)=K\otimes\mathcal O(-n)$ 的截面。在微分 $fh\,dz$ 中，$U_1$ 表示在有限处正则，$U_0$ 表示在无穷远正则，因为 $d z=-z^2 d(z^{-1})$。这就逐项给出了题中 Serre 对偶证明的留数模型。

## 4　互异点求值、Vandermonde、BCH 与 Reed–Solomon

**[草稿，待独立审稿] 同一对微分窗。** 在任意域 $k$ 取有限互异节点集 $D_0\subset k$，$r=|D_0|$，$s\ge1$。取 $E=k[z]_{<s},\ Q=k^{D_0}$，$T$ 为求值。用标准坐标取全对偶。若 $\ell=(\ell_x)$，则 $T^\dagger\ell=(\eta_j)_{0\le j<s}$，其中 $\eta_j=\sum_x\ell_x x^j$。

1. 在 $W=k((z^{-1}))$ 中取
   $$
   G_\ell(z)=\sum_{x\in D_0}\frac{\ell_x}{z-x},\qquad m(f,\ell)=fG_\ell.
   $$
   $\ell_x$ 是有理函数 $G_\ell$ 在 $x$ 的简单极点系数。若有一个系数非零，$G_\ell$ 就非零。故域中的该乘法满足条件 1。
2. 沿用 §3 两窗，对调编号，取 $U_0=k[z],\ U_1=z^{-2}k[[z^{-1}]]$。第一条恒等式是
   $$
   [fG_\ell]_0=\left[\sum_x\frac{f(x)\ell_x}{z-x}\right]_0,
   $$
   因为 $(f(z)-f(x))/(z-x)$ 是多项式。第二条是
   $$
   [fG_\ell]_1=\left[f\sum_{j=0}^{s-1}\eta_jz^{-j-1}\right]_1 .
   $$
   事实上 $1/(z-x)=\sum_{j\ge0}x^jz^{-j-1}$，截短的余项从 $z^{-s-1}$ 开始，而 $\deg f\le s-1$。两式右边分别就是 $b(Tf,\ell),c(f,T^\dagger\ell)$。
3. 两窗交为零，故求值矩阵秩为 $\min(r,s)$。$s=0$ 或 $r=0$ 时最大秩为零，直接成立。

**[草稿，待独立审稿] 与 §3 的直接识别。** 把这些节点视作 $\mathbf P^1$ 上的有效除子 $\Delta=\sum_{x\in D_0}[x]$。在有限坐标片取平凡化，限制列
$$
0\longrightarrow\mathcal O(s-1)(-\Delta)\longrightarrow\mathcal O(s-1)
\longrightarrow\mathcal O(s-1)|_\Delta\longrightarrow0
$$
的截面映射就是 $T$。左端是消去各节点的截面，因节点互异，局部以 $z-x$ 生成其理想。由 §3，$H^1(\mathcal O(s-1))=0$。长正合列就把 $\ker T,\operatorname{coker}T$ 分别识别为左端的 $H^0,H^1$。又因 $\prod_x(z-x)$ 的除子为 $\Delta-r[\infty]$，左端同构于 $\mathcal O(s-1-r)$。因此第三例与第二例可以取到同一个线丛的两群。上述两个模窗恒等式给出了这项识别的有理函数计算。

**[已知定理+出处] Vandermonde 与两个编码推论。** 设 $k$ 含本原 $M$ 次单位根 $\zeta$（需要时先扩域）。取 $F_{u,v}=\zeta^{uv}$。对行 $u=a+jd,\ 0\le j<s\le M,\ (d,M)=1$ 和任意列集 $S$，第 $v$ 列带非零因子 $\zeta^{av}$，除去后矩阵是节点 $\zeta^{dv},v\in S$ 的求值矩阵之转置。节点互异，§4 适用。列为等差列时转置即可。一般 $F[R,S]$ 所表示的对为 $k^{R^c},Fk^S$（坐标子空间均以零延拓）。核是支撑在 $S$ 且变换在 $R$ 上为零的向量，余核为 $k^R/\operatorname{im}F[R,S]$。$F$ 的可逆性来自字符正交。在矩形情形 $\chi=|S|-|R|$。

- **BCH 界。** 设长度 $M$ 的循环码在分裂域含有 $\delta-1$ 个上述连续幂作为公零点，$2\le\delta\le M$。若非零码字有 $w<\delta$ 个非零坐标，取前 $w$ 个零点与这 $w$ 列，所得可逆子矩阵会消去非零系数向量，矛盾。故最小距离至少 $\delta$。互素公差可通过更换本原根处理。 [Roos，§1，p. 103](https://w-i-c.org/proceedings/proceedings_SITB1982.pdf#page=105) · [Bose–Ray-Chaudhuri，1960](https://doi.org/10.1016/S0019-9958%2860%2990287-4)
- **Reed–Solomon 为 MDS。** 在 $r$ 个互异节点上求值，$1\le s\le r$。任取 $s$ 个节点都恢复次数 $<s$ 的多项式，故非零码字至多有 $s-1$ 个零。取指定 $s-1$ 个线性因子的积即达到此数，距离恰为 $r-s+1$。这给出长度 $r$、维数 $s$ 的 MDS 码。Reed–Solomon 原文 pp. 300–301 用的是二元扩域上的求值并明写 Vandermonde。 [Reed–Solomon，1960](https://doi.org/10.1137/0108018)

素数阶任意行列的基变换和引理的换域应用见[素数阶证明](T25-specialization.md)。
