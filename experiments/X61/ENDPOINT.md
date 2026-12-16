# N−p 的折线权在极限形状上的绝对收敛

[B] 独立推过，2026-12-16。先看过 X50 的同频绝对正弦估计，推得下述二频办法后回读 X19 的 C、T。X19 的 T 对有限 N 主张指数 2 的 1/100 次幂。这里独立处理先取 N 极限、后逼近折点的量词，极限形状的收敛半径提高到 3/(2√2)。所用前提仅 X50 §3 的普通 BV 主项，§4 的双线性式上界和 §5 的固定内盒容量。

## 结论

沿 X50 取偶数 $N$，$I=(N/4,N/3]$，$X=N/12$，$L=\log N$，$S=2\prod_{q>2}(1-1/(q-1)^2)\prod_{q>2,q\mid N}(q-1)/(q-2)$。记
$$
\langle h\rangle=\frac{L^2}{SX}\sum_{p\in I,\ p\ \mathrm{prime}}\mu^2(N-p)h(N-p),\quad G=\langle1_{\mathbb P}\rangle.
$$
令 $n=N-p$ 的 k 枚不同素因子均匀随机排序，$t_i=\log q_i/\log n$。任一无界偶数序列可再取子列使 $G\to g$ 且每一固定 $k\ge2$ 的上式测度在开单纯形上依紧支撑连续函数弱收敛到 $\mu_k$。这是双线性式上界及固定内盒紧性。X50 §5 给 $\mu_k\le4\nu_k$，其中
$$
d\nu_k=\frac{dt_1\dots dt_{k-1}}{k!\prod_i t_i},\qquad \sum t_i=1.
$$
对任意 $f$ 写
$$
D_k f(t)=\sum_{J\subseteq[k]}(-1)^{|J|}f\Big(1-2\sum_{j\in J}t_j\Big),\qquad b_1=D_k(x_+).
$$

**[推过]** 每组极限满足
$$
\boxed{\quad g+\sum_{m\ge1}\int b_1\,d\mu_{2m}=2,\qquad
\sum_{k\ge2} b^k\int |b_1|\,d\mu_k<\infty\quad(1\le b<3/(2\sqrt2)).\quad}
$$
因此 X19 固定层形式 (B) 可直接按子列证明。$D_2(x_+)=2\min(t_1,t_2)$，$D_4(x_+)\le0$，奇数 $k\ge3$ 逐行值为零。X19 的 $b_k$ 差因子 2。这里的陈述允许每个固定层先取极限，不声称把有限 N 的全部折线层直接换序。

## 一　先冻结光滑宽度

取光滑 $\chi$，在 $x\le1$ 为零，在 $x\ge2$ 为一。另取光滑紧支撑 $\psi$，在 $[-1,1]$ 邻域为一。令
$$
 f_\epsilon(x)=x\chi(x/\epsilon)\psi(x),\qquad 0<\epsilon<1/8.
$$
$D_k f_\epsilon$ 在逐行除数 $d$ 上的权为 $f_\epsilon(1-2\log d/\log n)$。支撑上 $d\le N^{(1-\epsilon)/2}$，固定 $\epsilon$ 后 X50 §3 的平方因子展开和最大端点 BV 给
$$
\langle D_k f_\epsilon\rangle=2+o_\epsilon(1).
$$
左式按每行实际 k 取值。核查主项只需用 $d\le N^{1/8}$ 时 $f_\epsilon(1-2\log d/\log n)=1-2\log d/\log n$，及 X50 §3 累积系数在 $N^{1/8}\le d\le N^{1/2}$ 的任意对数节省。分部求和控制其余光滑过渡。$G$ 的系数正好为 1。

对固定 $\epsilon$，先证全部实际层绝对尾。记 $\widehat f(u)=\int f(x)e^{-iux}dx$，$\sigma_n=\log n/L\in[1/2,1]$。反演且改变量给
$$
D_k f_\epsilon(t)=\frac1{2\pi}\int_{\mathbb R}\sigma_n\widehat f_\epsilon(\sigma_n u)\prod_{i=1}^k 2i\sin(u\log q_i/L)\,du.
$$
核对每个固定 $A$ 以 $O_{A,\epsilon}((1+|u|)^{-A})$ 支配。剥除最大素因子，按 X50 §4 双线性式上界，得
$$
\langle |D_k f_\epsilon|1_{\omega=k}\rangle\ll_{A,\epsilon}
\frac{k^2}{(k-1)!}\int_0^\infty(1+u)^{-A}
\left(\sum_{q\le N}\frac{2\min(1,u\log q/L)}{q-1}\right)^{k-1}du .
$$
括号是 $O(1+\log(1+u))$，由 $\log q/L=1/u$ 分段及 Mertens 得。故任意固定 $b\ge1$ 均可先选 A 足够大，获得按 $b^k$ 加权的一致绝对尾。每个固定层以最小坐标的差分界 $|D_k f_\epsilon|\ll 2^k\min_i t_i$ 付清单纯形边界，费用见 X50 §5。于是
$$
g+\sum_{k\ge2}\int D_k f_\epsilon\,d\mu_k=2. \tag{1}
$$

## 二　放开总和，再取二频均方

要把 (1) 中 $\epsilon$ 送到零，只需在 $\nu_k$ 上估计。下述估计对 $f=f_\epsilon$ 及 $f_0=x_+\psi$ 同时一致。直接求导给
$$
|\widehat f(y)|+|y\widehat f'(y)|\ll (1+|y|)^{-2}.
$$
理由是 $f''$ 与 $(xf)'''$ 的总变差范数一致有界，在 $x\asymp\epsilon$ 的区间导数至多 $O(1/\epsilon)$，极限处允许原子。

径向变量 $s=\sum x_i$，$x_i=st_i$。则 $\prod_i dx_i/x_i=ds/s\,\prod_{i<k}dt_i/(\prod_i t_i)$。把单纯形积分乘 $\log2$ 等于在 $1\le s\le2$ 上积分。此时
$$
D_k f(t)=\frac1{2\pi}\int_{\mathbb R} s\widehat f(su)\prod_i2i\sin(ux_i)\,du.
$$
对 $U=1,2,4,\dots$，令 $T_U(r,x)$ 为上式只取 $u\in[U,2U]$ 且把核中 $s$ 换成外部参数 $r\in[1,2]$ 后的积分。负频率共轭，低频 $[0,1]$ 同 $U=1$ 独立估计。由一维 Sobolev，
$$
|T_U(s,x)|^2\ll\int_1^2(|T_U(r,x)|^2+|\partial_r T_U(r,x)|^2)\,dr.
$$
两种核都 $\ll U^{-2}$，且乘积正弦中已无 r。

设 $w(x)=\min(1,Ux)$，$W=\prod_i w(x_i)$，$z=\sqrt2 b$，$c=b^2/z$。对所有 k、x 一起用 Cauchy，首平方因子取权 $z^k W$，另一平方因子取 $c^k/W$。分别放开总和限制至 $0<x_i\le2$。此举在平方和 Sobolev 之后，故不破坏二频的符号。首因子平方至多
$$
\sum_{k\ge0}\frac{z^k}{k!}\left(\int_0^2 w(x)\frac{dx}{x}\right)^k\ll_b U^z .
$$
次因子平方在固定 r 展开，正弦乘积以
$$
B(u,v)=\int_0^2 \frac{4\sin(ux)\sin(vx)}{w(x)}\frac{dx}{x}
=2\log\frac{U}{1+|u-v|}+O(1)
$$
计入。最后等式以 $x<1/U$ 的有界费用和 $2\cos((u-v)x)-2\cos((u+v)x)$ 得到，按 $|u-v|x=1$ 分段积分。每个固定 U 的交换求和积分绝对可行，先用绝对正弦积在 $dx/(xw)$ 下可积即得。把非负平方扩至所有 $k\ge0$ 后，二频取和为 $\exp(cB)$。若仅取 $k\ge2$，也可直接以 $\exp(c|B|)$ 支配。因此次因子平方
$$
\ll_b U^{-4}\iint_{[U,2U]^2}\left(\frac{U}{1+|u-v|}\right)^{2c}du\,dv
\ll_b U^{2c-3},
$$
因 $2c>1$。低频将 $w$ 固定为 $\min(1,x)$，两个因子有界。故
$$
\sum_{k\ge2} b^k\int |D_k f|\,d\nu_k
\ll_b 1+\sum_{U=2^j,j\ge0} U^{(2\sqrt2 b-3)/2}<\infty.
$$
为证 $f_\epsilon\to f_0$ 在这同一范数收敛，先固定更大的 $b'<3/(2\sqrt2)$ 去掉一致小的高层尾，再对固定 k 用最小坐标差分界与支配收敛。代回 (1) 得所述公式。

## 三　可替换的核

若改取 $f(x)=x_+^\alpha\psi(x)$，$\alpha>0$，上述两种 Fourier 核界相应为 $O((1+|y|)^{-1-\alpha})$。可用 $x\asymp 2^{-j}$ 的光滑分解，先按 $x\le1/|y|$ 绝对积分，其余各段分部积分 $m>1+\alpha$ 次。平滑截断层一致。BV 主项以 $f(1)$ 和 $f'(1)$ 给出，具体在 $d\le N^{1/8}$ 把权在 1 处 Taylor 展开至一次，卷积主项的剩余按分部求和及 X50 §3 的有号对数矩控制。更直接可引入 $\epsilon$ 固定后的权，按 $\log d$ 先在 $d\le\exp(L^{1/4})$ 展开至三次，四次余项按 $\sum_{d\le\exp(L^{1/4})}1/\varphi(d)\ll L^{1/4}$ 绝对求和为 $O(L^{-11/4})$，余段用 X50 §3 的卷积截断在 $\exp(L^{1/4})$ 的任意对数节省。于是
$$
g+\sum_{k\ge2}\int D_k(x_+^\alpha)\,d\mu_k=2\alpha,
\qquad 1\le b<\frac{1+2\alpha}{2\sqrt2},\quad \alpha>\sqrt2-\frac12 .
$$
这是连续阶数的极限恒等式。
**非中心折点也有同一半径。** 对 $0\le a<1$ 使用 $(x-a)_+^\alpha$，把光滑截止和 $\psi$ 一并平移。将 $e^{-iasu}$ 拆成 $\prod_i e^{-iax_i u}$，置于正弦那一侧，继续仅对余下核的参数 r 用 Sobolev。此时双频核为
$$
B_a(u,v)=\int_0^2\frac{4\sin(ux)\sin(vx)e^{-ia(u-v)x}}{w(x)}\frac{dx}{x}.
$$
其实部等于 $2\log(U/(1+|u-v|))+O_a(1)$，因两枚低频为 $(1\pm a)(u-v)$，两枚高频为 $u+v\pm a(u-v)\asymp U$。虚部有界，可在 $[1/U,2]$ 上用四个正弦积分。故仍有相同上界。等式右边改成 $2\alpha(1-a)^{\alpha-1}$，g 的系数改成 $(1-a)^\alpha$。主项 Taylor 展开位置 1 与折点固定分离，取 $N$ 足够大即可。
