# [B] X51 · 同一条极限整函数给出高斯和 Laguerre 权的 Chebyshev 边缘

[推过] 独立迁移。[limit-review-envelope.md](limit-review-envelope.md) 以 $\mathcal A g(d)=\int\operatorname{Ai}(y+d)g(y)dy$ 定义
$\mathcal B=\{g\in L^\infty(\mathbb R,\mathbb R):\operatorname{supp}\mathcal A g\subset[0,\infty)\}$。记
$$
 F(t)=\max_{\|g\|_\infty\le1,\ g\in\mathcal B}|g(t)|
     =
 \begin{cases}1&t\le\beta,\\ h(t)&t>\beta.\end{cases}
$$
$h$ 是那一稿的唯一右侧极值整函数。下面把 Poisson 容量恢复的整条临界曲线变为两个经典加权逼近问题的实轴点评估极限。

## 1　高斯权的结论

在 $\mathbb R$ 上取 $W(x)=e^{-x^2/2}$。任意 $n\ge1$，记
$$
 D_n(x)=\max\{|W(x)p(x)|:\deg p\le n,\ \|Wp\|_\infty\le1\}.
$$
多项式取实系数。$T_n$ 是 $n$ 次正首项加权 Chebyshev 多项式，归一化 $\|WT_n\|_\infty=1$，即在此单位球内使首项系数最大。令
$$
 R_n=\max\{x\in\mathbb R:D_n(x)=1\},\quad
 A_n=\sqrt{2n+1},\quad B_n=(2A_n)^{1/3}.
$$
则
$$
 \boxed{
 \begin{aligned}
 D_n(A_n+t/B_n)&\longrightarrow F(t),\\
 (WT_n)(A_n+z/B_n)&\longrightarrow h(z),\\
 R_n&=A_n+\beta/B_n+o(B_n^{-1}).
 \end{aligned}} \tag{1}
$$
第一式对紧实区间一致，第二式在复平面上局部一致。$R_n$ 同时是 $WT_n$ 的最右取范点和所有次数至 $n$ 的加权多项式所需的最小对称取范区间的右端点。还得到
$$
 \boxed{a'_1<\beta<0} \tag{2}
$$
其中 $a'_1\approx-1.01879$ 为 Airy 导数最靠右的实根。可同样取 $A_n=\sqrt{2n}$、$B_n=\sqrt2\,n^{1/6}$，不改变极限与第二项。

## 2　最大模和正规族

记 $a=\sqrt{2n}$，在 $\mathbb C\setminus[-a,a]$ 取 $\sqrt{\zeta^2-a^2}\sim\zeta$ 的支，令
$$
 G(z)=\int_a^z\sqrt{\zeta^2-a^2}\,d\zeta .
$$
沿整圈的增量为 $\pm2\pi i n$，由无穷远展开 $\sqrt{\zeta^2-a^2}=\zeta-n/\zeta+O_n(\zeta^{-3})$ 可见。因此 $e^G$ 单值。割线两侧 $\operatorname{Re}G=0$，且 $(Wp)e^G$ 在无穷远可去。若 $\deg p\le n,\ \|Wp\|_\infty\le1$，最大模给
$$
 |(Wp)(z)|\le \exp(-\operatorname{Re}G(z)). \tag{3}
$$
特别地在实 $x>a$ 严格小于 1。在右端尺度 $x=A_n+z/B_n$ 上，$\operatorname{Re}G(x)$ 局部一致趋 $\tfrac23\operatorname{Re}(z^{3/2})$，取负轴割线的主支并在两侧按实部延续。这由 $B_n^3=2A_n$、$B_n(A_n-a)\to0$ 和被积函数在 $\zeta=a+s/B_n$ 时的分解
$$
 B_n^{-1}\sqrt{\zeta^2-a^2}
     =\sqrt{s}\,\sqrt{2a/B_n^3+s/B_n^4}
$$
沿直线积分得到。故所有上述缩放的加权多项式构成复正规族。对实 $t>0$ 有
$$
 \limsup_n D_n(A_n+t/B_n)\le e^{-2t^{3/2}/3}. \tag{4}
$$

## 3　由谐振子到半轴谱

在新实变量 $u=B_n(x-A_n)$ 下置 $\epsilon=B_n^{-4}$，
$$
 L_\epsilon=-\partial_u^2+u+\epsilon u^2,\qquad L_0=-\partial_u^2+u .
$$
算子按 $L^2(\mathbb R)$ 自伴实现。由谐振子的 Hermite 基，$L_\epsilon$ 的非正谱子空间恰是
$$
 \left\{f_n(u)=e^{-(A_n+u/B_n)^2/2}p(A_n+u/B_n):\deg p\le n\right\}. \tag{5}
$$
确实，$-\partial_x^2+x^2-(2n+1)$ 除 $B_n^2$ 后恰为 $L_\epsilon$，第 $j$ 个 Hermite 函数的相应本征值为 $2(j-n)/B_n^2$。由前稿 (4)，$\mathcal A L_0\mathcal A$ 是乘以 $-d$，即 $L_0$ 的非正谱条件与 $\mathcal B$ 的谱支撑同向。

只需下述光滑乘子估计。任意固定 $g\in\mathcal S(\mathbb R)$、$\chi\in C_c^\infty(\mathbb R)$，
$$
 \|(\chi(L_\epsilon)-\chi(L_0))g\|_2\ll_{\chi,g}\epsilon. \tag{6}
$$
由 $\mathcal A e^{ivL_0}g=e^{-ivd}\mathcal A g$，$\|u^2e^{ivL_0}g\|_2$ 至多是 $O_g((1+|v|)^4)$，因为在 $d$ 上作用 $(\partial_d^2-d)^2$。这些向量对每个 $v$ 都在 Schwartz 空间，故 Duhamel 公式给
$$
 \|(e^{isL_\epsilon}-e^{isL_0})g\|_2
 \le \epsilon\int_0^{|s|}\|u^2 e^{i\operatorname{sgn}(s)v L_0}g\|_2\,dv
 \ll_g\epsilon(1+|s|)^5.
$$
再以快速衰减的 $\widehat\chi$ 积分即得 (6)。已有 [Bornemann，Theorem 1.3 与 p.10 的 Hermite 实例](https://arxiv.org/pdf/1104.0153#page=10) 以强算子收敛得到 Airy 投影核。这里给出光滑截断在固定测试函数上的速度，以便控制实轴一致范数。

### 3.1　任一有界极限均有半轴谱支撑

取 (5) 中 $\|f_n\|_\infty\le1$，沿子列使其复局部一致趋 $f$。因
$\langle L_\epsilon f_n,f_n\rangle\le0$，势 $u+\epsilon u^2$ 在全轴至少为 $-1/(4\epsilon)$，在 $[-2/\epsilon,1/\epsilon]$ 外至少为 $2/\epsilon$。故外部的平方质量由内部控制，$\|f_n\|_2\ll\epsilon^{-1/2}$。

任意 $\phi\in C_c^\infty((-\infty,0))$，取 $g=\mathcal A\phi$，并令 $\chi$ 为实光滑紧支撑于正能量且在 $-\operatorname{supp}\phi$ 上为一。则 $\chi(L_0)g=g$，$\chi(L_\epsilon)f_n=0$。由 (6)，
$$
 |\langle f_n,g\rangle|\le\|f_n\|_2\|(I-\chi(L_\epsilon))g\|_2
         \ll_g\epsilon^{1/2}\to0 .
$$
实轴有 $|f_n|\le1$ 且 $g$ 可积，故 $\langle\mathcal A f,\phi\rangle=0$，即 $f\in\mathcal B$。这给出 (1) 第一式的上极限，亦允许实 $t_n\to t$。

### 3.2　任一光滑谱包都能被一致逼近

反向取 $g=\mathcal A\phi$，其中 $\phi\in C_c^\infty((0,\infty))$ 为实函数。选实 $\chi$ 光滑紧支于负能量，在 $-\operatorname{supp}\phi$ 上为 1。令 $g_n=\chi(L_\epsilon)g$，它属于 (5)。用 (6) 分别作用于 $\chi(s)$ 和 $s\chi(s)$，并用 $(L_\epsilon-L_0)g=\epsilon u^2g$，得到对 $r_n=g_n-g$，
$$
 \|r_n\|_2+\|L_\epsilon r_n\|_2\ll_g\epsilon.
$$
势下界给 $\|r_n'\|_2^2\le\|L_\epsilon r_n\|_2\|r_n\|_2+\|r_n\|_2^2/(4\epsilon)\ll_g\epsilon$，所以
$$
 \|g_n-g\|_\infty^2\le2\|r_n\|_2\|r_n'\|_2\ll_g\epsilon^{3/2}. \tag{7}
$$
前稿第 2.2 节已证 $F(t)$ 的全实轴点评估可限于 $\mathcal B\cap\mathcal S$ 取上确界。此时其 Airy 变换为支于 $[0,\infty)$ 的 Schwartz 函数，截去近零段和远尾使它变为上述 $\phi$，$L^1$ 损失可任意小，故原函数的一致损失也任意小。再由 (7) 并按实际范数归一化，得所需下极限。实 $t_n\to t$ 的情况相同，这就给出紧集一致收敛。

## 4　从点评估到整条 Chebyshev 边界

由 (4) 和第一式，$F(t)<1$ 对所有 $t>0$，故 $\beta\le0$。若 $\beta=0$，前稿给 $1-F(t)=O(t^2)$ 当 $t\downarrow0$；而 (4) 要求 $1-F(t)\ge1-e^{-2t^{3/2}/3}\sim2t^{3/2}/3$，矛盾。结合前稿给出的严格下界，得 (2)。

回顾加权交错性。正权趋零且乘任意多项式也趋零，归一化极值存在，$WT_n$ 在 $n+1$ 个升序点交错取 $\pm1$。若取范集的正负符号顺序变换少于 $n$ 次，可在每次变号的间隔放一实根，得次数 $\le n-1$ 且与 $T_n$ 在所有取范点同号的多项式。减去其充分小的正倍数后范数严格变小，首项不变，矛盾。上述取范集在有界区间且孤立有限。末点符号必为正，因为 $n$ 个根均在交错点之间，且首项为正。首项系数的插值公式各权交错，故交错解唯一。在最后交错点 $r_n$ 的右边，Lagrange 插值各项权的符号也恰好交错，故
$$
 D_n(x)=(WT_n)(x),\qquad x\ge r_n . \tag{8}
$$
高斯情形 $(WT_n)'=W(T_n'-xT_n)$，至多 $n+1$ 个实根，故交错点正好是全部取范点，$r_n=R_n$。

由 (3)，$R_n\le\sqrt{2n}$，于是 $t>0$ 时 (8) 与 (1) 第一式给 $(WT_n)(A_n+t/B_n)\to h(t)$。由第 2 节正规性和恒等定理，整个序列在 $\mathbb C$ 上局部一致趋 $h$。令 $u_n=B_n(R_n-A_n)$，已知 $\limsup u_n\le0$。若沿子列有 $u_n\to u>\beta$，则 $D_n(R_n)=1$ 与 $F(u)<1$ 矛盾。若沿子列有 $u_n\le\beta-\delta$，选固定 $t\in(\beta-\delta,\beta)$ 使 $h(t)<1$，则此处 (8) 将迫 $h(t)=F(t)=1$，也矛盾。这证明 (1) 的余项。由对称性 $[-R_n,R_n]$ 为所需的最小对称取范区间。

## 5　Laguerre 权及可变的幂

在 $[0,\infty)$ 取 $W_\alpha(y)=y^\alpha e^{-y}$，允许 $\alpha=\alpha_m\ge0$ 且 $\alpha_m=o(m^{1/3})$。$\alpha=0$ 时取 $0^0=1$。同样定义点评估 $D_{m,\alpha}$、归一化正首项 Chebyshev 多项式 $T_{m,\alpha}$ 和最右取范点 $R_{m,\alpha}$。令 $a=2m$，$c=a^{1/3}$。则
$$
 \boxed{
 \begin{aligned}
 D_{m,\alpha}(a+ct)&\longrightarrow F(t),\\
 (W_\alpha T_{m,\alpha})(a+cz)&\longrightarrow h(z),\\
 R_{m,\alpha}&=a+c\beta+o(c).
 \end{aligned}} \tag{9}
$$
前两式分别在实、复紧集上一致。非整数 $\alpha$ 时只在 $\operatorname{Re}(a+cz)>0$ 使用正实支，其域最终包含任意固定紧集。

先取 $\alpha=0$。由唯一性，$T_{2m}$ 是偶多项式。写 $y=x^2/2$，则 $(WT_{2m})(x)=(W_0T_{m,0})(y)$，由首项最大化即可。实轴点评估有上界 $D_{m,0}(y)\le D_{2m}(\sqrt{2y})$；不能仅由偶多项式的包含关系反推下界。为此取第 3.2 节的任一紧支光滑谱包 $g$，在 $n=2m$ 取得 (5) 的 $g_n$。在原始 $x$ 坐标，将两项相加
$$
 g_n(B_n(x-A_n))+g_n(B_n(-x-A_n)).
$$
这是偶的高斯加权多项式。$x\ge0$ 时第二项一致趋零，因为 $g_n\to g$ 实轴一致，且 $g$ 为 Schwartz。故其全轴范数至多 $\|g\|_\infty+o(1)$，右端极限仍为 $g$。因 $B_n(\sqrt{2(a+ct)}-A_n)\to t$，得第一式下界，复渐近则直接由偶次 Chebyshev 结论得到。

下面设 $\ell=\lceil\alpha\rceil$。若 $\|W_\alpha p\|_\infty\le1$，则
$$
 q(y)=a^{\alpha-\ell}y^\ell p(y),\qquad
 W_0q(y)=(y/a)^{\ell-\alpha}W_\alpha p(y),\qquad \deg q\le m+\ell .
$$
由高斯 (3) 和偶变换，$W_0q$ 的范数必在 $[0,2(m+\ell)]$ 上取到，故 $\|W_0q\|_\infty\le(1+\ell/m)^{\ell-\alpha}=1+o(1)$。而 $2(m+\ell)=a+o(c)$，且在 $y=a+cz$ 处倍率局部一致趋 1。这给出点评估上界和复正规性。又当 $y\ge2(m+\ell)$，
$$
 |W_\alpha p(y)|\le
 (1+\ell/m)^{\ell-\alpha}
 \exp\left(-\int_{2(m+\ell)}^y\sqrt{1-\frac{2(m+\ell)}{v}}\,dv\right).
$$
这里已用 $(y/a)^{\alpha-\ell}\le1$。于是任意固定 $\delta>0$ 时，充分大 $m$ 上 $y\ge a+\delta c$ 均不能取范。

反向取 $\|W_0p\|_\infty\le1$，用 $a^{-\alpha}p$ 作候选。在 $y\le a$ 范数至多 1。$y\ge a$ 时由高斯 (3)，加权绝对值至多
$$
 \exp\left(\alpha\log(y/a)-\int_a^y\sqrt{1-a/v}\,dv\right).
$$
指数的最大点满足 $y(y-a)=\alpha^2$，因而上界至多 $\exp(\alpha^3/a^2)=1+o(1)$。在 $y=a+ct$ 的倍率 $(y/a)^\alpha\to1$，得 (9) 第一句。

$W_\alpha$ 在 $(0,\infty)$ 为正，$\alpha>0$ 时原点永远不取正范数，故交错论证不变。$\alpha=0$ 时原点允许作左交错点。$\alpha>0$ 时导数的多项式因子为 $yp'+(\alpha-y)p$，次数 $m+1$；$\alpha=0$ 时为 $p'-p$，次数 $m$。因此所有取范点恰为 $m+1$ 个交错点。用第 4 节相同的右侧插值、复正规族、最右点夹逼即可证 (9)。

## 6　零点、临界点和比较范围

(1)、(9) 还给每个固定序号的最右零点和临界点：把各自右端变量缩到 $z$ 坐标，依次趋 $h$ 和 $h'$ 对应的从右向左的实单根。事实上，加权多项式的全部零点在相邻交错点之间，内部临界点恰为交错点，最右临界点已知趋 $\beta$，在其左边任意固定多个极值点处再由局部一致收敛、导数收敛和单根稳定性逐个确认。Laguerre 的 $\alpha=0$ 情形不把左端点当内部临界点。

[参考对照](limit-review-survey.json)。[Lubinsky 的综述，Theorems 6.2–6.5](https://arxiv.org/pdf/math/0701099#page=42) 给出 Mhaskar–Rakhmanov–Saff 取范区间、区间外 $3/2$ 指数衰减和向内移动 $n^{-2/3}$ 相对尺度时容许常数倍的估计。[Saff 工作综述 p.12](https://lubinsky.math.gatech.edu/Research%20papers/SaffResearchSurveyrevisedVn3June15.pdf#page=12) 中的极值多项式结果是割线外固定紧集上的 $n$ 次根尺度和零点分布。这里需要尺度随 $n$ 移动的整条一致范数极限，且向内缩到最小取范区间时常数仍为 1。Hilbert 投影的强收敛与这一点值极值问题之间的步骤见 §3。以上比较针对实际核对的命题。

