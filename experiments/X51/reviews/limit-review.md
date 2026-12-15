# [B] X51 · 临界窗的独立复核、严格下降与精确满翻截止

[推过] 复核主机提出的 Airy 测度极限。这里先把离散修补改到高频一侧，只需一个半轴逆。用光滑测试函数取下极限，在整个整数轴上一次消去另一个转折点。再用同一个热核往相反方向移动，把极限等于一提升到逐个有限表的恰好满翻。基础定义和正反向估计见 [graph-review-airy.md](graph-review-airy.md)。这里 $J_r(2\lambda)$ 表示整数阶 Bessel 函数，截断长度单写 $J$。

## 1　结论

令 $\lambda\to\infty$、$w=\lambda^{1/3}$，$J=\infty$ 或任意整数 $J\ge\lceil\lambda^2\rceil$。表的每格满足 $0\le b_j\le h_j=\lambda^j/j!$，给定从第 0 至第 $k$ 阶的全部幂矩。$\delta_{k,J}$ 是所有前矩相同的表对之间零格差的最大绝对值。对实数 $t$ 定义

$$
 F(t)=\min_{\mu}\|\mu\|_{\mathrm{TV}},\qquad
 \int_{[0,\infty)}\operatorname{Ai}(u-x)\,d\mu(x)
     =\operatorname{Ai}(u)\quad(u>t). \tag{1}
$$

$\mu$ 遍历有限实有号 Borel 测度，容许原点质量。最小值存在，因为 $\mu=\delta_0$ 可行，且对定值 $u$，被积函数是半轴上的 $C_0$ 函数，单位球弱星紧。等式也自动延续到 $u=t$。

**临界极限。** 对任意整数列 $k\ge0$，若 $(k-2\lambda)/w\to t\in\mathbb R$，则

$$
 \delta_{k,J}\longrightarrow F(t). \tag{2}
$$

收敛对紧 $t$ 区间一致，$F$ 局部 Lipschitz，且在整个实轴上

$$
 F(t)\asymp\exp\left(-\tfrac23(t_+)^{3/2}\right). \tag{3}
$$

有有限常数 $\beta$，满足

* $F(t)=1$ 对且仅对 $t\le\beta$ 成立。$\beta>a'_1=-1.01879297\ldots$，$a'_1$ 是离零最近的 Airy 导数负根。
* 对 $t\ge\beta$，$F(t)$ 严格下降，始终为正。
* 更强地，令 $k_{\rm flip}(\lambda,J)=\max\{k\ge0:\delta_{k,J}=1\}$。对充分大 $\lambda$ 集合非空且有上界，且
  $$
   k_{\rm flip}(\lambda,J)=2\lambda+\beta w+o(w).
  $$
  因此每个固定 $t<\beta$ 的有限表最终可以**恰好**取到零格 $0,1$。在 $k=2\lambda+\beta w+o(w)$ 的等号边缘，仅由本结论不能判断逐个 $k$ 是否满翻。
* 每个固定 $0<\rho<1$ 有唯一 $t_\rho$ 满足 $F(t_\rho)=\rho$，满足 $\delta_{k,J}\le\rho$ 的最小 $k$ 为 $2\lambda+t_\rho w+o(w)$。

本稿未给 $\beta$ 或 $t_\rho$ 的封闭式。$\delta$ 是直径，允许取各纤维中点时一致最坏误差为 $\delta/2$。

## 2　离散写法与两个连续算子

以 $e_j$ 表示整数格单位向量，$P_-,P_+$ 分别保留 $j<0$、$j\ge0$。令 $U$ 是卷积矩阵 $U_{rj}=J_{r-j}(2\lambda)$。因生成函数 $e^{\lambda(z-1/z)}$ 在单位圆模长为 1，$U$ 在 $\ell^2(\mathbb Z)$ 上酉。由前稿 §2 的下降阶乘变换，

$$
 \delta_{k,\infty}=
 \min\big\{\|e_0-a\|_1:a\in\ell^1(\mathbb Z,\mathbb R),
 \ P_- a=0,\ (Ua)_r=0\text{ 对 }r>k\big\}. \tag{4}
$$

确实，符合支撑条件的 $a$ 的生成函数恰为 $e^{-\lambda z}P(z)$，$\deg P\le k$。常数 $c=P(0)$ 自由，固定 $c$ 的最优值为 $|1-c|+|c|E_{k,\infty}$，$E$ 是前稿固定 $p(0)=1$ 的正格损失，故最小值为 $\min(1,E)$。有限维上取到最小值，并有 $\|a\|_1\le2$。$c$ 未预先固定在 1。

临界区有限与无限表的差为 $o(1)$，一致于紧 $t$。取有限表最优解，对应损失为 $\sum_{j=0}^J h_j|1_{\{0\}}(j)-p(j)|\le1$，其中 $p$ 为实多项式，$\deg p\le k$。因 $k/\lambda\to2<e$，前 $k+1$ 格 $h_j\ge1$，故 $|p(j)|\le2$。Newton 插值给所有整数 $j\ge0$ 上 $|p(j)|\le2\cdot3^j$。补回尾格的代价至多 $2\sum_{j>J}(3\lambda)^j/j!=o(1)$。这一步只够比较极限，恰好满翻另在第 8 节修补。

取 Fourier 变换 $\widehat f(\xi)=\int e^{-i\xi x}f(x)\,dx$，写

$$
 (Vf)(u)=\int_{\mathbb R}\operatorname{Ai}(u-x)f(x)\,dx .
$$

由 [Airy 积分式](https://dlmf.nist.gov/9.5.E1)，$V$ 是乘子 $e^{i\xi^3/3}$，在 $L^2(\mathbb R)$ 上酉，且 $V,V^*$ 为 Schwartz 空间的连续同构。对有限测度，积分按逐点有界连续函数理解，和分布定义相符。任意 $a>0$ 时，

$$
 \operatorname{Ai}(s)=\frac1{2\pi}\int_{\mathbb R}
      \exp\big((a+iv)^3/3-(a+iv)s\big)\,dv . \tag{5}
$$

这是实积分的平移。在两端高度 $R$ 处水平连接线，用 $\exp(-rR^2+O_{a,s}(r))$ 积分，误差为 $O_{a,s}(R^{-2})$。由 (5) 可逐次求导，得到 $|\operatorname{Ai}^{(d)}(s)|\le C_{a,d}e^{-as}$ 对实 $s$ 成立。对 $s$ 在任一固定水平带内，相应上界增加依赖带宽的常数。实轴上 $\operatorname{Ai}\in C_0(\mathbb R)$，这也可由前稿 §6 的两端估计和紧集极限得出。

对 $\epsilon>0$ 置
$$
 W_\epsilon(u,v)
 =\frac{\exp(\epsilon^3/12-\epsilon(u+v)/2-(u-v)^2/(4\epsilon))}
        {\sqrt{4\pi\epsilon}}.
$$
精确恒等式为
$$
 \int_{\mathbb R}e^{-\epsilon x}\operatorname{Ai}(u-x)
                    \operatorname{Ai}(v-x)\,dx=W_\epsilon(u,v). \tag{6}
$$
以 $a=\epsilon/2$ 对两因子各用 (5)，关于 $x$ 作 Parseval，剩下的 Fourier 积分是高斯。特别地 $x\mapsto e^{-\epsilon x}\operatorname{Ai}(u-x)$ 是 Schwartz 函数，其 $V$ 变换为 $W_\epsilon(u,\cdot)$。若 $\nu$ 为支于 $[0,\infty)$ 的有限测度，
$$
 V(e^{-\epsilon x}\nu)(u)
      =\langle V\nu,W_\epsilon(u,\cdot)\rangle. \tag{7}
$$
因此无需将乘子 $e^{-\epsilon x}$ 当作全直线上的有界算子。

## 3　下极限

取 (4) 中最优 $a$。测度 $\mu_\lambda=\sum_{j\ge0}((e_0)_j-a_j)\delta_{j/w}$ 的总变差为 $\delta_{k,\infty}$。沿达到下极限的子列取弱星极限 $\mu$。对任意实 $\phi\in C_c^\infty((t,\infty))$，定义 $u_r=(r-2\lambda)/w$。精确的 Fourier 求和给

$$
 \sum_{r\in\mathbb Z}\phi(u_r)J_{r-j}(2\lambda)
  =\frac1{2\pi}\int \widehat\phi(v)e^{ivj/w}
       \exp\{i2\lambda(\sin(v/w)-v/w)\}\,dv .
$$

括号中的指数因子与 $e^{-iv^3/3}$ 的差至多 $C|v|^5/w^2$。故左边为 $(V^*\phi)(j/w)+O_\phi(w^{-2})$，对所有 $j\in\mathbb Z$ 一致。这个测试把另一个转折带也消掉，尤其允许质量逃向 $+\infty$。充分大时 $\phi(u_r)\ne0$ 强迫 $r>k$。分别作用在 $e_0$ 和 $e_0-a$ 上后取极限，得 $\langle V\mu,\phi\rangle=\langle V\delta_0,\phi\rangle$。两变换均连续，故 (1) 成立。总变差的弱星下半连续性给出
$$
 F(t)\le\liminf\delta_{k,\infty}. \tag{8}
$$

## 4　临界频率上的修补

### 4.1　任意固定低界上的一致间隙

令 $\Delta B_m=B_{m+1}-B_m$，$B_m=J_m(2\lambda)$。对固定 $a>0$ 和固定非负整数 $d$，有
$$
 w^{d+1}|\Delta^d B_m|\le C_{a,d}e^{-a(m-2\lambda)/w}. \tag{9}
$$
若 $(m-2\lambda)/w\to s\in\mathbb R$，则
$$
 w^{d+1}\Delta^d B_m\longrightarrow\operatorname{Ai}^{(d)}(s). \tag{10}
$$
在生成式的系数积分中取 $z=\exp((a+iv)/w)$，$|v|\le\pi w$。指数实部为
$$
 2\lambda\sinh(a/w)\cos(v/w)-ma/w
 \le C_a-a(m-2\lambda)/w-c_a v^2 .
$$
差分因子 $w^d(z^{-1}-1)^d$ 至多 $C_{a,d}(1+|v|)^d$，逐点趋 $(-a-iv)^d$。相位用 $2\lambda\sinh((a+iv)/w)-m(a+iv)/w$ 展开，常数项正是 (5) 中的指数。由支配收敛得 (9)–(10)，包括任一紧 $s$ 区间的一致收敛。

对固定实数 $b$，$Q_b$ 保留 $u_r\ge b$。则存在只依赖 $b$ 的 $q_b<1$，使充分大的 $\lambda$ 满足
$$
 \|Q_b U P_-\|_{2\to2}^2\le q_b. \tag{11}
$$
将格点以 $1/w$ 长的区间等距嵌入 $L^2$，分段常数核是 $wB_{r-j}$，$j<0,\ u_r\ge b$。取输入格 $[j/w,(j+1)/w)$ 与输出格 $[u_r,u_r+1/w)$。由 (9)–(10)，核按 Hilbert–Schmidt 范数收敛到
$$
 1_{u\ge b}\operatorname{Ai}(u-x)1_{x<0}
$$
的积分算子，控制函数可取 $C_{a,b}e^{-a(u-x)}1_{u\ge b-1}1_{x<0}$。极限紧且范数严格小于 1。否则有支于负半轴的单位 $L^2$ 函数 $g$，$Vg$ 在 $u<b$ 为零。由 (5) 的水平带指数界，$\int_{x<0}\operatorname{Ai}(u-x)g(x)dx$ 解析于整个复平面，故恒零，违背酉性。这个证明也给连续半轴投影同一间隙。相应的 Gram 核迹范数收敛已有 [Borodin–Okounkov–Olshanski，Proposition 4.3](https://arxiv.org/pdf/math/9905032#page=27)。

### 4.2　从高频残量回到绝对值和

令 $\chi$ 为固定实光滑切换函数，$0\le\chi\le1$，在 $u\le b$ 为零，在 $u\ge c>b$ 为一。离散算子仍记 $\chi$，第 $r$ 项乘 $\chi(u_r)$。取任意 $\ell^1$ 实序列 $a$，这里允许 $a$ 有负支撑。记
$$
 (Lb)_r=r b_r-\lambda(b_{r-1}+b_{r+1}),\qquad
 \mathcal H_w(b)=\sqrt w\|b\|_2+w^{-1/2}\|Lb\|_2.
$$
下文用 $b$ 表示序列时与切换的左端常数分明。取位置算子 $(Da)_j=ja_j$。由 Bessel 递推，$LU=UD$，所以
$$
 \|U^*b\|_1\ll\mathcal H_w(b) . \tag{12}
$$
具体地，以 $1+(j/w)^2$ 加权作 Cauchy，并用 $DU^*=U^*L$。先在有限支撑上验证，再由闭性推广到 $\mathcal H_w$ 有限的情形。固定 $\lambda$ 时 $L$ 与 $D$ 仅差有界算子。

令 $M=UP_-U^*$。在 $Q_b$ 子空间中解
$$
 f=\chi(Ua+Mf),\qquad C(a)=P_+U^* f . \tag{13}
$$
由 (11)，$\|\chi M Q_b\|\le\|Q_b M Q_b\|\le q_b$，此处取 $\ell^2$ 范数。故 $\|f\|_2\ll_b\|\chi Ua\|_2$。且
$$
 U(a-C(a))=(1-\chi)(Ua+Mf). \tag{14}
$$
所以所有 $u_r\ge c$ 的频率清零，而修补 $C(a)$ 本身支于非负半轴。只要右端残量有有限 $\mathcal H_w$，便有
$$
 \|C(a)\|_1\ll_\chi\mathcal H_w(\chi Ua). \tag{15}
$$

为证此式，设 $v_r=w b_r$。注意
$$
 (L b)_r=u_r v_r-w^2(v_{r-1}-2v_r+v_{r+1}) ,
$$
故 $\mathcal H_w(b)$ 恰是 $v$ 与上式右端各自在计数测度除以 $w$ 下的二范数之和。对 $g=P_-U^*f$ 用 (9) 和 Cauchy，可得对 $d=0,1,2$，
$$
 w^{d+1}|\Delta^d (Ug)_r|
 \le C_a e^{-a u_r}\Big(\sum_{j<0}e^{2aj/w}\Big)^{1/2}\|g\|_2
 \ll_a e^{-a u_r}\sqrt w\,\|f\|_2 .
$$
与 $\chi$ 作差分乘积后仅在 $u_r\ge b-2/w$ 取值，保留同型界。平方求和即得 $\mathcal H_w(\chi M f)\ll_\chi\sqrt w\|f\|_2$。于是 $\mathcal H_w(f)\ll_\chi\mathcal H_w(\chi Ua)$，再用 (12)。这些常数可依赖固定切换的宽度；下文未要求宽度趋零时一致有界。

### 4.3　离散次数方向的局部连续性

对 $(k-2\lambda)/w,(k-h-2\lambda)/w$ 都落在一个固定紧区间、$h$ 为非负整数时，
$$
 0\le\delta_{k-h,\infty}-\delta_{k,\infty}\ll h/w . \tag{16}
$$
取 (4) 最优的 $a$，记 $S e_j=e_{j+1}$。$US^{-h}a$ 无 $r>k-h$ 项。将移出半轴的各项都推回 0，所得
$$
 a'=S^{-h}a+R,\qquad
 R=\sum_{j=0}^{h-1}a_j(e_0-e_{j-h})
$$
满足 $P_-a'=0$ 且 $\|e_0-a'\|_1\le\|e_0-a\|_1$，因为它是映射 $j\mapsto\max(0,j-h)$ 的推前，且 0 不动。取固定切换 $\chi$ 在所给紧区间的左端已经等于 1。对 $l\ge0$，(9) 用到 $d=3$，逐步相减 $B_r-B_{r+l}$，得
$$
 w^{d+1}|\Delta^d(B_r-B_{r+l})|\ll_a e^{-a u_r}l/w,\qquad 0\le d\le2 .
$$
所以 $\mathcal H_w(\chi UR)\ll h/w$。只对 $R$ 用 (13)，$a'-C(R)$ 就满足 (4) 的 $k-h$ 阶条件，证得 (16)。若对 $a'$ 整体修补，$\chi US^{-h}a$ 在切换带内未必小。这个区别决定了平移的价格。

## 5　上极限

固定 $t$，取 (1) 任一可行 $\mu$，令 $\nu=\delta_0-\mu$。则 $V\nu$ 有界连续，支于 $(-\infty,t]$。固定 $\eta>0$，取 $\chi$ 在 $u\le t+\eta$ 为 0，在 $u\ge t+2\eta$ 为 1。令
$$
 G_\epsilon=V(e^{-\epsilon x}\nu).
$$
由 (7) 及两水平集间距 $\eta$，
$$
 \|\chi G_\epsilon\|_2+
 \|(u-\partial_u^2)(\chi G_\epsilon)\|_2
 \ll_{t,\eta,\mu}\exp(-c_\eta/\epsilon),\qquad 0<\epsilon\le1, \tag{17}
$$
其中 $c_\eta>0$。具体地写 $u=t+\eta+y,\ v=t-z,\ y,z\ge0$，高斯因子为 $\exp(-(\eta+y+z)^2/(4\epsilon))$。另一个指数的增长最多 $O_{t,\eta}(e^{\epsilon z/2})$。两次微分与乘 $u$ 只多固定次数的 $\epsilon^{-1},y,z$ 幂，均可由一部分高斯吸收。

固定 $\epsilon$，将 $e^{-\epsilon x}\nu$ 以 $x\mapsto j=\lfloor wx\rfloor$ 推到非负整数，记所得列为 $a$。则
$$
 \|e_0-a\|_1\le\|e^{-\epsilon x}\mu\|_{\rm TV}.
$$
(9)–(10) 取 $0<a_0<\epsilon$ 为轮廓常数，得
$$
 w^{d+1}\Delta^d(Ua)_r
    \longrightarrow G_\epsilon^{(d)}(u)
    \quad(u_r\to u,\ d=0,1,2).
$$
积分中按 $x$ 的控制函数可取 $C_{a_0,d}e^{-a_0u_r}e^{-(\epsilon-a_0)x}$，对 $|\nu|$ 可积。在 $\chi$ 支撑及其差分多出的两格上有同样的指数衰减。由第 4 节的 $L$ 公式与分段常数嵌入，
$$
 \lim_{\lambda\to\infty}\mathcal H_w(\chi Ua)
 =\|\chi G_\epsilon\|_2+
  \|(u-\partial_u^2)(\chi G_\epsilon)\|_2 . \tag{18}
$$
特别地，这一步不要求原测度有任意矩。

取 $k'=\lceil2\lambda+(t+2\eta)w\rceil$。$a-C(a)$ 可用于 $k'$，由 (15)、(17)–(18)，
$$
 \limsup_{\lambda\to\infty}\delta_{k',\infty}
 \le\|e^{-\epsilon x}\mu\|_{\rm TV}
     +C_{t,\eta,\mu}\exp(-c_\eta/\epsilon). \tag{19}
$$
若 $(k-2\lambda)/w\to t$，用 (16) 回到 $k$ 仅多 $O_t(\eta)$，其中 (16) 固定在更大的紧区间上，常数与 $\eta\in(0,1)$ 无关。先令 $\epsilon\downarrow0$，后令 $\eta\downarrow0$，最后取最优 $\mu$，结合 (8) 即得 (2)。再用 (16) 可知 $F$ 局部 Lipschitz。若紧区间上一致收敛失败，选出参数收敛的子列会违背 (2)。前稿定理 (A) 对每个固定 $t$ 有绝对常数一致的上下界，取极限便得 (3)。

## 6　平台、严格下降和两条频率

$F$ 单调不增，由 (3) 对有限 $t$ 为正且远右侧趋零。任一有限实线性组合
$$
 f(x)=\sum_{i=1}^m c_i\operatorname{Ai}(u_i-x),\qquad u_i\ge t, \tag{20}
$$
都满足 $|f(0)|\le F(t)\sup_{x\ge0}|f(x)|$。反过来，对所有这类非零函数的比值取上确界恰等于 $F(t)$。事实上，把 $f\mapsto f(0)$ 在 (20) 张成空间上的限制等范数延拓到 $C_0([0,\infty))$，由 Riesz 表示即得 (1) 的测度。这里允许 $u_i=t$，因为 (1) 按连续性含等号。

取 $a_*=a'_1$。前稿 §6 证明了 $|\operatorname{Ai}|$ 的唯一绝对极大点是 $a_*$，且 $\operatorname{Ai}(a_*)>0$。取单频 $u=a_*$ 可得 $F(t)=1$ 对 $t\le a_*$。还可向右推进一个固定量。取固定 $d>0$ 充分小，使 $\operatorname{Ai}'(a_*+d)\ne0$。当 $s>a_*$ 充分接近 $a_*$ 时，令
$$
 H_s(y)=\operatorname{Ai}(y)-
       \frac{\operatorname{Ai}'(s)}{\operatorname{Ai}'(s+d)}
                  \operatorname{Ai}(y+d).
$$
$H_s$ 在实轴上一致趋 $\operatorname{Ai}$，并在 $a_*$ 的一个紧邻域按 $C^2$ 收敛。因 $\operatorname{Ai}''(a_*)=a_*\operatorname{Ai}(a_*)<0$，可先选小邻域使函数为正且严格凹，再用邻域外的严格绝对值间隙。由 $H_s'(s)=0$ 知 $s$ 为 $|H_s|$ 的唯一全局最大点。取 $f(x)=H_s(s-x)$ 即得 $F(s)=1$。故由连续性存在有限 $\beta>a_*$，使 $\{F=1\}=(-\infty,\beta]$。

若 $F(t)<1$，最优 $\mu$ 不含原点质量。确实，若 $c=\mu(\{0\})\ne0$，取 $(\mu-c\delta_0)/(1-c)$ 仍满足 (1)，总变差为 $(F(t)-|c|)/|1-c|<F(t)$。又因 $F(t)>0$，存在 $0<l<L<\infty$ 使 $|\mu|([l,L])>0$。因而
$$
 \|e^{-\epsilon x}\mu\|_{\rm TV}\le F(t)-c_\mu\epsilon
$$
对任意充分小正 $\epsilon$ 成立，其中 $c_\mu>0$。对固定 $\eta>0$，将它代入 (19)，右端的热核修补损失为 $o(\epsilon)$。由 (2) 得 $F(t+2\eta)<F(t)$，这证明严格下降和固定误差的唯一反函数。由单调性和 (2) 夹逼给出第 1 节的 $k_\rho$。仍需证明 $t<\beta$ 时的离散恰满。

## 7　反向热核产生严格间隙

**引理。** 若 $F(t)=1$，则任意 $\eta>0$ 都存在有限和
$$
 g(x)=\sum_{i=1}^m c_i\operatorname{Ai}(v_i-x),\qquad v_i\ge t-\eta,
 \qquad |g(0)|>\sup_{x\ge\eta}|g(x)|. \tag{21}
$$

第 6 节的对偶只保证 (20) 在正半轴绝对值至多 1 且 $f(0)$ 任意接近 1。各频率总权重 $\sum|c_i|$ 可能无界。下面的统一估计使阻尼后丢弃低频的代价不依赖这些权重。

### 7.1　负半轴上一致控制

取固定光滑 $\sigma$，$0\le\sigma\le1$，在 $u\le t-1$ 为零，在 $u\ge t$ 为一。设 $K=V^*\sigma V$，对 $x\le0$ 有核
$$
 K(x,y)=V^*\big[\sigma(u)\operatorname{Ai}(u-x)\big](y).
$$
由 (5)，方括号内函数的任一固定 Schwartz 半范数均至多 $C_{a,t}e^{ax}$，$a>0$ 固定，常数也可依赖半范数。故
$$
 \|K(x,\cdot)\|_1+\|K(x,\cdot)\|_2\ll_{a,t}e^{ax}. \tag{22}
$$
对 (20) 中任意 $f$，$Vf=\sum c_i\delta_{u_i}$，且 $\sigma(u_i)=1$，所以 $f(x)=\int K(x,y)f(y)dy$ 对 $x\le0$ 成立。此处是对 Schwartz 行和有限和逐项配对，无须假设 $f$ 在正半轴属于 $L^2$。

每个有限和的负半轴部分 $f_-$ 自身在 $L^2$，初始范数可依赖系数。$K_{--}$ 的 $L^2$ 算子范数严格小于 1，因为它是正算子，被 $V^*1_{[t-1,\infty)}V$ 的负半轴压缩控制，第 4.1 节已证后者的间隙。若 $\sup_{x\ge0}|f(x)|\le1$，则 (22) 给 $\|K_{-+} f_+\|_2\ll_t1$。从 $f_-=K_{--}f_-+K_{-+}f_+$ 得 $\|f_-\|_2\ll_t1$，再代回 (22) 得 $|f(x)|\ll_{a,t}e^{ax}$ 对 $x\le0$ 一致成立。

因此全实轴上有统一的 $\|f\|_\infty\ll_t1$。对任意 Schwartz 函数 $\psi$，
$$
 |\langle Vf,\psi\rangle|
 \ll_t\|V^*\psi\|_1
 \ll_t \|\psi\|_2+\|(u-\partial_u^2)\psi\|_2. \tag{23}
$$
末步以 $1+x^2$ 加权作 Cauchy，并用 $xV^*\psi=V^*((u-\partial_u^2)\psi)$，后式也可直接用 Airy 方程验算。

### 7.2　先阻尼，再舍去低频

对固定 $f$ 令 $G_\epsilon=V(e^{-\epsilon x}f)$。$e^{-\epsilon x} f$ 为 Schwartz，因它是 (20) 的有限和乘阻尼。由 (6)，
$$
 G_\epsilon(u)=\sum c_iW_\epsilon(u,u_i)
       =\langle Vf,\ \sigma_\eta(\cdot)W_\epsilon(u,\cdot)\rangle,
$$
其中光滑 $\sigma_\eta$ 在 $v\ge t$ 等于 1，在 $v\le t-\eta/2$ 等于 0。对 $u\le t-\eta$，令 $u=t-\eta-y,\ v=t-\eta/2+z$，则 $y,z\ge0$，$v-u=\eta/2+y+z$。按 (23) 求界，$v$ 的两次微分和乘 $v$ 至多多出固定次数的 $\epsilon^{-1},y,z$ 幂，另一指数至多增长 $O_{t,\eta}(e^{\epsilon y/2})$。用高斯吸收后
$$
 \int_{u\le t-\eta}|G_\epsilon(u)|\,du
     \ll_{t,\eta}\exp(-c_\eta/\epsilon). \tag{24}
$$
这是对所有上述 $f$ 的统一估计。

选小 $\epsilon>0$ 使 (24) 的上界乘 $\|\operatorname{Ai}\|_\infty$ 小于 $(1-e^{-\epsilon\eta})/8$。再由第 6 节的对偶取 $f$ 满足 $\sup_{x\ge0}|f(x)|\le1$、$f(0)>1-(1-e^{-\epsilon\eta})/8$。$e^{-\epsilon x}f(x)$ 在 $x\ge\eta$ 的绝对值至多 $e^{-\epsilon\eta}$。在 $V^*G_\epsilon$ 中丢掉 $u<t-\eta$ 部分，只付出上述小误差。余下的 $G_\epsilon$ 对每个已选 $f$ 可积，先截大 $u$、再以有限个点质量近似。因 $\operatorname{Ai}\in C_0(\mathbb R)$ 一致连续，此步在全实轴上一致逼近到任意精度。取误差小于同一间隙的八分之一即得 (21)。

## 8　从严格间隙到有限表恰满

取任一 $s<\beta$，选 $t\le\beta,\eta>0$ 使 $s<t-2\eta$。取 (21) 的有限和，令 $\nu=\lambda-1$，$w_\nu=\nu^{1/3}$，$m_i=\lfloor2\nu+w_\nu v_i\rfloor$。本节 $B_r=J_r(2\nu)$。定义
$$
 b_j=\frac{w_\nu}{2}\sum_i c_i(B_{m_i-j}+B_{m_i+1-j}),\qquad j\ge0 .
$$
这里 $b_j$ 临时记谱组合，尚未取正负部分形成两张表。前稿 §6 的紧集极限与两端界给
$$
 \sup_{r\ge0}\left|w_\nu B_r-
              \operatorname{Ai}((r-2\nu)/w_\nu)\right|\to0 .
$$
由一致连续性，$\sup_{r\ge1} w_\nu |B_r-B_{r-1}|\to0$。当 $m_i-j<0$ 时，相邻两项因 $B_{-r}=(-1)^rB_r$ 正好成为这种差，目标 Airy 值也一致趋零。故
$$
 \sup_{j\ge0}|b_j-g(j/w_\nu)|\to0. \tag{25}
$$
若只取单频，另一个转折点通常不会消失。由于 (21) 的间隙，充分大 $\lambda$ 时 $|b_j|$ 的最大值在某个 $0\le j_0<\eta w_\nu$ 取到，且非零。

设 $(k-2\lambda)/w\to s$。则 $m_i-j_0>k$ 对所有 $i$ 成立。写
$$
 d_j=(-1)^j\frac{\nu^j}{j!}\frac{b_{j+j_0}}{b_{j_0}}\qquad(j\ge0).
$$
$d_0=1$，$|d_j|\le\nu^j/j!$。提取 $U$（参数 $\nu$）的 $m_i-j_0$ 和 $m_i+1-j_0$ 两个频率，前稿 §2 的恒等式给 $\sum_j d_j p(j)=0$ 对所有次数至 $k$ 的多项式成立。于是无限表已恰满。

有限 $J\ge\lceil\lambda^2\rceil$ 时删尾，在节点 $1,\ldots,k+1$ 用 Lagrange 插值逐一补回被删的所有矩，见前稿 §4。这里 $k+1\sim2\lambda$，所用节点上 $h_j\ge1$，正格每格至少余 $h_j/\lambda\ge1/\lambda$。单格修补量至多 $\sum_{j>J}(4\lambda)^j/j!=o(1/\lambda)$。故仍在容量内，零格不变。取正负部分给出两张恰好满翻的表。上侧 $s>\beta$ 则 (2) 给极限严格小于 1，最终无法满翻。由单调性夹逼即得 $k_{\rm flip}$ 的渐近。

## 9　复核结论与范围

1. 主机提出的连续极限在上述量词下成立。推平负支撑只修新增差列，处理未固定的常数项时须用 (4)。热核指数的符号为 $-\epsilon(u+v)/2$，由 (5) 取正平移 $\epsilon/2$ 得到。
2. 仅凭 $\delta\to1$ 推不出有限表恰满。第 7 节对偶的负半轴控制和第 8 节平移最大点是额外步骤。$\beta$ 由连续变分量定义，尚未精确算出。离散表含实数质量，未要求整数计数。
3. 这里的 Airy 变换半轴核已有强前例。已有结果与最优逆逼近定义见 [graph-review-survey.json](graph-review-survey.json)。本稿以第 4.1 节直接证间隙，其他算子估计也在文中给出。本文未据此断定外部首创。公因子图的真实地址与证据成本仍按 [graph-review-airy.md §8](graph-review-airy.md) 分开计。

