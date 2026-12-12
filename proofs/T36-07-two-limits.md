# 7　同一 Perron 变换的两个测度极限

**[猜想]（存在性陈述与实例的完整证明草稿，待独立审稿）。** 存在一种两极限构造。它使用一个 $L$ 的 Perron 变换 $L(s)/s$，输入中没有预先放入任何一个谱测度。下面先给出测度族，再验证极限及一个确实来自同一个 $L$ 的例子。

### 测度族与精确假设

取实系数 Dirichlet 级数 $L(s)=\sum a(n)n^{-s}$，$a(1)=1$，在某右半平面绝对收敛，在 $\Re s\ge1/2$ 的邻域有亚纯延拓。令 $P(s)=L(s)/s$。对 $h>0$ 取有限差商

$$
 U_h(s)=\frac{P(s)/P(s+h)-1}{(1/s)/(1/(s+h))-1}
       =\frac{(s+h)L(s)-sL(s+h)}{hL(s+h)} .
 \tag{7.1}
$$

分母是单个常数 Dirichlet 系数 $a(1)=1$ 的 Perron 核作同样平移的相对增量。因此 $L\equiv1$ 时 $U_h\equiv1$。令 $X_t(q)=q^{it}$，在分母有定义且积分有限的参数处，定义 $H=\mathbb T^{\mathcal P}$ 上正测度

$$
 \nu(h,\alpha,T,R)
 =\int_{-R}^{R} W_T(t)|U_h(\alpha+it)|^2\,\delta_{X_t}\,dt,\qquad
 W_T(t)=\frac{2T^3}{\pi(T^2+t^2)^2}.
 \tag{7.2}
$$

$W_T$ 是概率密度，由 $\int_{-\infty}^{\infty}(t^2+T^2)^{-1}dt=\pi/T$ 对 $T$ 求导可见。以下极限只使用分母非零的截线。

1. **A 侧。** 固定无极点的截线 $\Re s=\sigma>1/2$。要求 $b_n=a(n)n^{-\sigma}\in\ell^2$，并要求 $L(\sigma+it)$ 的双侧 Cesàro $B^2$ 展开真为 $\sum b_n n^{-it}$，即自然截断的均方误差上极限随截长趋零。如果观测量有 (2.1) 的 Voronoi 展开、总振幅为 $C$，则
   $$
   \mu_A=\frac{|C|^2}{2}\lim_{T\to\infty}\lim_{R\to\infty}\lim_{h\to\infty}
                 \nu(h,\sigma,T,R).
   \tag{7.3}
   $$
2. **B 侧。** 要求临界线上仅有离散零点 $\rho_\gamma=1/2+i\gamma$（重数 $m_\gamma$），该线上无极点，某开条带 $1/2<\Re s<1/2+\epsilon_0$ 无零点与极点，$\sum m_\gamma^2/|\rho_\gamma|^2<\infty$。若相应素数误差完整的对数变量 $B^2$ 展开为 $\sum_\gamma(-m_\gamma/\rho_\gamma)e^{i\gamma u}$，包括可能的零频，则
   $$
    \mu_B=\lim_{\substack{R\to\infty\\ \pm R\notin\Gamma}}
          \lim_{\eta\downarrow0}\lim_{h\downarrow0}
          4\eta\,\nu(h,\tfrac12+\eta,\tfrac12,R).
   \tag{7.4}
   $$

均为有限测度的弱极限，按式中从内到外的次序取值。第 2 项的半径变量 $B^2$ 与 (7.3) 所用的竖线 $B^2$ 是两个假设。下面为 $\zeta^2$ 分别落实它们。对单有形式 Euler 乘积的对象，这两项解析输入需要另外证明。

### A 极限

固定 $R$，在 $|t|\le R$ 上 $L(\sigma+h+it)\to1$ 一致成立，故 $U_h(\sigma+it)\to L(\sigma+it)$ 一致。令 $R\to\infty$ 可取整个实轴，因为竖线 $B^2$ 假设给出 $\int_{-V}^V|L(\sigma+it)|^2dt=O(V)$（$V\ge1$），而 $W_T$ 的尾部按 $|t|^{-4}$ 衰减。

设 $g$ 有有限双侧 $B^2$ 半范数。把实轴分成 $|t|\le T$ 及 $2^j T<|t|\le2^{j+1}T$。每段密度上界分别为 $O(1/T)$ 和 $O(2^{-4j}/T)$，所以
$$
 \limsup_{T\to\infty}\int W_T|g|^2
 \ll \limsup_{V\to\infty}\frac1{2V}\int_{-V}^V |g(t)|^2dt.
$$
用此式与 Cauchy–Schwarz，可以把 $L$ 先换成有限 Dirichlet 多项式 $D_N$，而在每个有界连续检验函数下的平方模误差随 $N\to\infty$ 消失。对有限截断有 $D_N(\sigma+it)=A_{\sigma,N}(\overline{X_t})$。$W_T=T^{-1}W_1(t/T)$，故对有理 $q\ne1$，$\int W_T(t)q^{it}dt\to0$（Riemann–Lebesgue），在 $q=1$ 时等于 1。检验有限字符和，再用 Stone–Weierstrass，得到 $X_t$ 在这个权下趋于 Haar。由于 $a(n)$ 为实数，$|A_{\sigma,N}(\bar X)|=|A_{\sigma,N}(X)|$。取 $N\to\infty$ 得 $|A_\sigma|^2m$，由 (2.2) 得 (7.3)。

### B 极限

固定 $\eta,R$，取 $\eta<\epsilon_0$，随后取足够小的 $h$。式 (7.1) 的对角极限在该紧段上一致，
$$
 U_{0}(s)=1-s\,L'(s)/L(s).
$$
在 $\rho=\rho_\gamma$ 附近其主部恰为 $-m_\gamma\rho/(s-\rho)$，其余部分解析有界。在有限高窗口内取不交小区间包住各零点，其余紧集上乘 $\eta$ 后的积分消失。在每个小区间内，有界余项的平方贡献为 $O(\eta)$，交叉项为 $O(\eta\log(1/\eta))$，后者由积分 $(\eta^2+(t-\gamma)^2)^{-1/2}$ 得到。对任意 $\Phi\in C(H)$，$\Phi(X_t)W_{1/2}(t)$ 连续，且核 $\eta/(\eta^2+(t-\gamma)^2)$ 趋于 $\pi\delta_\gamma$，由换元 $t=\gamma+\eta v$ 即可验证。因此 (7.4) 每个零点留下的质量是

$$
 4\pi W_{1/2}(\gamma)m_\gamma^2|\rho_\gamma|^2
 =\frac{m_\gamma^2}{|\rho_\gamma|^2}.
$$

这解释了 (7.2) 中核的平方与 (7.4) 中的 $4\eta$。再令 $R\to\infty$，由假设的总质量可和性得全部原子。第 3 项的平移正交性把它们识别为 $\mu_B$。整个过程容许重零点。

### 同一个 $L$ 的实例

取 $L=\zeta^2,\ \sigma=3/4$。其 Voronoi 误差是 $\Delta(x)/x^{1/4}$，第 2 项给出 $C=1/(\pi\sqrt2)$。其负对数导数是 $-2\zeta'/\zeta$，相应素数误差为 $2e^{-u/2}(\psi(e^u)-e^u)$。第 3 项在 RH 下给出 $B^2$ 展开，$\zeta^2$ 的零点重数为 $2m_\gamma(\zeta)$，所以 (7.4) 给出 $4\mu_\psi$。

为验证这里 (7.3) 的竖线输入，给出短证。**[已知定理+出处]** RH 推出 Lindelöf 界，特别是对任意 $\varepsilon>0$，$\zeta(5/8+iv)^2\ll_\varepsilon(1+|v|)^\varepsilon$。见 Titchmarsh §14.2，读到原文。[Titchmarsh，RH 的推论](https://sites.math.rutgers.edu/~zeilberg/EM18/TitchmarshZeta.pdf#page=173)

在 $V\le |t|\le2V$ 令 $s=3/4+it,\ H_0=V^{1/2}$，考虑 $\sum d(n)n^{-s}e^{-n/H_0}$。由 Mellin 反演它等于 $\int_{(2)}\Gamma(z)H_0^z\zeta(s+z)^2\,dz/(2\pi i)$。移至 $\Re z=-1/8$，$z=0$ 的留数为 $\zeta(s)^2$，$z=1-s$ 二阶极点的留数由 Stirling 公式为 $O(V^{O(1)}e^{-\pi V/2})$。新线积分 $\ll_\varepsilon H_0^{-1/8}(1+V)^\varepsilon=o(1)$，取 $\varepsilon<1/16$。横边由 Gamma 的指数衰减与固定带上 zeta 的多项式增长消失。将和截在 $N=\lceil H_0\log^2 V\rceil$ 的误差为 $O_A(V^{-A})$，由 $d(n)\ll_\varepsilon n^\varepsilon$ 得到。

固定 $M<N$。当 $n,m\le N$ 时 $|\log(n/m)|\ge|n-m|/N$。与第 6 项同一平方积分估计给出，$M<n\le N$ 部分在该窗口的归一化均方
$$
 \ll (1+N\log(2N)/V)\sum_{n>M}d(n)^2n^{-3/2}.
$$
对 $n\le M$，$e^{-n/H_0}\to1$。按二进窗口拼合，再令 $M\to\infty$，得到双侧自然截断的 $B^2$ 展开。这完成了该实例的全部额外假设验证。

### 固定边缘的限制

这个构造给出同一测度族的两个迭代极限。对于一个固定的比值核，第 1 项给出了唯一的 Fourier 表示。更具体地，若 $H\times\mathbb R$ 上的正测度集中在图 $X=X_t$，且实坐标边缘集中在零点虚部上，则环面边缘集中在可数集 $\{X_\gamma\}$ 上，与任何非零 A 密度互斥。任意指定两个归一化边缘当然可取乘积耦合，边缘本身无法强制 (7.1) 或决定联合律。

两种极限的算术差别也可逐素看见。若 $L_p=(\prod_j(1-\alpha_jp^{-s}))^{-1}$，A 的 Bohr 振幅给完全齐次对称式 $h_\ell(\alpha)$，B 极限中的 $-L'/L$ 给 $\log p\sum_j\alpha_j^\ell$。例如 $\zeta^2$ 在 $p^2$ 的两个数去掉 $\log p$ 后分别为 3 与 2。差商在无穷远和在对角线上取值，正好分别保留这两项。

**一般误差项。** 四个模型给的是可验证的充分机制。Haar 是常密度的绝对连续特例，也可能同时出现不同的 Lebesgue 分量。例如在第 2 项任一非零余弦模型上加常数 $c$，由于每个伸缩的余弦截断均值为零，两个混合矩取极限为零。于是新测度为 $\mu_A+|c|^2\delta_{\mathbf1}$。给定任意误差项，能确定谱型的是选定平均下整个伸缩核或与之等价的谱表示。
