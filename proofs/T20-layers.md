# T20 · 商的精确层、素数幂与阶梯读出

[猜想]（待独立审稿）　[依赖预印本: 逐点二元 CK] [依赖预印本: K3 复权混合 CK]。引用 [T19 高度草稿](T19-height.md)与[典型层计数](T19-typical-layer.md)。

**引理。** 写 $L=\log N,\ T=\log L,\ J_N=[1+\lceil T\rceil,1+2\lceil T\rceil]\cap\mathbb Z$。固定 $0<\theta<1$ 与 $r\ge1$。对所有充分大的偶数 $N$，所有 $\ell\nmid N,\ q=\ell^e\le N^\theta$（$\ell$ 素，$e\ge0$），[局部主项](T20-type-I.md)满足

$$
 [z^j]M_z\gg_{\theta,r} \frac{N}{qL}
 \qquad (j\in J_N). \tag{1}
$$

式 (1) 只是模型的下界。在 Dirichlet GRH 及上述草稿输入下，对每个固定 $B>0$，存在 $X_B$，使偶数 $N\ge X_B$、$q\le L^B$ 和全部 $j\in J_N$ 均有**真素数**见证，起点对 $\ell,e,j$ 一致。

**证明。** 记 $x=N/q,\ s=3r$。在指定的各带取一个素数，乘积 $b_0$ 满足 $\log b_0=O_r(L^{1/64})$，其倒数和 $\gg_r1$。带的选择可以跳过含 $\ell$ 的一个带。再在

$$
 L^2<p\le y=x^{1/(20(T+1))}
$$

取 $h=j-1-s$ 个不同素数，删去全部已用的素数带、$\ell$ 及 $p\mid N$。其倒素数和 $H\ge T-O_{\theta,r}(\log(T+2))$，因为 $\log x\ge(1-\theta)L$、删带成本 $O_r(1)$，而大于 $L^2$ 的 $N$ 的素因子损失 $O(1/L)$。每次已选素数损失至多 $h/L^2$，故无序乘积的倒数和至少 $(H-h/L^2)^h/h!$。当 $N$ 充分大，$h\to\infty$ 且 $h\le 2T+2$。$H-h/L^2\ge0.9T$。Stirling 上界 $h!\ll\sqrt h(h/\mathrm e)^h$ 说明这个倒数和至少为 1。

令 $b$ 为这些素数连同 $b_0$ 的积，有 $b\le x^{1/5}$。最后取 $x/(4b)<P\le x/(2b)$ 的素数 $P\nmid N\ell$。因区间左端 $\gg x^{4/5}$，素数定理给 $\gg_\theta x/(bL)$ 个选择。删去 $N\ell$ 的全部素因子至多花 $O(L)$ 个（$e=0$ 时单独删一个 $\ell$ 即可）。$P$ 是唯一最大素因子，各带内各有一个已选素数，故无重计。所得 $m=bP$ 落在 $(x/4,x/2]$，具有 $\Omega(m)=j,\ (m,N)=1$，且 $qm<N-W$。模型权至少 $2C_2>0$，求和即得 (1)。

对数幂模取[盒引理](T20-box.md)的 $D=3$，以其返回的 $r(B,3)$ 使用 (1)，例如统一取 $\theta=1/3$ 并增大起点使 $L^B\le N^{1/3}$。单位圆上的两个有限多项式之差以 $e^{-ijt}\,dt/(2\pi)$ 投影，故每个系数的绝对误差均至多 $xL^{-3}$。

去掉素数幂也可以在纤维内做。对奇素数幂 $q$，$(\mathbb Z/q\mathbb Z)^\times$ 是循环群，$a^b\equiv N\bmod q$ 的单位根至多 $\gcd(b,\varphi(q))\le b$ 个。对 $q=1$ 只需一类。真正的幂指数 $2\le b\le L/\log2$ 下，每类至多 $N^{1/b}/q+1$ 个正底数，每项冯·曼戈尔特权至多 $L$。所以全部应扣质量

$$
 \ll L^3(1+\sqrt N/q)=o_{\theta}(x/L)
$$

对任意固定 $\theta<1$ 一致。带权计数保有正值，给出 $p<N,\ N-p=qm,\ \Omega(m)=j$，且 $p$ 与 $N$ 互素、$p>W$。在多项式模数上缺的是前面的混合比较。∎

同一证明也给一个固定层的读数。对每个固定 $B>0$ 取同一个 $r=r(B,3)$，固定 $j_B=3r+1$。质量构造中直接取 $b=b_0$、乘一个终端素数 $P$，倒数和仍 $\gg_r1$。因此对上述全部 $q\le L^B$ 可指定 $\Omega(m)=j_B$。这里 $j_B$ 随所选精度确定，尚不能把它指定为 8。

**高度换算。** 设某个固定 $\theta>0$ 已能将本引理的真素数结论一致推广至 $q\le N^\theta$。令 $\ell_0=\ell(N)=\min\{\ell\in\mathbb P:\ell\nmid N\}$。给定 $k\ge1+\lceil T\rceil$，取同一个层 $j=1+\lceil T\rceil$ 与 $e=k-\lceil T\rceil\ge1$，就有 $e+j=k+1$。只要

$$
 k\le K_\theta(N)=\lceil T\rceil+
             \left\lfloor\frac{\theta\log N}{\log\ell(N)}\right\rfloor, \tag{2}
$$

便满足幂模限制。$2\le k\le\lceil T\rceil$ 由 T19 取固定 $A=2$ 补齐，T19 的见证层按其原式选取。若只知道 $q\le L^B$，完全相同的读数是 $\lceil T\rceil+\lfloor BT/\log\ell(N)\rfloor$，属于 T19 已覆盖的固定倍数范围。

若 $3\nmid N$ 则 $\ell_0=3$。若 $3\mid N,5\nmid N$ 则为 5。若 $15\mid N,7\nmid N$ 则为 7，依此类推。$\prod_{p<\ell_0}p\mid N$ 和 Chebyshev 下界 $\sum_{p\le y}\log p\gg y$ 给出 $\ell_0\ll\log N$，故 $\log\ell_0\le \log\log N+O(1)$。若 (2) 的前提成立，则每个固定 $0<c<\theta$ 均给出最终的 $K_\theta(N)\ge cL/T$。当前正幂前提仍待证。
