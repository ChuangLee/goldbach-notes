# T19 · 动模数的最低 Fourier 频率

[本工程已证，证明在 proofs/]（无条件；R6 独立审稿 2026-12-11 通过）　〔原标注：[猜想]（待独立审稿）　…；审稿报告 codex-tasks/R6-report.md〕

证明已写全，无须 GRH。记 $x=N-1,\ T=\log\log N,\ \zeta=e^{2\pi i/k}$。对所有充分大的 $N$ 及所有整数 $k\ge2$，有

$$
\frac{S_\zeta(x)}x=e^{2\pi iT/k}+O(\sqrt T/k),\qquad
0\le 1-\frac{G_{\zeta,\bar\zeta}(N)}x\ll T/k^2 .
$$

**证明。** 取 $y=x^{1/4}$，$W(n)=\sum_{p\le y}1_{p\mid n}$，$H=\sum_{p\le y}1/p=T+O(1)$。在 $1\le n\le x$ 上取均值。一次整除概率为 $1/p+O(1/x)$，不同素数的同时整除概率为 $1/(pq)+O(1/x)$。展开 $(W-H)^2$，对角项之和 $O(H)$，取整误差 $O((y^2+Hy)/x)$。故其均值为 $O(T)$。整除 $n$ 且超过 $y$ 的不同素数至多四个。计重数还需加入 $B(n)=\sum_{p,\,a\ge2}1_{p^a\mid n}$，其平方均值为 $O(1)$。事实上，不同素数的交叉项合计至多 $(\sum_{p,\,a\ge2}p^{-a})^2$，同一素数的合计至多 $\sum_p\sum_{a\ge2}(2a-3)p^{-a}<\infty$。于是

$$
\frac1x\sum_{n\le x}(\Omega(n)-T)^2\ll T.
$$

用 $|e^{iu}-e^{iv}|\le|u-v|$ 和 Cauchy–Schwarz 得第一式。对第二式，交换 $n,N-n$ 可知 $G_{\zeta,\bar\zeta}$ 为实数。其每项实部为 $\cos(2\pi(\Omega(n)-\Omega(N-n))/k)$。用 $0\le1-\cos t\le t^2/2$，而 $\Omega(n)-\Omega(N-n)$ 的平方均值至多为上述方差型界的四倍，得证。∎

特别地，只要 $k/\sqrt{\log\log N}\to\infty$，这个两端非平凡的相关就渐近于 $N$。动模数下要求每个非平凡 Fourier 项都为 $o(N)$，在真实整数上已有反例。
