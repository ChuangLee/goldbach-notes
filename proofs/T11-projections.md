# T11 · 三角截断的端段、普通短除数和模 3 的截点

2026-12-09。[猜想]（有证明草稿，待整链验收）。按工程章程使用 RH 与 Dirichlet GRH。令 $L=\log N,\ D=\lfloor N^{12/25}\rfloor,\ v=N-n$，$N$ 为大偶数。下文 $\Lambda_1(p)=\log p$，在素数外为零。所有区间均取整数点，长度 $|J|$ 指点数。

## 1　普通侧可在任意共同区间定价

定义

$$
 S_D(J)=-\sum_{n\in J}\Lambda(n)\mu^2(v)
                  \sum_{\substack{d\mid v\\d\le D}}\mu(d)\log d,\qquad
 H_D(J)=\sum_{n\in J}\Lambda(n)
   \sum_{\substack{q k=v,\ k>D\\(q,N)=1}}
      \mu^2(q)1_{(q,k)=1}\mu(k)\log k .
$$

逐个 $v$ 用 $-\sum_{d\mid v}\mu(d)\log d=\Lambda(v)$，得到

$$
 \sum_{n\in J}\Lambda(n)\Lambda_1(v)=S_D(J)-H_D(J)+O(N^{o(1)}).
 \tag{P1}
$$

确切地说，放回 $(q,N)>1$ 即无误差，因为 $\mu^2(v)\mu(k)=\mu(q)\mu(v)$ 在 $qk=v$ 上成立。删去的项必有 $n=p^j,\ p\mid N$，总 $\Lambda$ 质量 $\le\omega(N)L$，每项除数数至多 $N^{o(1)}$。这是先对命中列取正的 $\log k$ 的符号约定。

对每个固定 $A>0$，一致于 $J\subseteq[1,N-1]$ 的单个区间，有

$$
 S_D(J)=\mathfrak S(N)|J|+O_A(NL^{-A}).
 \tag{P2}
$$

证明时取 $K=L^B$。在 $\mu^2(v)=\sum_{h^2\mid v}\mu(h)$ 截去 $h>K$。含有这样一个平方因子的 $v<N$ 至多 $N\sum_{h>K}h^{-2}\ll N/K$。单个位置的绝对损失至多 $L^2\tau(v)^2$。由 Cauchy–Schwarz 与 $\sum_{v<N}\tau(v)^4\ll NL^{15}$，总损失 $\ll NL^{10}/\sqrt K$。$B$ 可随 $A$ 增大。保留项的模数为 $m=[h^2,d]$。当 $(m,N)=1$ 时 GRH 给区间质量 $|J|/\varphi(m)+O(\sqrt N L^2)$，含两个前缀端点。非单位类只有同一底素数的幂可能贡献，每列质量至多 $L$。所有系数的绝对和至多 $KD L$。由 $12/25<1/2$，累计误差 $\ll KD\sqrt N L^3=O_A(NL^{-A})$。得到 $S_D(J)=c_{N,D,K}|J|+O_A(NL^{-A})$，系数与 $J$ 无关。取整个区间，由 Huang–Li §3.1 的普通侧计算 $S_D([1,N-1])=\mathfrak S(N)N+O_A(NL^{-A})$。该计算仅用上面的普通素数分布与其引理 1–3 的 Euler 因子。以 $|J|/(N-1)$ 乘回即得 (P2)。[普通侧原文 (13)–(16)](https://arxiv.org/pdf/2005.03811#page=12) · [项目内逐因子核对](../codex-tasks/R2-report.md)

令 $J_0=[N/L,N-N/L]$ 取整数点。其两条端段 $E$ 各有 $H\asymp N/L$ 个整数。上界筛给每段中 $n,N-n$ 均素的个数 $\ll\mathfrak S(N)H/(\log H)^2$。这里可对连续 $H$ 个整数筛两个线性式。模素数 $\ell$ 的禁类数在 $\ell\mid N$ 时为 1，余时为 2。平方自由 $d$ 的计数余项 $\ll2^{\omega(d)}$。取筛水平 $H^{1/2}$，筛素界 $H^{1/100}$，固定维数二的上界筛给 $O(H\prod_{\ell<H^{1/100}}(1-\nu(\ell)/\ell))$ 与 $O(H^{1/2+o(1)})$ 的余项。乘积 $\ll\mathfrak S(N)/(\log H)^2$，两个素数中的小素数另花 $O(H^{1/100})$。含高次幂的 $\Lambda$ 权至多 $O(\sqrt N L^3)$。将此与 (P1)(P2) 合用，

$$
 |H_D(E)|\ll\mathfrak S(N)N/L+O_A(NL^{-A})=o(N).
 \tag{P3}
$$

这是整段原始三角和保留全部模数符号之后的界。在对每列取最大值的 T5 式 (8) 中不能逐列扣用。上界筛使用的只是两素数的上界。[上界筛与局部密度](https://ford126.web.illinois.edu/sieve2023.pdf)

## 2　模 3 的普通进展能走多远

设 $3\nmid N,\ b=\mu*\mu$。按 T10 的归一化 $T_{\le U}$ 是 $-2\Delta_3$ 的 $d\le U,\ 3\nmid d$ 部分。对任意 $2\le U<N$ 和 $y<N$，普通进展的主项之差为 $5y/(6\varphi(d))$ 当 $(d,3N)=1$。非单位类与上节一样处置。因 $|b|\le\tau$，

$$
 T_{\le U}(y)=\frac{5y}{6}\sum_{\substack{d\le U\\(d,3N)=1}}\frac{b(d)}{\varphi(d)}
       +O(U\sqrt N L^3).
 \tag{P4}
$$

T10 用双曲线法给主项系数 $O_\epsilon(N^\epsilon U^{-1/4+\epsilon})$。已足以对任意固定 $A$ 把截点从 $N^{2/5}$ 推到 $\sqrt N/L^{A+5}$，短部为 $O_A(N/L^A)$，一致于所有前缀。差区间由两个前缀相减。这是把幂次精度换为任意预定的对数精度。[T10 命题 P](T10-cofactor.md)

还有一项可单独优化的幂次。RH 下

$$
 \sum_{n\le x} b(n)\ll_\epsilon x^{1/2+\epsilon}.
$$

事实上其级数为 $1/\zeta(s)^2$。用半整数端点 $x'=\lfloor x\rfloor+1/2$，在 $1+1/\log x'$ 上作截断 Perron 积分，高 $T=(x')^3$。靠近 $x'$ 的截断误差由 $\tau(n)\ll_\nu n^\nu$ 及 $\sum_{|n-x'|<x'/2}|n-x'|^{-1}\ll\log x'$ 控制，为 $O_\nu((x')^{1+\nu}\log x'/T)$；远处用 $\sum \tau(n)n^{-1-1/\log x'}\ll\log^2 x'$。在 $\Re s\ge1/2+\epsilon/4,\ |\Im s|\le T$，RH 的逆 zeta 界为 $O_{\epsilon,\nu}((x')^\nu)$，$\nu$ 可任取（平方也一样）。移线不越极点，水平段 $\ll (x')^{1+\nu}/T$，垂直段 $\ll (x')^{1/2+\epsilon/4+\nu}\log T$。[逆 $L$ 函数界的写法，Lin 引理 2.1](https://doi.org/10.5281/zenodo.24635814)

为跟踪移动的 $M=3N$，对 $c_M(d)=1_{(d,M)=1}b(d)d/\varphi(d)$ 写 $\sum c_M(d)d^{-s}=\zeta(s)^{-2}\sum h_M(d)d^{-s}$。模 $p\nmid M$ 的后一局部级数在 $p^{-js}$ 的系数为 $-(j+1)/(p-1)$（$j\ge1$），$p\mid M$ 时等于 $(1-p^{-s})^{-2}$。故对每个固定 $\sigma,\nu>0$ 有 $\sum|h_M(d)|d^{-\sigma}\ll_{\sigma,\nu}M^\nu$。卷积得 $\sum_{d\le x}c_M(d)\ll_\epsilon M^\epsilon x^{1/2+\epsilon}$。固定 $M$ 先在 $s=1$ 取极限，总和 $\sum c_M(d)/d=0$，再用上述一致部分和估计尾部。于是

$$
 \max_y|T_{\le U}(y)|\ll_\epsilon
 N^{1+\epsilon}U^{-1/2+\epsilon}+U\sqrt N L^3 .
 \tag{P5}
$$

取 $U=N^{1/3}$ 为 $O_\epsilon(N^{5/6+\epsilon})$。取原截点 $U=N^{2/5}$ 时，普通进展误差仍为 $N^{9/10+o(1)}$。在 $U=N^{1/3}$ 优化短部的指数，和估计 $d>N^{1/3}$ 的全部长部，是两个不同的结论。
