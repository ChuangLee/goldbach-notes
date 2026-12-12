# T17 · 每个偶目标上的大素因子下界

等级为 **[猜想]（按章程待独立审稿）**。以下给出完整的无条件推导。沿用[补数素因子的定义](T17-factor-identity.md)。实际目标取 $b=1$。同证 $b\le(\log N)^3$ 是为了直接在 Liouville 假端点上检验这个下界。

**引理。** 固定

$$
 \tfrac12\le\alpha<1-\tfrac12e^{-1/4},\qquad
 c(\alpha)=\tfrac12-2\log\frac{1/2}{1-\alpha}>0 .
$$

对每个 $\varepsilon>0$，存在 $N_0(\alpha,\varepsilon)$，使每个偶数 $N\ge N_0$ 和每个 $1\le b\le(\log N)^3,\ (b,N)=1$ 都满足

$$
                       B_b(N^\alpha)\ \ge\ (c(\alpha)-\varepsilon)H,
                  \qquad H=N/6.                                      \tag{5}
$$

特别地，取 $\alpha=3/5,\ b=1$，至少有 $(c(3/5)-o(1))H/\log N$ 个不同的中心左端素数 $p$，使 $N-p$ 有素因子大于 $N^{3/5}$。

**证明。** 记 $L=\log N,\ X=N/b,\ h=X/6=H/b$。未缩放的首端素数 $r$ 落在 $[X/3,X/2)$。素数定理给该窗 $(1+o(1))h/\log X$ 个素数，其中至多 $L/\log 2$ 个整除 $N$。由于 $X\ge N/L^3$，误差一致趋于零。用 $\log X=L+O(\log L)$ 和 $\log(N-br)=L+O(1)$ 得

$$
                           b\sum_{r\in{\cal R}_b}\log(N-br)=(1+o(1))H.
 \tag{6}
$$

从 (6) 逐项扣去底数 $\ell\le N^\alpha$ 的素因子。若 $\ell\mid Nb$，则 $\ell\nmid N-br$。对其余 $\ell$，$\ell^j\mid N-br$ 要求 $r\equiv N b^{-1}\pmod{\ell^j}$，这是既约类。

**模数小的一段。** 用经典 Bombieri–Vinogradov 定理的端点式。对任意固定 $A>0$，存在 $B>0$，使得对 $t$ 充分大，

$$
 \sum_{d\le\sqrt t/(\log t)^B}\max_{(a,d)=1}
     |\psi(t;d,a)-t/\varphi(d)|\ll_A t/(\log t)^A .
$$

这里 $\psi$ 用 von Mangoldt 权。 [已知定理及证明指引，Kedlaya 定理 17.1](https://kskedlaya.org/ant/chap-bombieri.html)

取 $A=4$，令 $Y=\sqrt X/L^{B+2}$。对 $t_0=\lceil X/3\rceil-1,\ t_1=\lceil X/2\rceil-1$ 分别应用上式，两个模数范围最终都包含 $d\le Y$。用两端 $\psi$ 的差除以 $\log(X/3)$，上界该类中的素数个数。每个 $d=\ell^j\le Y$ 只有一种素数底数，权 $\log\ell\le L$。于是这部分被扣的总质量至多

$$
 \frac{b(h+O(1))}{\log(X/3)}
       \sum_{\ell^j\le Y}\frac{\log\ell}{\varphi(\ell^j)}
       +O\!\left(\frac{bL}{\log(X/3)}\,\frac X{(\log X)^4}\right)
 \le (\tfrac12+o(1))H.                                             \tag{7}
$$

最后一步用 Mertens 第一公式 $\sum_{\ell\le t}\log\ell/\ell=\log t+O(1)$（$\ell$ 遍历素数）。把 $\ell$ 换成 $\ell-1$ 的分母只加一个收敛级数。$j\ge2$ 的总和至多 $\sum_\ell\log\ell/(\ell-1)^2<\infty$。故 (7) 中的和是 $\log Y+O(1)$，而 $\log Y/\log(X/3)=1/2+o(1)$。

**其余高次幂。** 令 $T(u)=\sum_{j\ge2,\,\ell^j\le u}\log\ell$。按 $2\le j\le\log u/\log2$ 枚举，粗计每层至多 $\sqrt u$ 个底数，得 $T(u)\ll\sqrt u\log^2(2u)$。每个合格模数 $\ell^j$ 的类在首端窗中至多有 $h/\ell^j+1$ 个整数。丢开底数上限，只要 $Y<\ell^j\le 2N/3$，总扣款便至多

$$
 H\sum_{\substack{\ell^j>Y\\ j\ge2}}\frac{\log\ell}{\ell^j}+bT(N)
 \ll H\frac{\log^2(2Y)}{\sqrt Y}+b\sqrt N\log^2(2N)=o(H).
 \tag{8}
$$

级数尾界由对 $T(u)$ 分部求和得到。这里 $Y\ge\sqrt N/L^{B+7/2}$，故这一误差也对 $b$ 一致。

**中间素模。** 对 $Y<\ell\le N^\alpha$ 只剩 $j=1$。用长 $h'=h+2$ 的区间包住首端窗。区间 Brun–Titchmarsh 定理给每个合格素模的计数上界 $2h'/((\ell-1)\log(h'/\ell))$。因 $\alpha<1$ 且 $b\le L^3$，有 $h'>\ell$。 [已知定理及原证，Montgomery–Vaughan 定理 2，式 (1.10)](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=3)

令 $D(t)=\sum_{\ell\le t}\log\ell/(\ell-1)=\log t+O(1)$。正的乘子 $1/\log(h'/t)$ 随 $t$ 单调递增，在积分区间的上端为 $O_\alpha(1/L)$。分部求和可将 $dD(t)$ 换为 $dt/t$，端点和积分误差之和为 $O_\alpha(1/L)$。于是

$$
 \begin{aligned}
 \sum_{Y<\ell\le N^\alpha}\frac{\log\ell}{(\ell-1)\log(h'/\ell)}
 &=\int_Y^{N^\alpha}\frac{dt}{t\log(h'/t)}+O_\alpha(1/L)\\
 &=\log\frac{\log(h'/Y)}{\log(h'/N^\alpha)}+O_\alpha(1/L)
 =\log\frac{1/2}{1-\alpha}+o_\alpha(1).
 \end{aligned}
 \tag{9}
$$

由 $bh'=H+O(b)$，这段上界是 (9) 乘 $2H+O(b)$。从 (6) 扣除 (7)、(8) 和此项即得 (5)。在 $b=1$ 时每个 $p$ 的贡献至多 $\log(N-p)\le L$，得到不同 $p$ 的数目下界。∎

**障碍检查。** B2 有一个实际的替换。对每个充分大的 $N$，在 $[L^2,2L^2]$ 中选一个不整除 $N$ 的素数 $b$。存在性由素数定理给出，该段素数的对数和 $\sim L^2>\log N$。用 $b\,1_{\{br:r\in{\cal R}_b\}}$ 作首端权，全支撑都满足 $\lambda(br)=+1$，(5) 仍成立。它甚至匹配每个固定模数 $d$ 的既约类首项。对充分大 $N$ 有 $b\nmid d$，指定 $br\equiv a\bmod d$ 等于指定 $r\equiv ab^{-1}\bmod d$。固定模数的素数定理给缩放质量 $(1+o(1))H/(\varphi(d)L)$，剔除 $r\mid N$ 至多花 $bL/\log 2$。这个模型只主张上述已验证的性质。仅凭 (5) 推出真素数首端配对，会在这个替换上出错。

B4 取 $p\in[X_0,2X_0)$，把补数换作 $p+2$，门槛取 $X_0^\alpha$。总对数质量是 $(1+o(1))X_0$，奇素模的指定类变成 $-2\bmod\ell^j$，素模 2 没有命中。(7) 取区间两端 $X_0,2X_0$，(8) 的幂次上限改为 $2X_0+2$，(9) 取 $h=X_0$。这给同一 $c(\alpha)$ 的下界，允许 $p+2$ 为合数。B1 在这里估的是所有大素因子的质量，尚未付清筛到余因子 1 的对数损失。B3 只用了无条件的普通进展分布。B5、B6 没有模型转移或复杂度输入，B7 没有使用余因子符号读出。
