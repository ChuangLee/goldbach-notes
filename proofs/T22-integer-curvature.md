草稿，待独立审稿

# T22 · 全体整数的曲率与一次 Newton 不等式试运行

$\pi_k(x)=\#\{1\le n\le x:\omega(n)=k\}$，$L=\log x$，$H=\log L$。本页只讨论充分大的实数 $x$。以下有出处的输入标 [已知定理+出处]。从输入推出的公式和工具按章程标 [猜想]（已有完整证明草稿）。

## 1　原文中的定理

[已知定理+出处] Balazard 第 256 页无编号定理的原话是 “$\pi(x,k)$, $\rho(x,k)$ et $\sigma(x,k)$ sont pour $x$ assez grand des fonctions unimodales de $k$.” 三个计数依次取全体整数的 $\omega$、无平方因子整数的 $\omega$、全体整数的 $\Omega$。量词是存在 $x_0$，对每个 $x\ge x_0$，在全部整数 $k\ge0$ 上先不减后不增。第一种的正支撑为 $0\le k\le\max\{j:p_1\cdots p_j\le x\}$。第 257–258 页先处理峰附近，峰在 $H+O(1)$，全文再补足远尾。主定理没有断言全支撑对数凹。[Balazard，Ann. Inst. Fourier 40 (1990), 255–270，原文第 255–259 页](https://www.numdam.org/article/AIF_1990__40_2_255_0.pdf)

## 2　有误差符号尺度的一致式

[猜想]（经典定理的无条件推论，证明如下。）对每个固定 $A>0$，存在 $x_0(A)$，使每个 $x\ge x_0(A)$ 和每个整数 $2\le k\le AH$ 都有正三连项。令 $r=(k-1)/H$，则一致地
$$
 \kappa_k^{\mathbb Z}
 =\log\frac{k}{k-1}
 +\frac{\psi_1(1+r)+\displaystyle\sum_p(p-1+r)^{-2}}{H^2}
 +O_A(H^{-3}).                                                    \tag{1}
$$
这里 $\psi_1=(\log\Gamma)''$。另有
$$
 \kappa_1^{\mathbb Z}=\log\frac{x}{L H}+O(1/H).                    \tag{2}
$$
故 $1\le k\le A\log\log x$ 整窗严格对数凹。这是由已知输入推出的定理范围，常数 $A$ 须在取极限以前固定。本文未确定更远尾部的符号。在固定 $k\ge2$，极限为 $\log(k/(k-1))$。若 $k/H\to t>0$，则 $\kappa_k^{\mathbb Z}\sim1/(tH)$。

**证明。** [已知定理+出处] 对任一固定 $R$、$|w|\le R$，Selberg 的一致式为
$$
 \sum_{n\le x} w^{\omega(n)}
 =\frac{x}{L}\, w e^{Hw}h(w)+O_R\bigl(xL^{\Re w-2}\bigr),\qquad
 h(w)=\frac{1}{\Gamma(1+w)}\prod_p
       \left(1+\frac{w}{p-1}\right)(1-1/p)^w .                    \tag{3}
$$
Euler 因子来自 $\sum_n w^{\omega(n)}n^{-s}=\zeta(s)^w\prod_p(1+(w-1)p^{-s})(1-p^{-s})^{w-1}$。在 $s=1$ 每个大素数的校正因子为 $1+O_R(p^{-2})$。于是 $h$ 是整函数，$h(0)=1$，且在实区间 $[0,A+2]$ 有正下界。[Selberg，J. Indian Math. Soc. 18 (1954), 83–87](https://people.clas.ufl.edu/alladik/files/selberg-note-on-a-paper-by-sathe-1953.pdf) · [Balazard，第 257 页式 (1) 与第 258 页 iii) 的复一致公式](https://www.numdam.org/article/AIF_1990__40_2_255_0.pdf#page=5)

对 $m\ge0$ 和整函数 $b(w)=\sum b_jw^j$，定义
$$
 D_m b=\frac{m!}{H^m}[w^m]e^{Hw}b(w)
       =\sum_{j=0}^m b_j(m)_j/H^j ,
$$
其中 $(m)_j$ 为下降阶乘。取 $m=k-1$。在半径 $k/H$ 的圆上对 (3) 的误差用 Cauchy 估计，得到
$$
 \frac{\pi_k(x)}{(x/L)H^m/m!}=D_mh+O_A(H/L),\quad 1\le k\le AH+2. \tag{4}
$$
确实归一后的误差至多 $C_A L^{-1}H e^k(k-1)!/k^k\ll_A H/L$，最后一步用 Stirling。这个精度允许取相邻三项。只有一个任意符号的 $O_A(1/H)$ 相对误差时，不能直接在 $k\asymp H$ 判号。

对 $b=h,h',h''$，一致地 $D_m b=b(m/H)+O_A(1/H)$。证明是将 $j>m$ 时的 $(m)_j$ 置零。$j\ge2,m\ge1$ 时 $0\le m^j-(m)_j\le\binom j2 m^{j-1}$，因为有碰撞的 $j$ 次取样至少有一对位置相等。用 $R>A+3$ 的 Cauchy 系数界求和。$m=0$ 时等号精确。另由 $(m+1)_j-(m)_j=j(m)_{j-1}$ 得到精确公式
$$
 \Delta D_m b=H^{-1}D_m b',\qquad \Delta^2 D_m b=H^{-2}D_m b'',
 \quad \Delta a_m=a_{m+1}-a_m .                                   \tag{5}
$$
写 $a_m=D_mh$。对 $m\ge1$，$a_m=h(r)+O_A(H^{-1})$，$a_{m\pm1}-a_m=\pm h'(r)/H+O_A(H^{-2})$，且
$a_{m+1}-2a_m+a_{m-1}=h''(r)/H^2+O_A(H^{-3})$，最后一式在 $m-1$ 用 (5)。在 $a_m$ 处分别展开两个对数至二阶，三阶余项一致为 $O_A(H^{-3})$。因 $a_m$ 一致离开零，
$$
 \log a_{m+1}-2\log a_m+\log a_{m-1}
 =(\log h)''(r)/H^2+O_A(H^{-3}).
$$
(4) 中的 $O_A(H/L)$ 可吸收进此余项。阶乘部分的曲率恰为 $\log((m+1)/m)$，而 $-(\log h)''(r)=\psi_1(1+r)+\sum_p(p-1+r)^{-2}$，逐项微分由局部一致收敛保证。这证明 (1)。$k=1$ 要用 $\pi_0=1$，(4) 在 $m=0,1$ 给 $\pi_1=(x/L)(1+O(H/L))$、$\pi_2=(x/L)(H+h'(0)+O(H^2/L))$，从而得到 (2)。最后 $\log(k/(k-1))\ge1/k\ge1/(AH)$，超过余项。证毕。

## 3　用反射证明中的乘积与误差转移重证单峰

[猜想] 对每个固定 $A>0$，每个充分大的 $x$，$\pi_0,\ldots,\pi_{\lfloor AH\rfloor}$ 单峰。以下独立重证这个已知结论。它使用反射证明的同一结构，即正一次因子的 Newton 曲率余量比逐项相对误差大。这里不调用 (1) 或上述对数的二阶差分。

取 $M=\lceil H^4\rceil$。用 $1/\Gamma(1+w)=e^{\gamma w}\prod_{a\ge1}(1+w/a)e^{-w/a}$，在此式及 (3) 中同时截到 $a,p\le M$，得 $h_M$。在固定圆盘 $|w|\le R$，两条乘积尾的对数绝对值均为 $O_R(\sum_{a>M}a^{-2})=O_R(1/M)$，故 $\sup|h-h_M|\ll_R1/M$。此估计在有限因子的零点处也成立，因为只取了尾的对数。[Gamma 函数的 Weierstrass 乘积，DLMF 5.8.2](https://dlmf.nist.gov/5.8.E2)

于是
$$
 e^{Hw}h_M(w)=e^{\lambda_Mw}
   \prod_{a\le M}(1+w/a)\prod_{p\le M}(1+w/(p-1)),\quad
 \lambda_M=H+\gamma-\sum_{a\le M}1/a+\sum_{p\le M}\log(1-1/p)>0 .
$$
这里两个负项之和为 $O(\log M)$。将指数换成 $(1+\lambda_Mw/J)^J$，得到全为正一次因子的乘积。Newton 不等式和逐系数极限 $J\to\infty$ 给 $b_m=[w^m]e^{Hw}h_M$ 满足 $b_m^2/(b_{m-1}b_{m+1})\ge(m+1)/m$（$m\ge1$）。[Newton 余量及扰动证明](T22-logconcave.md#newton)

由 $|(m)_j/H^j|\le(A+2)^j$ 和 $R>A+3$ 可知 $|D_m(h-h_M)|\ll_A1/M$。上节的零阶估计 $D_mh=h(m/H)+O_A(H^{-1})$ 给归一化的 $b_m$ 一个正下界。所以 (4) 给 $\pi_{m+1}/((x/L)b_m)=1+O_A(H^{-4}+H/L)$。这一相对误差乘以 $AH$ 仍趋零，三项扰动保留 Newton 的严格正曲率。$k=1$ 单用 $\pi_0=1$ 及 (4) 在前两层的值。全部相邻比因此递减，最多一次从 $\ge1$ 转到 $\le1$，截断区间单峰。证毕。

**无压缩力。** 对同一窗口，Balazard 第 257–258 页 ii)–iii) 先用 Sathe–Selberg 比值在 $|k-H|\ge C$ 判方向，再用精化的 Selberg 系数处理剩下的有界窗口。直接推曲率只需 (3)、阶乘差分和对数展开。本次重证保留了 (3) 及系数一致估计，另加 Weierstrass 截断、Newton 不等式和误差转移。它与反射对象共用一个判号步骤，但在整数问题上增加了输入和步骤。Balazard 处理 $k/H\to\infty$ 的组合与筛法论证不在这次试运行的范围。[Balazard 原文](https://www.numdam.org/article/AIF_1990__40_2_255_0.pdf#page=4)
