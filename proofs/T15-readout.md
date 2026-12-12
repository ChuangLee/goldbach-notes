# T15 草稿 · 从除数卷积取出 von Mangoldt 相关

未经独立审稿。固定 $N\ge4,\ M=N-1$。$R_\Lambda(N)=\sum_{a=1}^M\Lambda(a)\Lambda(N-a)$ 包括素数幂和对角，且分次序。

## 1　两个精确读法

[草稿] 设 $b(d)=-\mu(d)\log d,\ b(1)=0$。有 $\sum_{d\mid n}b(d)=\Lambda(n)$。例如 $n$ 只有一个不同的素因子 $p$ 时得到 $\log p$，至少有两个时每个 $\log p$ 的系数都是零。这给出无条件有限式

$$
R_\Lambda(N)=\sum_{d,e\le M} c_N(d,e)b(d)b(e). \tag{1}
$$

[草稿] CRT 将 $c_N(d,e)$ 写成 $M\,1_{(d,e)\mid N}/[d,e]+\rho_{d,e}$，其中 $|\rho_{d,e}|\le1$。因此把每一格都换成密度后，余项精确为 $\sum_{d,e}\rho_{d,e}b(d)b(e)$。逐格取绝对值的预算是 $(\sum|b(d)|)^2\asymp M^2\log^2 M$。下界仅用 $[M/2,M]$ 上平方自由数的正密度。这是该估计给出的预算，并非真实余项的大小。密度部分自身也须估计。把完整 $c_N$ 叫作 I 型数据，并未由此算出两部分的有符号抵消。

一般地，任取端点函数 $g_1,g_2$，令 $b_i=\mu*g_i$，星号为 Dirichlet 卷积，则 $\sum c_N b_1 b_2=\sum_{a+b=N}g_1(a)g_2(b)$。因此 Li–Liu 的精确归一化也可以**仅从全窗 $Z_N$ 的系数**取出。令
$F_N(a)=1_{(a,N)=1}\phi(a/N)$，两端取 $g_i(a)=F_N(a)\Lambda(a)$，结果再除 $N$。等价地，可在最初的加法和中插入 $F_N(a)F_N(N-a)$，把所得加权表记为 $c_N^F$，这时式 (1) 仍用原 $b$。这两种加权方式只用一次。固定光滑窗口乘上互素指示后，不能直接套全窗模形式乘积 (4)。[Li–Liu，(1.3)](../refs/li-liu-conditional-goldbach.txt#L87) · [全表反演](T15-spectrum.md)

**绝对收敛的竖线公式。** 定义

$$
B(z)=(1/\zeta)'(z)=-\zeta'(z)/\zeta(z)^2
       =\sum_{m\ge1} b(m)m^{-z}\quad(\Re z>1),\qquad
K_\delta(t)=\frac{\delta}{2\pi}
       \left(\frac{\sin(\delta t/2)}{\delta t/2}\right)^2 .
$$

取 $0<\delta\le\log(1+1/M)$，任取 $c_1,c_2>1$。频率核的 Fourier 恒等式为 $\int_{\mathbb R}K_\delta(t)e^{itx}dt=(1-|x|/\delta)_+$，其中 $(v)_+=\max(v,0)$。对 $1\le d\le M$，任意正整数 $m\ne d$ 均有 $|\log(d/m)|\ge\log(1+1/M)$。故竖线 $\Re z=c$ 上

$$
\int_{\mathbb R} K_\delta(t)d^{c+it} B(c+it)\,dt=b(d).
$$

作用于两坐标便得

$$
R_\Lambda(N)=\int_{\mathbb R^2} K_\delta(t)K_\delta(u)
 Z_N(c_1+it,c_2+iu) B(c_1+it) B(c_2+iu)\,dt\,du . \tag{2}
$$

两处相位同号，$B$ 的 Dirichlet 系数携带反相位。$K_\delta\ge0,\ \int K_\delta=1$，且 $A(c)=\sum_m |b(m)|m^{-c}<\infty$，故双积分绝对收敛并可换序。在 $|t|\le T_1,|u|\le T_2$ 之外的绝对误差至多

$$
Z_N(c_1,c_2)A(c_1)A(c_2)\,
       \frac4{\pi\delta}(T_1^{-1}+T_2^{-1}).
$$

这是粗略的充分截断界。$\int_{|t|>T}K_\delta(t)dt\le4/(\pi\delta T)$ 来自 $1/t^2$ 尾。也可在 (2) 用有限 $B_M(z)=\sum_{m=1}^M b(m)m^{-z}$，此时两条线各可取任意实部，特别可取零。把 $b$ 换成上一段的 $b_i$ 并使用相应的有限多项式，即得带窗口的纯 $Z_N$ 公式。

单端 Dirichlet 级数恒等式为 $\zeta(z)B(z)=-\zeta'(z)/\zeta(z)$。这里 $\zeta$ 乘法对应除数卷积。另一个常用公式 $\sum_a \sigma_s(a)a^{-z}=\zeta(z)\zeta(z-s)$ 的 $z$ 对端点大小作 Mellin 变换。在 (2) 中 $s,w$ 对应的是**除数**，须作等频系数投影。直接把固定 $N$ 的 $Z_N(s,w)$ 逐点除以两个 $\zeta(1+\cdot)$，没有完成这个投影。

## 2　有限高度、可检验误差

[草稿] 数值用 $B_M$ 和 $c_1=c_2=0$。把每条线的核换为 $g_H(t)=e^{-t^2/(2H^2)}/(\sqrt{2\pi}H)$，其 Fourier 变换给出

$$
b_H(d)=\sum_{m\le M} b(m)\exp[-H^2\log^2(d/m)/2],\qquad
R_H=\sum_{a+b=N}\left(\sum_{d\mid a}b_H(d)\right)
                        \left(\sum_{e\mid b}b_H(e)\right). \tag{3}
$$

令 $S_b=\sum_{m\le M}|b(m)|\le M\log M$。对固定 $N$，$H\to\infty$ 时 (3) 收敛到 (1)，且

$$
\|b_H-b\|_\infty\le S_b\,e^{-H^2\log^2(1+1/M)/2}.
$$

要保证任给的逐除数误差 $\varepsilon$ 可取
$H\ge\sqrt{2\log(S_b/\varepsilon)}/\log(1+1/M)$（取 $0<\varepsilon<S_b$）。这给 $O(M\sqrt{\log(M\log M/\varepsilon)})$ 的充分高度。对紧高度 $[-LH,LH]$，截断另给每个 $d$ 至多 $S_b\,\mathrm{erfc}(L/\sqrt2)$ 的误差。数值为省工作量在 (3) 仅算 $|H\log(d/m)|\le L$，与整个 Gaussian 和的系数差至多 $S_b e^{-L^2/2}$。故局部求和与真正的有限高度积分相差至多 $S_b(e^{-L^2/2}+\mathrm{erfc}(L/\sqrt2))$。较小的 $N$ 另作了直接竖线积分检验。[数值实现与输出](../experiments/T15-interp/RESULTS.md)

[草稿] 若逐除数误差为 $\varepsilon$，端点误差 $|e_a|\le\varepsilon\tau(a)$。以 Cauchy–Schwarz、$\sum_{a\le M}\Lambda(a)^2\ll M\log M$、$\sum_{a\le M}\tau(a)^2\ll M(1+\log M)^3$，得到

$$
\frac{|R_{\rm approx}-R_\Lambda|}{N}
 \ll \varepsilon(1+\log N)^2+\varepsilon^2(1+\log N)^3. \tag{4}
$$

第一个二阶矩由 Chebyshev 界乘以 $\log M$ 即得，第二个用
$\tau(n)^2\le d_4(n)$，在素幂上的比较为 $(r+1)^2\le {r+3\choose3}$，再对四因子求和。上述界同样适用于在正反射两端乘 $0\le F_N\le1$ 的窗。如果直接近似 $\mu*(F_N\Lambda)$，真端点更小，同一证明也适用。对预定可容许的 $h\to\infty$，$\varepsilon\ll1/(h\log^2 N)$ 足以让 (4) 落入 $O(\mathfrak S(N)/h)$，因为偶数上 $\mathfrak S(N)\gg1$。这里的比较项是真实计数，控制读出的误差以后，仍须给近似读出独立的主项或下界。

反过来，若用归一化非负时间核 $K$ 支撑在 $[-T,T]$，则
$|1-\widehat K(x)|\le T|x|$。要把 $d=M,m=M-1$ 两个频率之间的串扰压到 $1/2$ 以下，必须 $T\ge1/(2\log(M/(M-1)))$。这只限制用此类核逐个隔离所有频率的读法。对带符号核也有 $T\|K\|_1$ 的同一不等式，增大总变差会放大输入误差。平滑窗口或平均后的单一标量是否可有更小有效高度，是另外的估计。
