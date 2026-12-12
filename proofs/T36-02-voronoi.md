# 2　平方根频率的伸缩谱

**[猜想]（A 类的完整证明草稿，待独立审稿）。** 取 $t=\sqrt x$，$M_T h=T^{-1}\int_1^T h(t)\,dt$，$\|h\|_{B^2}^2=\limsup_{T\to\infty}M_T|h|^2$。固定 $\omega>0,\theta\in\mathbb R,\sigma\in\mathbb R$，设 $b_n=a(n)n^{-\sigma}\in\ell^2(\mathbb N)$，$E$ 在正轴上局部平方可积，且

$$
\left\|E(t^2)-P_N(t)\right\|_{B^2}\longrightarrow0,\qquad
P_N(t)=\sum_{n\le N} b_n\cos(\omega\sqrt n\,t+\theta).
\tag{2.1}
$$

系数可为复数。若模型另有总振幅 $C$，以下测度整体乘 $|C|^2$。对 $a,b>0$ 取平均 $K(a,b)=\lim_T M_T[E(at^2)\overline{E(bt^2)}]$。则

$$
K(a,b)=\tfrac12\sum_{an=bm} b_n\overline{b_m},\qquad
d\mu_E(X)=\tfrac12|A_\sigma(X)|^2\,dm(X),\qquad
A_\sigma=\sum_{n\ge1} b_n X(n)\quad\text{于 }L^2(H,m).
\tag{2.2}
$$

第一式对实伸缩也成立。第二式表示限制于正有理伸缩的核。

**证明。** 变换 $t\mapsto ht$（固定 $h>0$）保持 $B^2$ 半范数，由换元及固定端点积分除以 $T$ 趋零可见。固定 $N$，两个余弦相乘展开后，频率和非零，频率差只在 $an=bm$ 时为零。非零频率 $\xi$ 的平均指数的绝对值至多 $2/(T|\xi|)$，存活项的系数恰为 $1/2$。把两个因子依次替换成各自的截断，Cauchy–Schwarz 将核的平均误差上极限控制为

$$
\|E(t^2)-P_N\|_{B^2}
\big(\|E(t^2)\|_{B^2}+\|P_N\|_{B^2}\big)=o(1).
$$

两范数有界，由 (2.1) 和有限和正交性可知。对角和绝对收敛，因为匹配至多一对一，两侧系数均平方可和。字符 $X(n)$ 正交归一，因此多项式 $A_{\sigma,N}$ 有 $L^2$ 极限，且 $|A_{\sigma,N}|^2\to|A_\sigma|^2$ 于 $L^1$。对有理 $a,b$，积分 $X(a/b)|A_{\sigma,N}|^2$ 恰挑出 $an=bm$ 的项。取极限并用第 1 项的唯一性即得 (2.2)。同理，无理的 $a/b$ 没有匹配项。

**改变连续平均。** 若 $H(t)=E(at^2)\overline{E(bt^2)}$ 的原函数 $\int_1^T H=KT+o(T)$，分部积分给出 $(j+1)T^{-j-1}\int_1^T t^j H(t)dt\to K$（$j\ge0$）。因此连续的 $dx$ 自然平均、固定比例窗口的归一化平均以及 $dx/x$ 对数平均均给同一个标准化核。最后一项由 $\int_1^T H(t)\,dt/t=K\log T+o(\log T)$ 得到。这里没有把整数格上的平均代换成积分。

### Hecke 局部因子

令 $a(1)=1$，$a$ 为乘性函数，$r=p^{-\sigma}$，$h_\ell=a(p^\ell)$。对 $k\in\mathbb N$，$f(k)=K(1,k)/K(1,1)$ 满足

$$
 f(k)=\prod_{p^j\parallel k}r^j\frac{C_j}{C_0},\qquad
 C_j=\sum_{\ell\ge0} h_{\ell+j}\overline{h_\ell}r^{2\ell}. \tag{2.3}
$$

事实上公因子 $1/2$ 消去后的分子是 $\sum_m b_{km}\bar b_m$，限制到含 $k$ 的全部素因子的有限素数集上的光滑数，逐素分解。令集合增至全体，分子由 Cauchy–Schwarz 绝对收敛，分母由单调收敛。未移动的素位在比值中逐个消去。这也给出归一化密度的局部概率因子 $|\sum_{\ell\ge0}h_\ell(rz)^\ell|^2/C_0$。有限素数乘积在 Bohr 函数一侧是正交投影，趋于 $A_\sigma$ 的 $L^2$ 极限，故归一化密度的乘积有 $L^1$ 极限。特别地对互素 $u,v$，$f(u/v)=f(u)\overline{f(v)}$，因为分子、分母素位互不相交。

若 $h_{-1}=0,\ h_0=1,\ h_{\ell+1}=\lambda_p h_\ell-\epsilon_p h_{\ell-1}$，单素位生成函数为 $(1-\lambda_p rz+\epsilon_p r^2z^2)^{-1}$（单位圆上按 $L^2$ 边值）。把递推代入 (2.3) 得 $C_1=\lambda_p C_0-\epsilon_p r^2\overline{C_1}$。对 $j\ge1$ 则 $C_{j+1}=\lambda_p C_j-\epsilon_p C_{j-1}$。特别地，当系数与 $\epsilon_p$ 为实数且 $1+\epsilon_p r^2\ne0$ 时，

$$
 f(p)=\frac{\lambda_p r}{1+\epsilon_p r^2},\qquad
 f(p^{j+1})=\lambda_p r f(p^j)-\epsilon_p r^2 f(p^{j-1}).
$$

复系数且 $|\epsilon_p|r^2<1$ 时，首式改为 $r(\lambda_p-\epsilon_p r^2\overline{\lambda_p})/(1-|\epsilon_p|^2r^4)$，由联立共轭方程得到。这保留了 55.1 的复共轭方向。

### 除数问题与 AMRS 定理 1.2

**[已知定理+出处]** 对 $\Delta(x)=\sum_{n\le x}d(n)-x(\log x+2\gamma_{\!E}-1)$，取 $E(x)=x^{-1/4}\Delta(x)$。(2.1) 的参数为 $a(n)=d(n)$，$\sigma=3/4$，总振幅 $1/(\pi\sqrt2)$，$\omega=4\pi,\theta=-\pi/4$。直接输入为 Y. Lamzouri 的 *On the distribution of the error terms in the divisor and circle problems* 式 (4.1)，已读到原文，作者引 Heath-Brown (1992) 式 (5.2)，Heath-Brown 的原文未读到。在每个 $[U,2U]$（$U\ge N^2$），用平方自由部分 $\le N$ 的和逼近，归一化平方误差 $\ll_\varepsilon N^{-1/2+\varepsilon}$。固定 $N$ 对二进窗口求和，有限初段除以 $T$ 消失。每条平方自由射线内的 $r$ 级数由 $d(nr^2)\ll_\varepsilon (nr^2)^\varepsilon$ 绝对收敛，先截成有限多项式，随后按频率重排。由于 $\sum d(n)^2n^{-3/2}<\infty$，有限多项式的 $B^2$ 尾范数等于平方系数尾和开方乘 $1/\sqrt2$，故得到自然次序的 (2.1)。[均方估计 (4.1)](https://arxiv.org/html/2410.03652v1#S4)

记 $x_p=p^{-3/2}$。对 $h_\ell=\ell+1$，几何级数求导给出

$$
C_0=\frac{1+x_p}{(1-x_p)^3},\qquad
C_j=C_0+\frac{j}{(1-x_p)^2},\qquad
f(p^j)=p^{-3j/4}\frac{(j+1)-(j-1)x_p}{1+x_p}.
$$

在 AMRS 的记号 $a=\lambda c,\ b=\lambda d,\ (c,d)=1$ 下，代入实伸缩 $1/a,1/b$，配对为 $n=c\ell,m=d\ell$。放回两个 $x^{1/4}$ 因子且取上面的 $j=2$ 加权平均，得到

$$
\begin{aligned}
\lim_{X\to\infty}X^{-3/2}\int_1^X\Delta(x/a)\Delta(x/b)\,dx
 &=\tfrac23(ab)^{-1/4}K(1/a,1/b)\\
 &=\frac{1}{6\pi^2\sqrt\lambda\,cd}\sum_{\ell\ge1}
             \frac{d(c\ell)d(d\ell)}{\ell^{3/2}}\\
 &=\frac{d(cd)}{6\pi^2\sqrt\lambda\,cd}\,
   \frac{\zeta(3/2)^4}{\zeta(3)}
   \prod_{p^j\parallel cd}\frac{1-\frac{j-1}{j+1}p^{-3/2}}{1+p^{-3/2}} .
\end{aligned}
$$

末式用 $\prod_p C_0=\zeta(3/2)^4/\zeta(3)$ 以及上面逐个 $C_j/C_0$。这同时核对了原引理 4.2 的和、引理 3.2 的 Euler 乘积、定理 1.2 的总系数与每个素幂。原文的 $\tau$ 在这里记作 $d$。[AMRS 定理 1.2，读到原文](https://arxiv.org/pdf/2305.06260#page=4)

### 圆内格点

**[已知定理+出处]** Kimmel 定理 2.7、推论 2.8 写出光滑正曲率凸域的半径变量 $B^2$ 多项式与尾估计，已读到原文。其证明引用 Bleher (1992) 定理 3.1、引理 3.2–3.4，该原文未读到。对单位圆支持函数为 $|v|$，曲率半径为 1，按 $n=|v|^2$ 合并恰得 $x^{-1/4}(\#\{|v|^2\le x\}-\pi x)$ 的 (2.1)，系数 $r_2(n)n^{-3/4}/\pi$，$\omega=2\pi,\ \theta=-3\pi/4$。整数端点的计数约定对连续平均无影响。另有上引论文式 (6.2) 的直接圆问题估计。[Kimmel 定理 2.7、推论 2.8](https://arxiv.org/pdf/2102.09481#page=12) · [圆问题式 (6.2)](https://arxiv.org/html/2410.03652v1#S6.SS2)

用 $a(n)=r_2(n)/4$ 时总振幅为 $4/\pi$。高斯整数按单位有四个生成元，素数 $p\equiv1\bmod4$ 分裂、$p\equiv3\bmod4$ 惰性，$2$ 分歧。唯一分解给出的 $h_\ell$ 分别为 $\ell+1,\ \mathbf1_{2\mid\ell},\ 1$，并给出乘性。代入 (2.3)，分裂处同除数公式，惰性处奇次为零、偶次为 $p^{-3j/4}$，分歧处为 $2^{-3j/4}$。

**一个直接的均方验证。** 对这里的圆和第 6 项的椭圆，也可以只在 $[U,2U]$ 工作。取 $d=1$ 或 $5$，$B=\operatorname{diag}(1,d^{-1/2})$，$\Omega=B\{|v|\le1\}$。记 $r_d(n)=\#\{u^2+dv^2=n\}$。两域的整数环均为 $\mathbb Z[\sqrt{-d}]$，每个主理想至多有四个生成元与给定范数相符。按素理想唯一分解，范数 $p^\ell$ 的理想至多 $\ell+1$ 个，故 $r_d(n)\le4d(n)\ll_\varepsilon n^\varepsilon$，此处 $d(n)$ 为除数函数。用固定的、非负、总积分为 1 的光滑径向单位球磨光核，经线性变换 $\delta B$ 推前，卷积 $\mathbf1_{t\Omega}$，取 $\delta=U^{-3/4}$。格点计数的改变量受 $|\sqrt{u^2+dv^2}-t|\le\delta$ 的点数控制。该壳涉及 $O(1+U\delta)$ 个整数，每个至多 $O_\varepsilon(U^{2\varepsilon})$ 个点，所以除以 $\sqrt t$ 后改变量一致为 $O_\varepsilon(U^{-1/4+2\varepsilon})$。

Poisson 求和应用于已磨光的紧支函数。零频恰为面积。令 $v$ 为非零对偶格点，$y=|B^Tv|$，原指示函数的 Fourier 变换取 $e^{-2\pi i v\cdot u}$ 约定，为 $t\det B\,J_1(2\pi ty)/y$（圆盘极坐标积分）。磨光在这一项乘以 $w(\delta y)$，其中 $w(0)=1,\ |w|\le1$ 且快速衰减。由 $J_1(z)=\sqrt{2/(\pi z)}\cos(z-3\pi/4)+O(z^{-3/2})$，标准化后主项为 $(\det B/\pi)y^{-3/2}w(\delta y)\cos(2\pi ty-3\pi/4)$，余项之和 $\ll U^{-1}\sum_{v\ne0}|v|^{-5/2}$。对 $Y=U^{7/8}$，主项中 $y>Y$ 的绝对和 $\ll_A\delta^{-A}Y^{1/2-A}=o(1)$，取 $A=8$ 即可。这些估计均在 $[U,2U]$ 上一致。[DLMF 10.17.3，Bessel 渐近式，读到公式](https://dlmf.nist.gov/10.17#E3)

按 $n=dy^2=dv_1^2+v_2^2$ 合并余下各项，得系数 $b_n=d^{1/4}r_d(n)n^{-3/4}/\pi$ 乘以 $w(\delta\sqrt{n/d})$，$n\le N=\lfloor dY^2\rfloor$。对固定截长 $M$，前 $M$ 项权趋于 1。在 $M<n\le N$ 的平方平均里，对同号指数，非对角核 $\ll_d\sqrt N/(U|n-m|)$。由 $2|b_nb_m|\le |b_n|^2+|b_m|^2$，两支指数和的总尾部均方 $\ll_d(1+\sqrt N\log(2N)/U)\sum_{n>M}|b_n|^2$。这里 $\sqrt N\log(2N)/U\to0$。拼合二进窗口、再让 $M\to\infty$ 就给出 (2.1)，也避免了计入原点时 $t^{-1/2}$ 在 $t=0$ 的局部平方积分问题。
