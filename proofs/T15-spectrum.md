# T15 草稿 · 固定和的除数谱与奇整数权

未经独立审稿。固定整数 $N\ge3$，$M=N-1$，$\sigma_s(a)=\sum_{d\mid a}e^{s\log d}$。本文的谱取一级。所有形如 $(b)$ 的 Mellin 线向上积分。

## 1　两种系数

[草稿] 设 $J_{a,b}=1_{a+b=N}$（指标在 $1,\ldots,M$），$U_{d,a}=1_{d\mid a}$。则 $C=UJU^t$，其中 $C_{d,e}=c_N(d,e)$，且

$$
Z_N(s,w)=\sum_{d,e\le M} C_{d,e}d^s e^w,\qquad
J_{a,b}=\sum_{i\le M/a,\ j\le M/b}\mu(i)\mu(j) C_{ai,bj}. \tag{1}
$$

这里 $e$ 作除数指标。首式逐项换序，次式用 $\sum_{i\mid v}\mu(i)=1_{v=1}$ 两次。$C_{d,e}$ 也可直接用 CRT 算。令 $g=(d,e)$，若 $g\nmid N$ 则为零，否则在 $1\le a\le M$ 数模 $[d,e]$ 的一个剩余类。带 $a^k b^{k'}$ 时，首式右边的表换成 $U\,\mathrm{diag}(a^k)J\,\mathrm{diag}(b^{k'})U^t$。完整 $C$ 能重建它，截断的整除计数没有这个反演结论。乘 $\log d,\log e$ 才对应对 $s,w$ 求导。

[已知定理+出处] 完备的权零 Eisenstein 级数在非零频率 $n$ 的系数是
$2\sqrt y\,|n|^{u-1/2}\sigma_{1-2u}(|n|)K_{u-1/2}(2\pi |n|y)$，常数项为 $\xi(2u)y^u+\xi(2u-1)y^{1-u}$，其中 $\xi(v)=\pi^{-v/2}\Gamma(v/2)\zeta(v)$。两个这样的级数相乘取第 $N$ 项时，包含两个常数项与第 $N$ 项的交叉项，也包含 $n<0,\ N-n>N$ 等无限多项。正正项仍带两个随 $n,y$ 变化的 Bessel 因子。固定 $y$ 的这一步得不到 (1)。在权零的 $L^2$ 直积分解中，全纯离散系列没有权零向量。以下全纯谱来自正号 Kuznetsov 公式。[Zagier，Eisenstein series and the Riemann zeta function](https://people.mpim-bonn.mpg.de/zagier/files/scanned/EisensteinRiemannZeta/fulltext.pdf) · [Motohashi，§3 两个迹公式](https://www.numdam.org/article/ASENS_1994_4_27_5_529_0.pdf#page=15)

## 2　复权的一个精确谱展开

[已知定理+出处，以下换记号及延拓为草稿] 取 $W\in C_c^\infty(0,1)$，记
$B_N(u,v;W)=\sum_{a=1}^M W(a/N)\sigma_u(a)\sigma_v(N-a)$。对全窗可取在 $[1/N,1-1/N]$ 恒为 1 的 $W=W_N$，于是 $B_N=Z_N$ 精确成立。端点过渡宽度可取 $1/(2N)$，因此使用谱核的衰减时须保留 $W_N$ 的导数损失。固定中心窗则可用与 $N$ 无关的 $W$。[Motohashi，§§3–4，固定和的 $B_N$](https://www.numdam.org/item/ASENS_1994_4_27_5_529_0/)

先取 $b<0,\quad b<\Re u<0,\quad \Re(u+v)<2b-2$。定义

$$
A=(1-u-v)/2,\quad B=(1+u-v)/2,\quad
C_0=2(2\pi)^{v-1}N^{(1+u+v)/2},\qquad
\widehat W(z)=\int_0^1 W(x)x^{z-1}dx .
$$

定义两个几何侧测试函数。令
$D(z,x)=\Gamma(1-z)\Gamma(1+u-z)\widehat W(z)(x/2)^{2z-u-v-1}$，取

$$
\psi_+(x)=-\frac1{2\pi i}\int_{(b)}D(z,x)\cos\!\big(\pi(z-u/2)\big)\,dz,\qquad
\psi_-(x)=\frac{\cos(\pi u/2)}{2\pi i}\int_{(b)}D(z,x)\,dz .
$$

按以下三个积分归一化谱侧测试函数，$r=0$ 时取极限。

$$
\begin{aligned}
H_+(r)&=\frac{\pi i}{2\sinh\pi r}\int_0^\infty
 (J_{2ir}-J_{-2ir})(x)\psi_+(x)\frac{dx}{x},\\
H_-(r)&=2\cosh(\pi r)\int_0^\infty K_{2ir}(x)\psi_-(x)\frac{dx}{x},\\
H_{\rm hol}(k)&=\pi(-1)^k\int_0^\infty J_{2k-1}(x)\psi_+(x)\frac{dx}{x}.
\end{aligned}
$$

最后一个值直接在 $r=i(1/2-k)$ 使用整数阶 Bessel 恒等式。对一级正交归一 Hecke 基底，以 $\lambda_f(n)$ 记酉归一化本征值，$L_f(s)=\sum_n\lambda_f(n)n^{-s}$。Maass 谱参数 $r_j$ 由 $1/4+r_j^2$ 定义，$\epsilon_j=\pm1$ 是反射奇偶，$\alpha_j=|\rho_j(1)|^2/\cosh(\pi r_j)$，$\rho_j(1)$ 为 $\sqrt yK_{ir_j}(2\pi y)e(x)$ 的系数，$e(x)=e^{2\pi i x}$。权 $2k$ 的全纯基向量 $f$ 的首 Fourier 系数记作 $\rho_f(1)$，置 $\alpha_f=16\Gamma(2k)(4\pi)^{-2k-1}|\rho_f(1)|^2$。在上述域有

$$
B_N(u,v;W)=V+C_0(\mathcal M+\mathcal H+\mathcal C), \tag{2}
$$

$$
\begin{aligned}
V={}&N^{u+v}\sigma_{1-u-v}(N)\widehat W(1)
           \frac{\zeta(1-u)\zeta(1-v)}{\zeta(2-u-v)}
 +N^v\sigma_{1+u-v}(N)\widehat W(1+u)
           \frac{\zeta(1+u)\zeta(1-v)}{\zeta(2+u-v)},\\
\mathcal M={}&\sum_j \alpha_j\lambda_j(N)L_j(A)L_j(B)
                 \big(H_+(r_j)+\epsilon_jH_-(r_j)\big),\\
\mathcal H={}&\sum_{k\ge6}\sum_{f\in\mathcal B_{2k}}
        \alpha_f\lambda_f(N)L_f(A)L_f(B)H_{\rm hol}(k),\\
\mathcal C={}&\frac1\pi\int_{\mathbb R}
  \frac{N^{-ir}\sigma_{2ir}(N)}{|\zeta(1+2ir)|^2}
  \zeta(A+ir)\zeta(A-ir)\zeta(B+ir)\zeta(B-ir)\,
           (H_+(r)+H_-(r))\,dr .
\end{aligned}
$$

连续谱在 $r=0$ 按极限解释。计算 (2) 可从原文 (3.38)–(3.44)、(3.50) 开始。两种 Kloosterman 和分别用 §3 引理 1、2，再对剩下的 $n$ 求和。以尖形式为例，
$\sum_n\sigma_{-u}(n)\lambda_f(n)n^{-A}=L_f(A)L_f(B)/\zeta(1-v)$。连续谱用 (2.4) 得四个 zeta 因子。同一个 $\zeta(1-v)$ 与 (3.40) 的前因子消去。两个极点项来自加性扭转除数级数在 $1,1+u$ 的留数，(3.39) 第二个除数和原刊印作 $\sigma_{1+u-v}(f)$，此处移位是 $N$，也可由 Ramanujan 和 $\sum_\ell c_\ell(N)\ell^{-z}=\sigma_{1-z}(N)/\zeta(z)$ 检查。以上保留原始 Bessel 变换来确定全纯项的常数。[Motohashi，§2 (2.3)–(2.9)、§3 引理 1–2 及 (3.38)–(3.52)](https://www.numdam.org/article/ASENS_1994_4_27_5_529_0.pdf#page=20)

这些 Mellin 线在该域分开 Gamma 的极点。$\widehat W$ 在竖带迅速衰减，$\psi_\pm(x)$ 在零端是 $O(x^{2b-\Re(u+v)-1})$，无穷端可向左移线得到任意次幂衰减。$H_\pm(r),H_{\rm hol}(k)$ 对实谱高度或正整数权迅速衰减，在参数的紧子集上一致。此域 $\Re A,\Re B>3/2$，Dirichlet 级数、谱和及实轴积分绝对收敛。Motohashi §4 将原分解延到原点邻域，移动连续谱积分路时要计留数，直接把正权塞入 (2) 的原积分线没有依据。[Motohashi，(3.56) 后的衰减论证与 (4.24)–(4.28)](https://www.numdam.org/article/ASENS_1994_4_27_5_529_0.pdf#page=22)

**恢复积分所需的两条正竖线可以直接进入 (2)。** [草稿] 在[恢复式 (2)](T15-readout.md) 选 $\Re s=2,\ \Re w=8$。由除数对合 $d\mapsto a/d$ 得 $\sigma_s(a)=a^s\sigma_{-s}(a)$，故

$$
Z_N(s,w)=N^{s+w} B_N\!\left(-s,-w;\ x\mapsto W_N(x)x^s(1-x)^w\right).
$$

新测试函数在 $(0,1)$ 内光滑且紧支撑，$u=-s,v=-w$ 满足 $b=-3$ 的原收敛条件。在每个有限高度矩形内可把 (2) 代入并逐项积分，所有测试函数半范数在那里有公共上界。取矩形极限得到精确的谱侧恢复式，外层尾由[恢复式的绝对尾界](T15-readout.md)控制总和。交换无限高度极限与每一类谱的绝对值求和须有额外的一致控制。这里的次序是先求固定高度矩形上的谱和，再取极限。

**任意复权的可执行形式。** [草稿] 如需全 $\mathbb C^2$ 上明定的展开，固定 $b=-1,\ u_0=-1/2,\ v_0=-6$。令 $x_d=\log d$，对 $a=u_0$ 或 $v_0$ 定义次数至多 $M-1$ 的多项式

$$
P_{s,a}(X)=\sum_{d=1}^M d^{s-a}\prod_{\substack{\ell\le M\\\ell\ne d}}
                      \frac{X-x_\ell}{x_d-x_\ell}.
$$

把 (2) 右边的四项分别作用
$\mathcal D_{s,w}=P_{s,u_0}(\partial_u)P_{w,v_0}(\partial_v)|_{u_0,v_0}$，即得

$$
Z_N(s,w)=\mathcal D_{s,w}V+\mathcal D_{s,w}(C_0\mathcal M)
         +\mathcal D_{s,w}(C_0\mathcal H)+\mathcal D_{s,w}(C_0\mathcal C).
\tag{3}
$$

这里取 $W_N$。因为 $\partial_u d^u=(\log d)d^u$，各算子在左边有限和中精确把 $d^{u_0},e^{v_0}$ 换成 $d^s,e^w$。在右边可用半径 $1/8$ 的两个正向 Cauchy 圆，对任一 $j$ 阶导数使用核 $j!/(2\pi i(z-a)^{j+1})$。闭双圆盘在上述开域内，局部一致绝对收敛允许逐项取有限阶导数。(3) 仅需原收敛域的谱输入，代价是每坐标至多 $M-1$ 阶导数。这也给出了无需猜测远处留数的全域版本。各项依赖所选平滑延拓 $W_N$，总体相同。

## 3　奇整数权的有限闭式

[已知定理+出处，草稿应用] 令 $k=m+1,\ l=n+1,\ K=k+l$，$c_j=-2j/B_j$（$B_j$ 是 Bernoulli 数），$E_j=1+c_j\sum_{r\ge1}\sigma_{j-1}(r)q^r$。若 $m,n\ge3$ 为奇数，$E_kE_l-E_K$ 为权 $K$ 尖形式。写它为 $\sum_f b_f f$，此处用首系数 1 的 Hecke 基。比较 $q^N$ 得

$$
Z_N(m,n)=
\frac{c_K\sigma_{K-1}(N)+\sum_f b_f a_f(N)
       -c_k\sigma_m(N)-c_l\sigma_n(N)}{c_kc_l}. \tag{4}
$$

例如 $m=n=3$，尖空间为零，得到 $(\sigma_7(N)-\sigma_3(N))/120$。若有 $m=1$ 或 $n=1$，$E_2$ 拟模。例如 $E_2^2=E_4+12DE_2,\ D=q\,d/dq$，给
$Z_N(1,1)=5\sigma_3(N)/12+(1/12-N/2)\sigma_1(N)$。一般带 $a^h b^{h'}$ 的 T14 卷积是
$[q^N]D^h(E_k-1)D^{h'}(E_l-1)/(c_kc_l)$，最高权 $K+2h+2h'$，常数的扣除产生低权项，拟模分解可含低权 Eisenstein 和尖形式的导数。Deligne 给单个 $f$ 的 $|a_f(N)|\le\tau(N)N^{(K-1)/2}$，并未给出随权变动的线性组合系数与相位。[T14 的符号核验](T14-modular-weights.md) · [Deligne，La conjecture de Weil I](https://www.numdam.org/item/PMIHES_1974__43__273_0/) · [Motohashi，(2.8) 的酉归一化](https://www.numdam.org/article/ASENS_1994_4_27_5_529_0.pdf#page=9)

在 (3) 取奇整数后，有限算术和等于 (4) 或它的拟模版本，这就是两套展开的精确相容性。可以在所有采样点上保持 $W_N(a/N)$ 不动而改变点间的 $W_N$，(2) 的各个测试核会随之改变。权空间中的模形式乘法直接给出有限分解。并无由此导出的、对任意 $W_N$ 的 Maass 项与连续项逐项消失定律。
