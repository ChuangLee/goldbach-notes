# 真实整数半长消元的常数项

2026-12-16 [B] X80。[推过]。在 [INTEGER](INTEGER.md) 的全部单端约束下，把 $O(1)$ 缩至 $o(1)$。两条独立推导在反射后的布朗桥核相遇。这里先算有限整数矩阵，再取谱极限。另一条从分片空间出发，见 [TRACE 复核](TRACE-AUDIT.md)。核的未反射谱也是 Anderson–Darling 统计量的经典谱，推导一并给出。

## 1　结果

用 INTEGER 的 $N,L,H,h,a,D,I,E_I$，记
\[
  T=\log D=aL,\qquad \epsilon=h/a,\qquad P_*=D^{1-\epsilon}=N^{a-h}.
\]
本篇 T 表示对数长度。对内窗上满足 $F(p)=1$ 和 $F(pq)=0$（$p\le q,\ p\le P_*$）的所有长 D 除数和，令 $E_{\min}$ 为 $E_I(F)$ 的下确界。定义
\[
 \lambda_j=\frac{(-1)^j}{(j+1)(j+2)},\qquad
 {\cal C}=\sum_{j\ge0}\frac{(2j+3)\lambda_j}
                   {(j+1)(j+2)(1-\lambda_j)} .
\]
则
\[
 \boxed{\quad E_{\min}=\frac1a\left(\log\frac a h+{\cal C}\right)+o(1).\quad}   \tag{A}
\]
下界适用于任意高度。上界可同时要求 INTEGER (2) 和 $|f_d|\ll L^3$，这样的权也可取代 INTEGER (3) 中构成 Y 的 Z。要求 $|f_d|\ll1$ 时，INTEGER 已给同一主项和 $O(1)$ 余项。

与 [Carneiro–Chirre–Helfgott–Mejía-Cordero](https://arxiv.org/pdf/2005.03162#page=1) 的两参数二次筛区别在于，此处只指定 $f_1$ 和各枚 $f_p$，把合数下标的全部自由度，包括非平方自由下标，一起纳入极小化。其 (1.1) 的小下标区间对每个 $d\le D_1$ 规定 $\rho(d)=1$，并设系数为 $\mu(d)\rho(d)$。

## 2　精确有限矩阵

由 INTEGER (4)，只需求 $T{\cal Q}$ 的最小值再乘 $L/T=1/a$，相对取整误差 $O_I(L^{-2C})$ 对 (A) 可略。素数定理说明全部约束恰为
$f_1=1,\ f_p=-1\ (p\le P_*)$。在 B 坐标写 $v_0(r)=\mu(r),\ v_p(r)=p1_{p\mid r}\mu(r/p)$，未整除时整项为零。令
\[
 G_{ij}=\frac1T\sum_{r\le D}\frac{v_i(r)v_j(r)}{\varphi(r)},\qquad
 c_0=1,\qquad c_p=-1 .
\]
这些约束线性独立，故精确最小值是 $c^\top G^{-1}c$。相应
\[
       B_r=\frac1{T\varphi(r)}\sum_i v_i(r)\lambda_i^*,
       \qquad \lambda^*=G^{-1}c.                                     \tag{B}
\]
令 $A_s(U)=\sum_{k\le U,(k,s)=1}\mu^2(k)/\varphi(k)$。对 s 含至多两枚不同素因子，一致有
\[
 A_s(U)=\frac{\varphi(s)}s(\log U)_++O(1).
\]
用 INTEGER (5) 后的 Euler 乘积，将 $p\mid s$ 的局部因子直接换成 $1-p^{-1-z}$，在 $\Re z=-1/4$ 的绝对系数和仍一致有界。于是精确地
\[
\begin{aligned}
 TG_{00}&=A_1(D),\\
 TG_{0p}&=-\frac p{p-1}A_p(D/p),\\
 TG_{pp}&=\frac{p^2}{p-1}A_p(D/p)+\frac p{p-1}A_p(D/p^2),\\
 TG_{pq}&=\frac{pq}{(p-1)(q-1)}A_{pq}(D/(pq))\qquad(p\ne q).
\end{aligned}                                                        \tag{C}
\]
特别地，$p^2$ 项来自 $p^2\mid r$。删去此项就改变了允许的系数空间。

记 $x_p=\log p/T$，$v(x)=x(1-x)$，
\[
 K(x,y)=\min(xy,(1-x)(1-y)),\qquad
 d_p=G_{pp}-(1-2x_p)_+=p(1-x_p)+O(p/T),\qquad m_p=d_p^{-1}.
\]
因 $T\epsilon=hL\to\infty$，$d_p>0$。消去第零行后，由
$(1-x-y)_+-(1-x)(1-y)=-K(x,y)$，Schur 补及右边成为
\[
 S_{pq}=d_p1_{p=q}-K(x_p,x_q)+O(1/T),\qquad
 r_p=-x_p+O(1/T) .                                                    \tag{D}
\]
余项对所有 $p,q$ 一致。将对角误差 $O(p/T)$ 留在 $d_p$ 里，是保住常数项的关键。
## 3　 Schur 估计与常数项

在权重 $m_p$ 的 $\ell^2$ 空间上写
\[
  (\mathcal K_T f)_p=\sum_{q\le P_*}K(x_p,x_q)m_q f_q .
\]
本文 q 跑素数。$m_p=(1+O(1/(T\epsilon)))/(p(1-x_p))$。定义
$\sigma_T=\sum_{p\le P_*}(x_p/p)\delta_{x_p}$，
则其分布函数与 $[0,1-\epsilon]$ 上的 Lebesgue 测度相差 $O(1/T)$，因为 $\sum_{p\le z}(\log p)/p=\log z+O(1)$。对正测试函数 $v(x)=x(1-x)$，K 在 y 上的全变差为 $2v(x)$。故
\[
 \mathcal K_T v(x)\le (1+o(1))\left(\int_0^1 K(x,y)\,dy+O(v(x)/T)\right)
                       \le (1/2+o(1))v(x) .
\]
由正核 Schur 估计，$\|\mathcal K_T\|\le1/2+o(1)$。另有
$\sum m_p\ll H$，可在 $x_p\le1/2$ 用 Mertens，其余端按 $1-x_p$ 作二进分块。将 (D) 的未知量改写为 $\lambda_p^*=m_p f_p^\circ$，其算子为 $1-\mathcal K_T+\mathcal R_T$，$\|\mathcal R_T\|\ll H/T$。右边误差的范数 $\ll\sqrt H/T$。于是
\[
 c^\top G^{-1}c=G_{00}^{-1}
              +\langle x,(1-\mathcal K_T)^{-1}x\rangle_m
              +O(H^2/T).                                             \tag{E}
\]
这里 x 代表 $x_p$。恒等算子一项为
\[
  \sum_p m_p x_p^2
  =\int_0^{1-\epsilon}\frac{x\,dx}{1-x}+O(1/(T\epsilon))
  =\log(1/\epsilon)-1+o(1).
\]
要得到上述精度，用 $|m_p-1/(p(1-x_p))|\ll1/(Tp(1-x_p)^2)$。按 $\sigma_T$ 积分 $x/(1-x)^2$ 给 $O(1/\epsilon)$，因 $T\epsilon\to\infty$。主项按有界变差分部求和，误差 $O(1/(T\epsilon))$。常数 $-1$ 抵消 $G_{00}^{-1}=1+o(1)$。

其余每个 Neumann 项 $M_j(T)=\langle x,\mathcal K_T^j x\rangle_m$，$j\ge1$，都趋向权 $d\rho=dx/v(x)$ 和同核 $\mathcal K$ 的相应积分 $M_j$。具体地，改用测度 $\sigma'_T=\sum_p v(x_p)m_p\delta_{x_p}$，它弱收敛于 Lebesgue 测度。在 $j+1$ 个变量的积分上，每条边带因子
$K(x,y)/\sqrt{v(x)v(y)}\le1$，
两个端点各带 $\sqrt{x/(1-x)}$。由于 $0<s\le1/2$ 时
$\sigma'_T([1-s,1])\ll s$
（$s<\epsilon$ 时无支撑），端点尾积分 $\ll\sqrt s$，故可先截再取极限。特别 $M_2(T)\ll1$，$j\ge2$ 时
$|M_j(T)|\le M_2(T)\|\mathcal K_T\|^{j-2}$，总和可取极限。

## 4　反射的一维谱

$K(x,y)=\min(x,1-y)-x(1-y)$ 是 Dirichlet 区间 Green 核对第二个变量作反射。未反射核即布朗桥的协方差。令
\[
 J_n(x)=v(x)P_n^{(1,1)}(2x-1),\qquad n\ge0 .
\]
Jacobi 方程给 $-J_n''=(n+1)(n+2)J_n/v$，$J_n(0)=J_n(1)=0$，反射之符号为 $(-1)^n$。所以 $\mathcal K J_n=\lambda_n J_n$。由 Jacobi 正交与稠密性，这是一组完备正交系。相关经典加权布朗桥展开见 [Acta Sci. Math.，式 (2) 附近](https://actascimath.hu/download.phtml?id=3261#page=2)。标准范数和 Legendre 导数公式给
\[
  \|J_n\|_\rho^2=\frac{n+1}{(n+2)(2n+3)},\qquad
  \langle x,J_n\rangle_\rho=\int_0^1 xP_n^{(1,1)}(2x-1)dx
                           =\frac1{n+2}.
\]
最后一式用 $\frac d{dx}P_{n+1}(2x-1)=(n+2)P_n^{(1,1)}(2x-1)$ 及 Legendre 常数正交。

x 本身在 $\rho$ 下没有有限平方范数。先用 $x1_{x\le1-\eta}$，然后 $\eta\downarrow0$。相应系数积分通过同一分部积分，利用区间上 $|P_{n+1}|\le1$，一致为 $O(1/(n+2))$。对 $j\ge1$ 可绝对支配并按 §3 取极限，故
\[
 \sum_{j\ge1}M_j
 =\sum_{n\ge0}
      \frac{2n+3}{(n+1)(n+2)}\frac{\lambda_n}{1-\lambda_n}={\cal C}.
\]
代回 (E) 得 (A) 的无附加条件版本。
## 5　精确主项与临界带

由 (D) 和 §3，$\|f^\circ\|_m=O(\sqrt H)$。于是
$\sum_p|\lambda_p^*|\ll H$，$\lambda_0^*\ll H$，
再逐行用 (D) 得
\[
              |f_p^\circ|\ll H,\qquad
              p|\lambda_p^*|\ll H/(1-x_p)\ll L .
\]
由 (B)，$|B_r|\ll L^2/(T\varphi(r))$。反演时用
$\sum_{r\le D,d\mid r}1/\varphi(r)\ll T/\varphi(d)$，
得 $|f_d|\ll L^2d/\varphi(d)\ll L^3$。

设此极小元为 $F_*$，用 INTEGER (2) 的 $m(F)$。反演给
\[
 m(F_*)=\sum_{r\le D}B_r H_N(r),\qquad
 H_N(r)=\sum_{\substack{d\mid r\\(d,N)=1}}\frac d{\varphi(d)}\mu(r/d).
\]
此处 $H_N$ 是新记号。它的支撑在平方自由数，局部值为 $p\mid N$ 时 $-1$，否则 $1/(p-1)$。故 $\sum |H_N(r)|/\varphi(r)\ll S$，限制 $p\mid r$ 时 $\ll S/(p-1)$。直接代入 (B)，
\[
 |m(F_*)|\ll\frac ST\left(|\lambda_0^*|+\sum_p\frac{p|\lambda_p^*|}{p-1}\right)
                      \ll SH/T .
\]
在 INTEGER (6) 中保留 $\delta=H^{-4}$ 和 W，令
$F_*'=F_*-m(F_*)W/m(W)$。W 不改变一、二层且 $E_I(W)\ll H^{-4}$，修正系数 $O(H)$，故能量改变 $o(1)$。这得到 (A) 的附加条件版本。

最后对 $P_*<p\le D$ 的素数，用 (C) 的相同内积表达 $f_p=\sum_i G_{pi}\lambda_i^*$。此时没有对角项，$1-x_p<\epsilon$，$|G_{pi}|\ll\epsilon+1/T$，所以 $|f_p|\ll H(\epsilon+1/T)=o(1)$。在平衡二因子带上 $F_*'=1+o(1)$ 一致成立。$L^3$ 的系数高度可由 INTEGER (8) 的预留精度及任意精度的 (9) 吸收，平衡带 (12) 不变。于是 INTEGER (3) 同时适用。
