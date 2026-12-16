# 截到真实平方根时出现的离散常数

2026-12-16 [B] X80。[推过]。本篇把 [SECOND](SECOND.md) 的余长从趋向无穷推至零，允许模数 D 与 $\sqrt N$ 同阶。单端极小值中保留了一条由整数跳跃决定的函数。

## 1　两个尺度

令 $T=\log D\to\infty,\ \ell\ge0,\ \ell=o(T)$，允许 $\ell=0$。只指定
\[
  f_1=1,\qquad f_p=-1\quad(p\le D e^{-\ell}).
\]
令
\[
 A(X)=\sum_{n\le X}\frac{\mu(n)^2}{\varphi(n)},\qquad
 b(\ell)=\lim_{M\to\infty}\left(\int_\ell^M\frac{ds}{A(e^s)}-\log M\right).
\]
由于 $A(e^s)=s+O(1)$，极限存在，且 $b(\ell)=-\log\ell+O(1/\ell)$ 当 $\ell\to\infty$。在 $[\log n,\log(n+1)]$ 上 b 的斜率恰为 $-1/A(n)$。设 $\mathcal C$ 如 SECOND，$\mathcal Q$ 如 INTEGER，则
\[
             \min_f T\mathcal Q(f)
                    =\log T+b(\ell)+\mathcal C+o(1).                \tag{1}
\]
若再取内窗 $I=[\alpha,\beta]$，$D^2\le(1-\gamma)|I|N$，其中 $0<\gamma<1$ 固定，则有真实整数版本
\[
   \boxed{\quad
       \min_f\frac T{|I|N}\sum_{n/N\in I}
               \left|\sum_{d\mid n,d\le D} f_d\right|^2
         =\log T+b(\ell)+\mathcal C+o(1).
                   \quad}                                           \tag{2}
\]
全体复系数参与极小化。若 $D^2\le\alpha N$，约束等价于在内窗的素数上为一、在最小因子不超过 $D e^{-\ell}$ 的二因子上为零。因为另一个素因子必大于 D，只可能在左端正好两因子都为 D，平方上仍只有 $f_1+f_D$。反向由素数定理在内窗较高的固定比例子区间取大因子即可。

例如 $I=[1/4,3/4]$，$D=\sqrt N/2$，$\ell=0$ 满足 (2)。不收缩这个 D，直接把 $\ell$ 从零加到 $\log 2$，极小平方代价恰好少 $\log 2+o(1)$。在 $\log 2$ 到 $\log 3$ 之间斜率为 $-1/2$。这里 $A(1)=1,A(2)=2$。若先把所有长度看成固定比例的连续参数，就看不到此变化。

## 2　矩阵最末一段

仍用 SECOND (B)–(D) 的矩阵、$x_p=\log p/T$ 和 $m_p=1/d_p$，置 $P_*=D e^{-\ell}$。$x_p\le1/2$ 时
$m_p=(1+O(1/T))/(p(1-x_p))$。$x_p>1/2$ 时精确式为
\[
        m_p=\frac{T(1-1/p)}{pA(D/p)}
             \asymp \frac{T}{p(1+T(1-x_p))}.                         \tag{3}
\]
这是因 $D/p<p$。低端用 Mertens，高端按 $1+T(1-x_p)$ 倍分，可得 $\sum m_p\ll\log T$。令
$\sigma'_T=\sum x_p(1-x_p)m_p\delta_{x_p}$。它相对 $\sum(x_p/p)\delta_{x_p}$ 一致有界，远离 1 时相对比趋于 1，故弱收敛于 Lebesgue。进一步
\[
                  \sigma'_T([1-s,1])\ll s\qquad(0<s\le1/2).
\]
当 $s\ge1/T$ 用 $\sum_{x_p\ge1-s} x_p/p\ll s+1/T$，当 $s<1/T$ 再用 (3) 所给的相对因子 $O(Ts)$。若 $D=p$ 正好为末枚素数，此处是零权，K 的这一行也恒为零。保留其在恒等项的贡献即可。

现在 Schur 估计仍给 $\|\mathcal K_T\|\le1/2+o(1)$，因 $\sigma'_T$ 分布函数一致收敛到连续极限，K 在 y 上总变差 $2x(1-x)$。对正权 $x(1-x)$ 的估计略过孤立零行。SECOND §3 的算子扰动和全部正阶矩极限照用，把 H 换成 $\log T$。总贡献仍是 $\mathcal C+o(1)$。

只剩恒等项。低段为 $\int_0^{1/2}x/(1-x)\,dx+o(1)=\log 2-1/2+o(1)$。由 (3) 及素数定理，
\[
        \sum_{1/2<x_p\le1-\ell/T}m_p x_p^2
                =\int_\ell^{T/2}\frac{1-s/T}{A(e^s)}\,ds+o(1).
\]
具体地 $1-1/p$ 换成一只花 $O(T/\sqrt D)$。在 $[\sqrt D,D]$ 上对倒素数和分部求和，核 $Tx^2/A(D/p)$ 单调且最大 T，余项用任意对数节约。右式为
$\log(T/2)+b(\ell)-1/2+o(1)$，
因 $s/A(e^s)=1+O(1/(1+s))$ 且 $\ell=o(T)$。加回 $G_{00}^{-1}=1+o(1)$ 得 (1)。
## 3　任意系数的下界与最小元的微小误差

写 $M=|I|N$，$E(f)$ 表示 (2) 左边被极小化的泛函。需用
\[
                        E(f)\gg_\gamma T\mathcal Q(f)                 \tag{4}
\]
对全体系数成立。给出短证，背景是分离频率的大筛和 Ingham 不等式。令 $B_r=\sum_{r\mid d}f_d/d$，则
\[
 \sum_{d\mid n} f_d=\sum_{r\le D} B_r
                  \sum_{\substack{1\le j\le r\\(j,r)=1}}e(jn/r),
          \qquad e(t)=\exp(2\pi it).
\]
不同频率在圆周上的距离至少 $D^{-2}$，对应系数平方和恰为 $\mathcal Q(f)$。取 $1<u<1/(1-\gamma)$ 固定，$w=u/M<D^{-2}$。设
$\phi(t)=1_{|t|\le w/2}\cos(\pi t/w)$，
$\widehat\phi(y)=\int\phi(t)e(-yt)dt$。函数
\[
       G(y)=\left(1-\frac{4y^2}{M^2}\right)
                   \frac{|\widehat\phi(y)|^2}{(2w/\pi)^2}
                    \le 1_{|y|\le M/2}
\]
的 Fourier 支撑在 $[-w,w]$。$\phi$ 非负，故分母是最大平方。由 Plancherel，
\[
 \int G=(2w/\pi)^{-2}
       \left(\|\phi\|_2^2-\frac{\|\phi'\|_2^2}{\pi^2 M^2}\right)
                 =\frac{\pi^2}{8w}(1-u^{-2})\gg_\gamma M.
\]
将 G 移到内窗中心，乘频率和的平方后对全体整数作 Poisson。仅相同频率贡献。此处 $G(y)=O_w((1+|y|)^{-2})$，变换连续且紧支撑，平移周期化可直接用 Fourier 级数。得 (4)。

令 $f^*$ 为 (1) 的精确最小元。由 SECOND §5 的 Cauchy 估计，
$|\lambda_0^*|+\sum_p|\lambda_p^*|\ll\log T$。
用 (B) 反演得
\[
 \sum_{d\le D}|f_d^*|
       \le\sum_{r\le D}\sigma_1(r)|B_r^*|
       \ll\frac DT\left(|\lambda_0^*|+\sum_p|\lambda_p^*|\right)
       \ll\frac{D\log T}T .
\]
这里 $\sum_{r\le D,p\mid r}\sigma_1(r)/\varphi(r)\ll D/p$，因
$\sigma_1(r)/\varphi(r)\le(r/\varphi(r))^2$，把 $r=pk$ 即可。

现在对任一可行 $f=f^*+g$，$\mathcal Q(f^*,g)=0$。取整误差的双线性形式满足
\[
 |E(f^*,g)-T\mathcal Q(f^*,g)|
   \ll\frac TM\left(\sum|f_d^*|\right)\left(\sum|g_d|\right)
   \ll\frac{\log T}{\sqrt T}\sqrt{T\mathcal Q(g)} .
\]
末步用 INTEGER §2 对 g 的统一上界。最小元自身误差 $\ll(\log T)^2/T$。展开 $E(f)$，由 (4) 配平方，最优值与 $T\mathcal Q(f^*)$ 相差至多 $O_\gamma((\log T)^2/T)$。得 (2)。

注意 (4) 只要固定正下界。若直接把每一对模数的取整损失施加给所有系数并要求一致相对误差趋零，只能得到 $D=o(\sqrt N)$。这里利用最小元的系数绝对和比统一界小，并将任意大偏移交给 (4) 支付。
