# X53　反射素数表的整条谱，以及所有光滑尺度的共同误差

[B] 2026-12-15　[推过，待复核]

取 $B$ 充分大，$L=\log B,t=\log L,N=2B$。对实完全乘法 $f$ 记
$$
 e=f-1,\quad E=\sum_{n\le B} e(n)^2,\quad \sigma^2=E/B\le L^{-8}.
$$
[HARMONIC](HARMONIC.md) 与 [DOUBLE](DOUBLE.md) 的独立分路给了三个起点。

* 全部 $n\le2B$ 合数的平方误差和至多 $(2+O(1/\sqrt L))E$，上半段奇合数至多 $(1+O(1/\sqrt L))E$。前式中的 2 及误差阶、后式中的 1 都能达到。
* 取 $u_r=f(r)-1$ 于素数 $r\le B$，其余素数置零。$g(n)=\sum_r v_r(n)u_r$ 完全加性。对所有 $X\ge1$，
$$
 X^{-1}\sum_{\substack{n\le X\\P^+(n)\le B}} |e(n)-g(n)|^2\ll t^4\sigma^4.
 \tag{1}
$$
$P^+$ 表示最大素因子，约定 $P^+(1)=1$。此处按 $X$ 归一。
* 对任意实向量 $u$，写 $V=B^{-1}\sum_{n\le B}g(n)^2$。由 Ruzsa 逆 Turán–Kubilius，存在 $\lambda$ 满足
$$
 \sum_{r\le B}\frac{(u_r-\lambda\log r)^2}{r}+\lambda^2\ll V,\quad
 |\lambda|L\ll\sqrt{tV},\qquad S=\sum_{r\le B}u_r^2/r\ll tV. \tag{2}
$$
$r$ 始终为素数。前两点中的 $f$ 不需有任何指定的坏和。

## 1　反射向量的谱在大值处离散

先定任意一组奇素数 $J\subset(2,B)$，也允许在看 $N$ 后选。只读前半段素因子列。取两个二次型
$$
 Q_0(u)=\sum_{n\le B}g(n)^2,\qquad Q_J(u)=\sum_{p\in J}g(N-p)^2.
$$
$Q_0$ 正定，因为每个素数本身在表内。写 $m_r=\lfloor B/r\rfloor$，
$$
 h_r=\#\{j\in\mathbb N:B<jr<2B,\ N-jr\in J\},\qquad \theta_r=h_r/m_r.
$$
对 $r=2$ 有 $h_r=0$。$r$ 为奇数时 $j$ 取奇数，$0\le h_r\le m_r$。记 $\lambda_1\ge\cdots\ge\lambda_{\pi(B)}$ 为 $(Q_J,Q_0)$ 的广义特征值，$\theta_i^*$ 为 $\theta_r$ 递减重排。则一致有
$$
 \max_i |\lambda_i-\theta_i^*|\ll t L^{-1/3}. \tag{3}
$$
对每个固定 $\epsilon>0$，所有 $\max(\lambda_i,\theta_i^*)\ge\epsilon$ 的位置进一步有
$$
 0\le \lambda_i-\theta_i^*\ll_\epsilon 1/L. \tag{4}
$$
这些位置的 $\theta_i^*$ 只来自有限多个有理数。特别地，充分大的 $B$ 有
$$
 \#\{i:\lambda_i>5/6\}
 = \#\{B/2<r\le 2B/3:N-3r\in J\}
 + \#\{B/3<r\le2B/5:N-3r,N-5r\in J\}. \tag{5}
$$
右边两项都只数素数 $r$。上半区中一个大倍数贡献满额，或两个大倍数必须同时贡献满额。若 $m=m_r\ge3$，$j\in(B/r,2B/r]$ 落在 $[m+1,2m+1]$，奇整数最多 $\lceil(m+1)/2\rceil$ 个，故 $h_r/m\le 3/4$。$m=1,2$ 逐个列出便是 (5)。

把 (1) 代回，得到非线性结论
$$
 \sup_{0<E\le B L^{-8}}
 \frac{\sum_{p\in J,\ N-p\ {\rm 合数}} e(N-p)^2}{E}
 =\lambda_1+O(t^2/L^4). \tag{6}
$$
上界来自范数三角不等式及 (1)，下界对任意 $u$ 令 $f(r)=1+\eta u_r$，先固定 $B$ 再让 $\eta\to0$。这里上确界限制为正值权也一样。

### 估计二次型

记 $b(d)=\#\{p\in J:d\mid N-p\}$。对至多两种素因子的 $d\le2B$，由 [Montgomery–Vaughan，The large sieve，定理 2 式 (1.10)](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=3) 取起点 1、长度 $4B$、模 $d$ 和剩余类 $N$，用 $\varphi(d)\ge d/3$，得到
$$
 b(d)\ll \frac{B}{d\log(2+2B/d)}.
$$
若 $(d,N)>1$，只能是公因子本身为素数且等于 $p$，故至多一个。$d$ 接近 $B$ 时直接数整数。

展开 $Q_J$。异素底数交叉项除以 $B$，绝对值至多
$$
 C S\left(\sum_{\substack{r^a s^b\le2B\\r\ne s}}
 \frac1{r^a s^b\log^2(2+2B/(r^a s^b))}\right)^{1/2}
 \ll S\sqrt{t/L} . \tag{7}
$$
第一步对 $u_ru_s/\sqrt{r^as^b}$ 作 Cauchy，$a,b\ge1$。第二步按 $r^a,s^b$ 分二进段 $i,j\ge1$。一段素数幂的倒数总和 $\ll1/i$。令 $K=\lfloor\log_2(2B)\rfloor$，则总和至多常数乘 $\sum_{i+j\le K}1/(ij(1+K-i-j)^2)\ll t/L$，按 $i+j$ 分组即可。

令 $\ell=L^{1/3},Y=e^\ell$。对角上 $r\le B/Y$ 的全部贡献除以 $B$ 是 $O(S/\ell)$。确实 $r^a\le B/Y$ 的项从 $b(r^a)$ 得此界，重数为 $2a-1$。$r^a>B/Y$ 且 $a\ge2$ 的尾按 $r^{a-1}\ge\sqrt{B/Y}$ 另付 $O(L^2 S\sqrt{Y/B})$。故
$$
 Q_J(u)=\sum_{r>B/Y} h_r u_r^2+O(t L^{-1/3} Q_0(u)). \tag{8}
$$

令 $u_-,u_+$ 为小、大两部分。任一 $n\le B$ 至多含一枚大素数，$Q_0(u_+)=\sum_{r>B/Y}m_r u_r^2$。由 (2) 和加性均值、方差估计，任意前缀上 $\overline{g_-^2}\ll t^2 Q_0(u_-)/B$，其中 $g_-$ 只用小部分。于是大素数倍数上 $g_-$ 的平方和至多
$$
 C t^2 Q_0(u_-)\sum_{B/Y<r\le B}r^{-1}
 \ll t^2 L^{-2/3}Q_0(u_-).
$$
对 $g_-g_+$ 用 Cauchy，得 $Q_0(u)=(Q_0(u_-)+Q_0(u_+))(1+O(t L^{-1/3}))$。在这个直和中，(8) 主项恰为对角，低段原 $\theta_r\ll1/\ell$。极小极大原理给 (3)。

### 大值的二次校正

取只依赖 $\epsilon$ 的充分大常数 $M$，改从 $B/M$ 切开。低段 $Q_J/Q_0\le\epsilon/4$，因可以把高段坐标置零重用 (3) 的证明，低段对角至多 $O(1/\log M)$。高段分子分母的限制分别仍为 $h_r,m_r$ 对角。在 $Q_0$ 或 $Q_J$ 的高低交叉中，小端的地址只会取 $j\le2M$。各 $g_-(j)^2\ll_M Q_0(u_-)/B$ 由 (2) 的残差和斜率得到。大素数个数 $O(B/L)$，故用两个各自的 $Q_0$ 归一后两张交叉矩阵范数都是 $O_M(L^{-1/2})$。

对 $\epsilon/2\le z\le2$ 看 $Q_J-zQ_0$ 的正惯性。低段负定且距零至少 $\epsilon/4$。消去它后，高段剩 $\operatorname{diag}(\theta_r-z)$ 加范数 $O_\epsilon(1/L)$ 的半正定项。分别在每个候选值左右 $C_\epsilon/L$ 处数正惯性（或在任意阈值比较两侧的计数），即 (4)。$z>2$ 已由 (3) 排除。

### 与目标的关系

只知道 $Q_J$ 会彻底漏掉每个真素数补数，因为它在所有旧素因子上坐标全零。把这些行整行删除，整条谱也不会动。这是同信息反例。若外部给出 $f$ 及其单端反射和，则令 $M_f=\max_{B<r\le2B}|e(r)|$（限素数），有
$$
 \left|\sum_{p\in J} b_p e(N-p)\right|
 \le \big(\sqrt{\lambda_1}+O(t^2/L^4)\big)\sqrt{|J|E}
    +M_f\,\#\{p\in J:N-p\in\mathbb P\},\quad |b_p|\le1.
 \tag{9}
$$
若已知 (5) 右边两类消失，大值由下一档有理数控制。若对 $N-p$ 预筛至 $z\to\infty$，则所有 $j>1$ 至少为 $z$，由 Brun–Titchmarsh，$\lambda_1\ll1/\log z+t L^{-1/3}$。这条估计没用任何双端素性假设。

## 2　所有更大尺度只需扣去同一方向

令 $X=B^u,\ u\ge1$，取 $\rho$ 为 Dickman 函数，$w(n)=1-\log n/L$，$C_f=\operatorname{Cov}_{n\le B}(f(n),\Omega(n))$。始终按全部整数尺度 $X$ 归一。对任意大的 $X$ 一致有
$$
 X^{-1}\sum_{\substack{n\le X\\P^+(n)\le B}} |e(n)-C_f w(n)|^2\ll \sigma^2, \tag{10}
$$
$$
 \sup_{0<E\le B L^{-8}}\frac{B}{EX}
   \sum_{\substack{n\le X\\P^+(n)\le B}} |e(n)|^2
 = t\,\rho(u)(u-1)^2+O(1). \tag{11}
$$
$O(1)$ 与 $u$ 无关。与 [光滑数上的 Turán–Kubilius 不等式](https://tenenb.perso.math.cnrs.fr/PPP/TK5.pdf#page=3) 比较，(11) 的分母由原区间未中心化的实测平方误差给出，分子也不在光滑集合内重新中心化。

**扣除与外推。** 对 (2) 的 $g$，取 $r(p)=g(p)-\lambda\log p$ 于 $p\le B$，更大素数置零，以完全加性延伸。则 $r$ 的素数幂二次量在所有 $X$ 上均为 $O(V)$。由加性均值公式，$X\ge B$ 上 $\bar r_X-\bar r_B=O(\sqrt V)$（新增项只含高次幂），且 $\bar r_B=-\lambda L+O(\sqrt V)$。正向 Turán–Kubilius 给
$$
 X^{-1}\sum_{n\le X}|r(n)+\lambda L|^2\ll V .
$$
在光滑数上 $g(n)=r(n)+\lambda\log n$，故可减去 $-\lambda L w(n)$。[HARMONIC §3](HARMONIC.md) 给 $C_g=-\lambda L+O(\sqrt V)$。又令 $n_B=\prod_{p\le B}p^{v_p(n)}$，用非负约数展开，
$$
 X^{-1}\sum_{n\le X} n_B^{1/L}\le
 \prod_{p\le B}\frac{1-1/p}{1-p^{-1+1/L}}\ll1.
$$
最后用 $\sum_{p\le B}\log p/p\ll L$。这同时控制光滑集上的 $w$ 二阶矩及其指数尾。由 (1) 替回 $e$，协方差差额 $\ll\sqrt t\,t^2\sigma^2$，得 (10)。

**最坏方向。** 用 $g_0=\Omega-t\log n/L$ 在 $[1,B]$ 上作均匀正交分解。其正交补 $h$ 满足 $|C_h|\ll\|h\|_U$，由上一段可一致外推。和 [HARMONIC §4](HARMONIC.md) 相同的两坐标 Cauchy 表明，最优能量比与只取 $g_0$ 的比值相差 $O(1)$。下界固定 $B,X$ 后取 $f(n)=\exp(\eta g_0(n))$ 令 $\eta\to0$。上界用 (1) 换回 $e$，因为 $\sqrt t\,t^2\sigma=o(1)$，误差足够小。

还需算 $g_0$ 的光滑二阶矩。令 $\psi(Z)=\#\{n\le Z:P^+(n)\le B\}/Z$，$\Omega_B(n)=\Omega(n_B)$。它在任意 $X\ge B$ 的均值为 $t+O(1)$，方差 $O(t)$。在光滑数上
$$
 g_0(n)=\Omega_B(n)-t+t(1-u)+t\log(X/n)/L.
$$
最后一项在全区间均方根 $O(t/L)$。当 $u>t^2$，由前述指数尾及 $n\le\sqrt X$ 的平凡计数，$\psi(X)\ll e^{-u/2}+X^{-1/2}$，故均方 $O(t)$。当 $1\le u\le t^2$，用 [Hildebrand–Tenenbaum 综述式 (1.8)–(1.10)](https://tenenb.perso.math.cnrs.fr/PPP/Survey_friables.pdf#page=5)，
$$
 \psi(X)=\rho(u)(1+O(\log(1+u)/L)).
$$
光滑数上按重数展开，均值偏差为
$$
 \frac1X\sum_{\substack{n\le X\\P^+(n)\le B}}(\Omega(n)-t)
 =\sum_{p\le B,\ p^a\le X}\frac{\psi(X/p^a)}{p^a}-t\psi(X).
$$
右边乘 $u-1$ 后仍为 $O(1)$。验证如下。$p^a\le\sqrt B$ 的高次幂有 $X/p^a\ge B^{u-1/2}$，由指数尾和高次幂倒数和贡献有界。更大高次幂倒数和 $O(B^{-1/4})$。一次项用 $\sum_{p\le B}1/p=t+O(1)$ 相减。$X/p\ge B$ 时替入综述的公式，所有相对误差付 $O(u t\log(1+u)/L)=o(1)$。$X/p<B$ 时用 $\psi(X/p)=1+O(p/X)$，总误差 $O(B/(XL))$，且 $u<2$。主项用
$$
 (u-1)|\rho(u-v)-\rho(u)|\le v,\qquad 0\le v\le1
$$
（由 $s\rho'(s)=-\rho(s-1)$），取 $v=\log p/L$ 并求和。这就控住交叉项。故
$$
 X^{-1}\sum_{n\le X,\ P^+(n)\le B}g_0(n)^2=t^2(1-u)^2\rho(u)+O(t).
$$
除以 $\|g_0\|_U^2=t+O(1)$ 得 (11)。

**峰值位置。** $F(u)=\rho(u)(u-1)^2$ 的导数在 $u>1$ 与 $G(u)=2u\rho(u)-(u-1)\rho(u-1)$ 同号。$1<u\le2$ 时 $G=u+1-2u\log u>0$。$u\ge3$ 时 $u\rho(u)=\int_{u-1}^u\rho(s)\,ds<\rho(u-1)$，故 $G<0$。中间区间有
$$
 G''(u)=-2\rho(u-1)/u+3/(u-1)>0 ,
$$
因此只有一个根 $u_*$。由 [energy.py](energy.py) 的有理区间计算，
$$
 2.188611747084<u_*<2.188611747085,\qquad
 .317350505503<F(u_*)<.317350505505 .
$$
计算使用 $\log x$ 的反双曲正切级数，以及
$\rho(2+z)=1-\log(2+z)+\int_0^z\log(1+s)/(2+s)\,ds$。$0\le z\le1/2$ 时对后一积分用交错展开，$c_1=1/2,\ c_j=(1/j+c_{j-1})/2$，项为 $(-1)^{j-1}c_j z^{j+1}/(j+1)$，下一项界定余项。峰值描述 (11) 主项随尺度的最大位置。有限 $B$ 的极大点允许偏离它。
