# [B] X51 · Poisson 逐层容量的零点恢复与立方根过渡

[推过] 独立审查 [graph-transfer.md](graph-transfer.md) §3 时所得。基线 d2b148b。原来的同矩下界可以加强，允许有号估计时上界也能跟到同一尺度。反射素数图的结论见第 8 节。正交平方与有号估计的价格分开计。

## 1　问题和结论

给定实数 $\lambda>0$，写 $h_j=\lambda^j/j!$。令 $J$ 为正整数或无穷。允许任意实表 $0\le b_j\le h_j$，$0\le j\le J$。已知 $\sum j^i b_j$，$0\le i\le k$，目标为 $b_0$。取 $0^0=1$。定义

$$
 \delta_{k,J}=\max\{|b_0-b'_0|:\ b,b'\text{ 合法且全部上述矩相等}\}.
$$

它是最坏歧义直径。容许任意非线性方法，最优一致绝对误差为 $\delta_{k,J}/2$，因为每个观测纤维上的目标像是闭区间，可取中点。无限情形的紧性来自坐标盒及阶乘尾的一致收敛。

令 $n=k+1,w=\lambda^{1/3}$，定义

$$
 \Psi_\lambda(n)=
 \begin{cases}
 0,&n\le2\lambda,\\
 n\,\operatorname{arcosh}(n/(2\lambda))-\sqrt{n^2-4\lambda^2},&n>2\lambda.
 \end{cases}
$$

**定理。** 当 $\lambda$ 充分大，任意整数 $k\ge0$，对 $J=\infty$ 或 $J\ge\max(\lceil\lambda^2\rceil,2n)$ 一致有绝对常数双侧界

$$
 \boxed{\displaystyle
 \delta_{k,J}\asymp
 \sqrt{\frac{\lambda}{\lambda+n}}\,\exp(-\Psi_\lambda(n)).} \tag{A}
$$

在 $J=\lceil\lambda^2\rceil$ 且 $k$ 继续增大超出上述范围时，误差随 $k$ 不增，$k\ge J$ 后插值精确。以下三个推论适用于 $J=\infty$ 或 $J\ge\lceil\lambda^2\rceil$。

1. 最优一致误差为 $o(1)$ 当且仅当 $(k-2\lambda)/\lambda^{1/3}\to+\infty$。
2. 给定 $A>0$，使 $\delta_{k,J}\le\lambda^{-A}$ 的最小次数为
   $$
   2\lambda+\lambda^{1/3}\big((3A/2)\log\lambda\big)^{2/3}(1+o(1)).
   $$
   这里 $1+o(1)$ 只乘第二项。由 $\Psi'_\lambda(u)=\operatorname{arcosh}(u/(2\lambda))$ 对 $u>2\lambda$ 积分，当 $u=2\lambda+t w$ 且 $0<t=o(w^2)$ 时得 $\Psi_\lambda(u)=\tfrac23t^{3/2}(1+O(t/w^2))$。
3. 存在绝对常数 $C$，若 $k\le 2\lambda-Cw$，则 $\delta_{k,J}=1$，两张表的零格可以恰为 $0,1$。第 6 节给出用 Airy 函数描述的更细充分条件。此处未求完整的临界极限函数，也未断言第 3 项的最小常数。

若要求估计多项式在整个 $[0,\infty)$ 非负，次数 $2m$ 的最佳正格损失恰为 $e^\lambda/\sum_{i\le m} h_i-1$（无限支撑），由 Charlier 端点评估及半轴平方分解得出，见原稿 §2.1。此时 $o(1)$ 对应 $(m-\lambda)/\sqrt\lambda\to+\infty$。式 (A) 允许正负相消的系数，损失仍取所有正格的绝对值之和。

## 2　有号多项式与 Wiener 范数

设 $E_{k,J}=\inf_{\deg p\le k,\ p(0)=1}\sum_{j=1}^J h_j |p(j)|$。有

$$
 \delta_{k,J}=\min(1,E_{k,J}). \tag{B}
$$

上界将 $p$ 作用在两表之差。反向取 $c=\min(1,E_{k,J})$。多项式取值向量 $(h_j p(j))_{j\ge1}$ 上的线性泛函 $p\mapsto c p(0)$ 在 $\ell^1$ 范数下至多为 1。延拓后得 $c p(0)=\sum_{j\ge1}e_j p(j)$，$|e_j|\le h_j$。给零格置 $-c$，正负部分即为两表。下文另给不经延拓的显式对手。

把 $p(x)=\sum_{i=0}^k p_i (x)_i$ 写成下降阶乘基。则

$$
 F(z)=\sum_{j\ge0}h_j p(j)z^j=e^{\lambda z}\sum_{i=0}^k p_i(\lambda z)^i.
$$

约定 $D=z\partial_z$。在圆周的 Wiener 代数 $\mathcal W$ 中，$\|f\|_{\mathcal W}$ 为所有 Laurent 系数绝对值之和，$\Pi_+,\Pi_-$ 分别保留严格正频和非正频。令

$$
 U(z)=e^{\lambda(z-z^{-1})}=\sum_{r\in\mathbb Z}J_r(2\lambda)z^r,\qquad A(z)=F(-z).
$$

$|U|=1$ 于单位圆。寻找一个次数不超过 $k$ 的实多项式 $p$，等价于寻找非负频 $A\in\mathcal W$，$A_0=1$，使 $UA$ 在 $r\ge n$ 无频率。因为 $e^{\lambda z}A=e^{\lambda/z}UA$ 左边仅有非负频，右边仅有 $\le k$ 频，所以恰是多项式。反向代回 $A(-z)$ 即可。此时

$$
 \|A-1\|_{\mathcal W}=\sum_{j\ge1}h_j |p(j)|.
$$

这里采用贝塞尔函数的[生成式 10.12.1](https://dlmf.nist.gov/10.12.E1)。符号核对为 $A_j=(-1)^j h_jp(j)$，$[z^r]UA=\sum_j(-1)^j h_jp(j)J_{r-j}(2\lambda)$。

## 3　两条贝塞尔估计

以下写 $J_m=J_m(2\lambda)$。变更参数时同步变更 $w$。若 $n>2\lambda$，设

$$
 \tau=\operatorname{arcosh}(n/(2\lambda)),\quad
 H=2\lambda\sinh\tau=\sqrt{n^2-4\lambda^2}.
$$

**圆的选择。** 在 $|z|=e^\tau$ 上抽系数得

$$
 J_m=\frac{e^{-\Psi_\lambda(n)-\tau(m-n)}}{2\pi}
 \int_{-\pi}^{\pi} e^{-H(1-\cos u)}e^{i(n\sin u-mu)}\,du.
$$

故 $H\ge1$ 时

$$
 |J_m|\ll H^{-1/2}e^{-\Psi_\lambda(n)-\tau(m-n)}. \tag{C}
$$

若 $0<\tau\le1$，在同一积分插入 $e^{\tau+iu}-e^{-\tau-iu}$，其绝对值 $\ll\tau+|u|$，有

$$
 |J_{m-1}-J_{m+1}|\ll H^{-1/2}(\tau+H^{-1/2})
 e^{-\Psi_\lambda(n)-\tau(m-n)}. \tag{D}
$$

可取充分大绝对常数 $C_0$，使 $n\ge2\lambda+C_0w$ 时

$$
 J_n\gg H^{-1/2}e^{-\Psi_\lambda(n)}. \tag{E}
$$

确实，$m=n$ 时若去掉相位，积分为正且 $\asymp H^{-1/2}$。相位的改动绝对值至多 $O(n\int |u|^3 e^{-cHu^2}\,du)=O(n/H^2)$。相对误差 $O(n/H^{3/2})$ 在 $n\le3\lambda$ 为 $O(C_0^{-3/4})$，在 $n>3\lambda$ 为 $O(\lambda^{-1/2})$。增大 $C_0$ 即得。这避免把固定 Airy 自变量的公式误用于发散区间。

**相隔偶数步的差。** 对正偶数 $b$，一致有

$$
 \sup_{m\in\mathbb Z}|J_m-J_{m+b}|\ll \sqrt{b/\lambda}. \tag{F}
$$

在单位圆上积分，相位 $2\lambda\sin u-mu$，振幅 $1-e^{-ibu}$。记 $s$ 为 $u$ 到 $\pi\mathbb Z$ 的距离。对 $s\ge1/b$，拆开两项各用二阶导数检验，二阶导数绝对值 $\gg\lambda/b$。对 $s\le1/b$，在每个 $s\asymp r$ 的二倍小段，因 $b$ 为偶数，振幅上界和总变差均为 $O(br)$，二阶导数绝对值 $\gg\lambda r$。同一检验与分部积分给出 $O(b\sqrt{r/\lambda})$。几何求和即得 (F)。二阶检验仅用到导数单调且 $|\phi''|\ge D$ 的一段上，删去 $|\phi'|\le\sqrt D$ 的长 $O(D^{-1/2})$ 部分，剩下两段各分部积分一次。

## 4　显式等矩对手和有限截断

先取 $n\ge2\lambda+C_0w$。令 $b=2\lceil C_1/\tau\rceil$，$C_1$ 足够大。由 (C)、(E) 得 $J_n-J_{n+b}\gg H^{-1/2}e^{-\Psi_\lambda(n)}$。取

$$
 B_b=\sup_{m\in\mathbb Z}|J_m-J_{m+b}|,\qquad
 d_j=(-1)^j h_j\frac{J_{n-j}-J_{n+b-j}}{B_b}.
$$

可整体改号。由第 2 节取 $UA$ 在 $n,n+b$ 的两项相减，对所有次数不超过 $k$ 的 $p$，有 $\sum_{j\ge0}d_jp(j)=0$。$|d_j|\le h_j$，取正负部分。由 (F)，

$$
 |d_0|\gg\sqrt{\lambda/(bH)}\,e^{-\Psi_\lambda(n)}
 \asymp \sqrt{\lambda/(\lambda+n)}\,e^{-\Psi_\lambda(n)} .
$$

末步在 $\tau\le1$ 时用 $b\asymp\tau^{-1}$、$H\asymp\lambda\tau$，在 $\tau>1$ 时用 $b\asymp1$、$H\asymp n$。若 $n$ 较小，直接将两个被提取的频率改成 $n'=\lceil 2\lambda+C_0w\rceil$ 和 $n'+b$，它们仍大于 $k$。右侧损失至多一个绝对常数。

**有限修补。** 现在只允许 $0,\ldots,J$。令 $\eta=\min(1,\lambda/n)$，$\nu=\lambda-\eta$。用 $\nu$ 替代 $\lambda$ 生成以上对手，$n$ 保持不动，必要时仍向右移到 $n'$。因
$|\partial_\lambda\Psi_\lambda(n)|=\sqrt{n^2-4\lambda^2}/\lambda$ 在作用区内成立，区外导数为 0，改参对最终下界只损失常数因子。正格 $j$ 至少留有 $h_j\eta/\lambda$ 容量。

删去 $j>J$ 后，对 $i=1,\ldots,n$ 加
$$
 \sum_{j>J}d_j\,\ell_i(j),\quad
 \ell_i(j)=(-1)^{n-i}\binom{j-1}{i-1}\binom{j-i-1}{n-i}.
$$
这是节点 $1,\ldots,n$ 的 Lagrange 基在 $j>J$ 处的值。被删去的矩全部补回，零格不动。每个修补的绝对值至多
$$
 \sum_{j>J}(4\lambda)^j/j!
 \le \exp[-J\log(J/\lambda)+O(J)].
$$
因 $n\le J/2$，$J\ge\lambda^2$，$1\le i\le n$ 上的容量余量至少为
$$
 (\lambda+n)^{-1}\min(1,(\lambda/n)^n)
 \ge (\lambda+n)^{-1}\exp[-(J/2)\log(J/\lambda)] .
$$
故对充分大 $\lambda$ 可行。这个改参消除了在另一个正格亦取到贝塞尔最大值时的饱和问题。

## 5　平滑频率截断给出的反向界

只需控制 $n\ge2\lambda+C_0w$。未达此处直接用 $\delta\le1$。令 $\chi$ 为频率乘子，$\chi_r=1$ 对 $r\ge n$，$\chi_r=0$ 对 $r\le n-D_0$。先设 $0<\tau\le1$，取 $D_0=\lceil1/\tau\rceil$。中间取一个固定 $C^2$ 升阶函数的伸缩，故一阶、二阶差分分别是 $O(\tau)$ 和 $O(\tau^2)$。定义
$$
 T f=U^{-1}\chi(Uf).
$$

**列估计。** 在非正频子空间上，$T$ 作为到全 $\mathcal W$ 的算子满足
$$
 \|T\|\ll e^{-\Psi_\lambda(n)}. \tag{G}
$$
只需估每个 $z^{-l}$，$l\ge0$。先剥去模长为 1 且不改变系数绝对值和的 $z^{-l}$，所余为
$$
 f=U^{-1}g,\qquad g=\sum_m\chi_{m-l}J_m z^m.
$$
置 $E=e^{-\Psi_\lambda(n)}$。因 $\tau D_0=O(1)$，(C) 和 Parseval 给出 $\|f\|_2=\|g\|_2\ll E/\sqrt{H\tau}$。此处及下文可省去更好的 $e^{-\tau l}$。由 $DU=\lambda(z+z^{-1})U$，有 $mJ_m=\lambda(J_{m-1}+J_{m+1})$。所以 $U Df$ 的第 $m$ 项恰为
$$
 \lambda\big[(\chi_{m-l}-\chi_{m-1-l})J_{m-1}
       +(\chi_{m-l}-\chi_{m+1-l})J_{m+1}\big].
$$

合并两项时保留二阶差分乘 $J_{m+1}$ 和一阶差分乘 $J_{m-1}-J_{m+1}$。由 $H^{-1/2}\ll\tau$（因 $\lambda\tau^3\gg1$）及 (C)、(D) 得
$$
 \|Df\|_2\ll\lambda\tau^2 E/\sqrt{H\tau}.
$$
取 $D_1=\lambda\tau^2\gg1$。以 $1+(j/D_1)^2$ 加权作 Cauchy，
$$
 \|f\|_{\mathcal W}\ll
 \sqrt{D_1}\left(\|f\|_2+D_1^{-1}\|Df\|_2\right)
 \ll E
$$
因为 $H\asymp\lambda\tau$。这证明 (G)。若此处把两项取绝对值后再加，将损失一次差分。

若 $\tau>1$，直接取 $\chi_r=1_{r\ge n}$。同一加权 Cauchy 及 $\|DU^{-1}\|_2\le2\lambda$ 给 $\|U^{-1}\|_{\mathcal W}\ll\sqrt\lambda$。由 (C) 几何求和，$\|\chi(Uz^{-l})\|_{\mathcal W}\ll E/\sqrt n$，故 $\|T\|\ll E\sqrt{\lambda/n}$。

**消去高频。** 增大 $C_0$ 后，上述列界给出 $\|T\|\le1/2$，此处定义域仍限制在非正频。用收敛级数求唯一的非正频 $Z$，
$$
 Z=\Pi_-T(1+Z),\qquad A=1-\Pi_+T(1+Z).
$$
于是 $A=1+Z-T(1+Z)$，$UA=(1-\chi)(U(1+Z))$。$A$ 常数项为 1，没有负频，$UA$ 的 $r\ge n$ 项全零。所有算子保实系数。由第 2 节，
$$
 E_{k,\infty}\le\|A-1\|_{\mathcal W}\le2\|T\|
 \ll \sqrt{\lambda/(\lambda+n)}\,e^{-\Psi_\lambda(n)}.
$$
截断到有限 $J$ 只会减小这项上界。定理 (A) 得证。

## 6　完全翻转与过渡点

取 $a_*$ 为 $\operatorname{Ai}'$ 最靠近零的负实根，约 $-1.01879$。对 $\nu\to\infty$，令 $m_*$ 为任一个使 $|J_m(2\nu)|$ 最大的非负整数。则
$$
 m_*=2\nu+(a_*+o(1))\nu^{1/3}. \tag{H}
$$

给出范围核对。写 $w_\nu=\nu^{1/3}$，$t=(m-2\nu)/w_\nu$。当 $t$ 在任意固定紧区间内，

$$
 w_\nu J_m(2\nu)=\operatorname{Ai}(t)+o(1)
$$

一致成立。由单位圆积分取 $u=y/w_\nu$，有界 $y$ 上相位收敛到 $-y^3/3-ty$。在 $R/w_\nu\le|u|\le\pi$ 把区间按符号分开，取 $R$ 充分大于 $1+\sqrt{|t|}$，相位导数单调且绝对值 $\gg w_\nu R^2$。尾积分乘 $w_\nu$ 后为 $O(R^{-2})$，Airy 积分余尾亦然。见 [DLMF 9.5.1](https://dlmf.nist.gov/9.5.E1) 与 [10.19.8](https://dlmf.nist.gov/10.19.E8)。这里只在固定紧区间使用过渡极限。

$t\ge1$ 时，在半径 $e^{1/w_\nu}$ 上积分得 $w_\nu |J_m(2\nu)|\ll e^{-t}$。若 $t\le-1$ 且 $m\ge0$，令 $u_0=\arccos(m/(2\nu))$。在 $[u_0/2,\pi-u_0/2]$ 上二阶导数绝对值 $\gg\nu u_0$，两个端段的一阶导数绝对值 $\gg\nu u_0^2$ 且单调。因 $\nu u_0^3\gg1$，得 $w_\nu|J_m(2\nu)|\ll |t|^{-1/4}$。两端界使最大点留在固定紧区间。对 $x<0$，
$$
 \frac d{dx}\left(\operatorname{Ai}(x)^2-\operatorname{Ai}'(x)^2/x\right)
   =\operatorname{Ai}'(x)^2/x^2 .
$$
故导数为零的负实点上，绝对极值向右严格增加。结合 Airy 函数在正轴上正且衰减以及[实零点次序](https://dlmf.nist.gov/9.9)，知 $|\operatorname{Ai}|$ 在 $a_*$ 唯一取全局最大值，得 (H)。

在第 4 节改参为 $\nu=\lambda-1$。若 $\limsup(k-2\lambda)/w<a_*$，则 $m_*>k$。用**单个**频率 $m_*$，
$$
 d_j=(-1)^j\frac{\nu^j}{j!}\frac{J_{m_*-j}(2\nu)}{J_{m_*}(2\nu)}.
$$
由 $J_{-m}=(-1)^mJ_m$ 知满足全部容量。零格恰为 1，有限修补亦不改它。故 $\delta=1$。若 $(k-2\lambda)/w\to t\ge a_*$ 有限，改取分子频率 $k+1$，分母仍取最大绝对值，得
$$
 \liminf\delta_{k,J}\ge \operatorname{Ai}(t)/\operatorname{Ai}(a_*).
$$
这是单频下界，未证明它是过渡函数。定理 (A) 的上、下界均不依赖 (H) 的精确常数。

## 7　另一个直接下界

只求比 $2\lambda$ 低 $O(\sqrt\lambda)$ 时完全翻转，可避开贝塞尔函数。对 $0<a\le1$，取圆弧上的对称概率测度，令 $u=\sin(t/2)=a\cos v$，$v$ 在圆周均匀，$t\in[-\pi,\pi]$。则 $\mathbb E\cos t=1-a^2$，对任意复数 $\xi$ 有

$$
 \mathbb E\log|1-\xi e^{it}|\ge\log a.
$$

先设 $\xi=e^{is}$，配对 $t,-t$ 得左边为 $\log 2+\mathbb E\log|u-\sin(s/2)|$。后一个期望由 Jensen 公式作用于 $z^2-2z\sin(s/2)/a+1$ 得下界 $\log(a/2)$。$|\xi|<1$ 时对边界取 Poisson 平均，边界对数奇点可积；$|\xi|>1$ 时提出模长并取共轭倒数。

令 $F=e^{\lambda z}P(z)$ 如第 2 节。依次对 $P(0)=1$ 的各因子使用此式，得
$$
 \log\|F\|_{\mathcal W}\ge \lambda(1-a^2)+k\log a .
$$
当 $0<k\le2\lambda$，取 $a^2=k/(2\lambda)$，右边至少为 $(2\lambda-k)^2/(8\lambda)$。若 $J\ge\lambda^2$，令 $U_J=\sum_{j=0}^Jh_j|p(j)|$，因 $h_i\ge1$ 对 $i\le k$ 成立，Newton 插值给 $|p(j)|\le3^j U_J$。故截掉的尾巴为 $o(U_J)$，一致于上述 $k$。这给出 $k\le2\lambda-(\sqrt{8\log2}+\varepsilon)\sqrt\lambda$ 时 $\delta_{k,J}=1$。相对于原稿此处先消除了 $\sqrt{\log\lambda}$，再由第 6 节缩至立方根。

## 8　带回公因子星形读数的价格

[推过] 沿用原稿 $\lambda=\log\log N+10$，或上取整使有限程序全用有理数。取 $A=10$，令
$$
 k=\left\lceil 2\lambda+C\lambda^{1/3}(\log\lambda)^{2/3}\right\rceil,\qquad
 C>(3A/2)^{2/3}.
$$
由 (A)、(B) 可取实多项式 $p(0)=1$，$\sum_{j\ge1}h_j|p(j)|\le\lambda^{-A}$。此处 $p$ 是估计多项式，与原稿中同名素数无关。下面说明替换原稿中的 $P$ 时用到的估计。

* $h_i\ge1$ 对 $0\le i\le k$ 充分大时成立，因为 $k/\lambda\to2<e$，Stirling 公式及 $h_i$ 的单峰性即可。于是 $|p(i)|\le1$，$|\Delta^i p(0)|\le 2^i$ 对 $i\le k$ 成立。Newton 展开给所有非负整数 $j$ 有 $|p(j)|\le3^j$。
* 对 $x\ge0$，在 $|z|=1/2$ 上用 $(1+z)^x$ 和 $(1+z)^x\log(1+z)$ 提系数，得 $|p'(x)|\ll4^k(3/2)^x$。对复数 $|x|\le1$ 同理估 $|p(x)|\ll4^k$，故幂基系数均为 $(\log N)^{O(1)}$。这些界恢复原稿 (3) 的求导、重复叶去重和对乘积截止的误差预算。
* 原稿 (4) 在 $j\ge1$ 上的容量放大为 $O(S\lambda^4)$。整体以 $M/L$ 为单位，正格误差为 $O(S\lambda^{4-A})+o(1)=o(1)$。非平方自由行的处理照旧。原稿 §4.2 将外层估计中的 $g(n)$ 改用 $|p(\omega(n))|$ 作上界，卷积等式仍取带符号的 $p$，内核不变。由 $|p(1)|\le\lambda^{-A-1}$ 得 §4.1 的系数 $1-p(1)=1+O(\lambda^{-A-1})$，因此 (5) 截止漂移保持。
* 这样取得 $\sum_v p(X_v)=G_0+o(M/L)$，阶数由 $2\lambda+O(\sqrt{\lambda\log\lambda})$ 缩为上面的 $k$。全半轴非负性不随之保留。若要有号读数作单边认证，还必须支付显式误差，或保留原稿的平方方案。抽象对手没有构造成真实整数图，不能把下界转给任意图操作。

**取系数的实际工作。** 可令 $\lambda$ 为上取整的整数，$J=\lceil\lambda^2\rceil$。有限问题以 $k$ 个多项式自由系数和 $J$ 个正格绝对值上界变量写成有理线性规划，$O(J)$ 行。单个 $h_j$ 或评价系数的位数 $O((J+k)\log(J+\lambda))$。有限最优损失至多为无限上界。由 Newton 尾估计额外损失至多 $\sum_{j>J}(3\lambda)^j/j!$。可进一步使用第 9 节整数证书复核。程序中的逐根换位没有给出多项式迭代次数保证。以上价格只核算系数和已得矩的线性读出。从原始整数生成带权边和全部高阶矩的成本，以及证明大模数有号余段的成本，仍由原问题承担。

## 9　数值复核

[数值] [标准库脚本](graph-review-airy.py) 仅以 Decimal 选择候选。有限 $J=\lambda^2$ 的等矩、容量、估计系数损失和最优性复核均使用整数或有理数。读数见 [JSON](graph-review-airy.json)。命令在仓库根运行。

~~~sh
python3 -B experiments/X51/reviews/graph-review-airy.py --check
~~~

给定 $k$ 个互异整数零点 $R$，令 $p(j)=\prod_{r\in R}(r-j)/\prod r$。逐一更换零点时，以 $1/r$ 作变量，绝对值损失的最小值在相应加权中位数取得。为避免依据搜索过程宣称最优，最后另验 $k$ 个方向 $j\prod_{s\ne r}(s-j)$。它们在其它零点和原点消失，且在 $r$ 不为零，恰构成自由系数空间的一组基。每个方向上非零格的导数绝对值不超过对应零点权重乘该方向的取值绝对值，就可分别取各零点的次梯度使总次梯度为零。这是全局最优证书。

Bessel 对手将 $\nu=\lambda-1$ 的近似数组取整，以整数插值重算 $1,\ldots,k+1$，直接验各阶矩与每一格容量。Wiener 候选由有限矩阵近似，未收敛的短迭代改用直接消元；最后把次数不超过 $k$ 的多项式系数定为有理数，重算每个正格的绝对损失。表中最后一列是未截于 1 的估计损失。

| $\lambda$ | $k$ | 显式对手 | 精确最优歧义 | 有号候选 |
|---:|---:|---:|---:|---:|
| 8 | 12 | 0.888414 | 1.000000 | 2.443015 |
| 8 | 16 | 0.118144 | 0.471408 | 0.770073 |
| 8 | 20 | 0.003648 | 0.033866 | 0.057471 |
| 16 | 27 | 0.997253 | 1.000000 | 2.656957 |
| 16 | 32 | 0.194143 | 0.535417 | 0.879122 |
| 16 | 37 | 0.008069 | 0.042994 | 0.083368 |
| 24 | 42 | 1.000000 | 1.000000 | 2.915991 |
| 24 | 48 | 0.233340 | 0.573141 | 0.938660 |
| 24 | 54 | 0.009139 | 0.041328 | 0.076096 |

有限候选与渐近常数有所不同。九组内显式对手均不越过精确歧义，有号候选的损失均不低于最优损失。$\lambda=24,k=42$ 的显式对手实现完全翻转。

## 10　已有对象与比较范围

* 原稿的 $C_j$ 是 [DLMF 18.23.5](https://dlmf.nist.gov/18.23.E5) 的 Charlier 多项式乘 $h_j$。半轴非负滤波由正交平方给出。本稿的双表容量允许两张表有相同但可变的前矩，且两表分别受每格容量限制。[非负整数截断矩问题](https://arxiv.org/pdf/1504.02989#page=8)和 [k 重独立位的端点极值](https://arxiv.org/pdf/2407.18688#page=2)通常指定矩并允许正质量自由重排。若把本稿带符号差加减到 $h$，可得到两张与 $h$ 同矩的表，但每项还受 $2h_j$ 限制。仅给无上界单表问题的极值不足以求式 (A)。
* 同一指数符号、离散 Bessel 核及 Toeplitz 行列式的关系直接见 [Borodin–Okounkov，Example 1 (4.1)–(4.3)](https://arxiv.org/pdf/math/9907165#page=7)。把本题改成最小化 $\sum h_j^2 p(j)^2$ 时，Parseval 给出圆上权 $e^{2\lambda\cos t}$ 的正交多项式范数；Gram 行列式商 $D_{k+1}/D_k$ 对应包含零格的最小平方和。第 5 节的硬截断在非正频的矩阵元是 $\sum_{r\ge n}J_{r+i}(2\lambda)J_{r+j}(2\lambda)$，所以不能把 Bessel 核或立方根过渡本身当作新对象。
* [Baik–Deift–Johansson Theorem 1.1](https://arxiv.org/pdf/math/9810105#page=2) 已给出最长递增子序列的 $2\sqrt N$ 中心与 $N^{1/6}$ 波动，取 $N$ 约为 $\lambda^2$ 就是此处的量纲。该分布极限与 Wiener 系数绝对值和不同。本文实际检验的是逐项有界对手、平滑频率截断下的 $\ell^1$ 算子估计、有限表修补和有号价格。

其余查重与原始材料的独立审核见同目录 graph-review-prior.json。
