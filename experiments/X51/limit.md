# 临界带内还看不见多少

[B] X51　[推过]　由两个观察接口的差得到一个连续极值问题。

## 1　量词

设 $\lambda\to\infty$，$w=\lambda^{1/3}$，$h_j=\lambda^j/j!$。允许任意两张实表 $0\le b_j,b'_j\le h_j$，$0\le j\le J$。固定它们的 $0$ 至 $k$ 次幂矩逐项相等，写 $\delta_{k,J}(\lambda)$ 为 $|b_0-b'_0|$ 的最大可能值。这里的“固定”只要求两份读数相同，允许对手自己挑选这份读数。最小最坏绝对误差为 $\delta/2$，因为每个读数组的可行目标是一个紧区间。

[双侧界和有限证书](reviews/graph-review-airy.md)定位了转折尺度。[整数非负的另一路](reviews/airy-check.md)给出一侧显式滤波。本篇求尺度内的极限。令 $\mathcal A$ 表示与 $\operatorname{Ai}$ 卷积，约定
$$
 (\mathcal A\mu)(u)=\int \operatorname{Ai}(u-x)\,d\mu(x).
$$

**命题。** 取 $J=\infty$ 或 $J\ge\lceil\lambda^2\rceil$。若 $(k-2\lambda)/w\to t\in\mathbb R$，则
$$
 \boxed{\quad\delta_{k,J}(\lambda)\longrightarrow
 D(t)=\min_{\mu}\{\|\mu\|_{\rm TV}:\quad
  \mathcal A\mu(u)=\operatorname{Ai}(u)\quad\forall u>t\}\quad} \tag{1}
$$
其中 $\mu$ 遍历 $[0,\infty)$ 的有限实符号测度，允许在零点有原子。$D$ 非增，局部 Lipschitz。收敛对紧的 $t$ 区间一致。等价地，
$$
 D(t)=\sup\frac{|\sum_i a_i\operatorname{Ai}(u_i)|}
 {\sup_{x\ge0}|\sum_i a_i\operatorname{Ai}(u_i-x)|},
 \qquad u_i>t,\quad a_i\in\mathbb R, \tag{2}
$$
只取有限个点和非零分母。在 $C_0([0,\infty))$ 上，对上述函数的线性包限制零点评价，作等范数延拓，表示测度即得 (2)，也给出 (1) 中最小值的存在性。每个核在正无穷消失这一点很重要。$\delta_0$ 一直是可行测度。

[Seco–Téllez 定义 1.3](https://arxiv.org/pdf/2001.02130#page=2)给出下文所用的多项式逼近问题的一般形式。[Borodin–Okounkov–Olshanski 命题 4.3](https://arxiv.org/pdf/math/9905032#page=27)给出同一类离散 Bessel 核在边缘的迹范数极限。这里要从系数绝对值和进入测度总变差，还要处理逃往第二个转折点的质量和半轴边界。下面直接给推导。

## 2　从矩到截断

在整数频率上，以 $e_j=z^j$ 表示基向量，$P_-$ 表示严格负频投影。实系数可用复数圆周函数计算。设
$$
 U=\exp(\lambda(z-z^{-1})),\quad U_m=J_m(2\lambda),\quad
 x_j=j/w,\qquad s_m=(m-2\lambda)/w .
$$
$U$ 在单位圆模为 1。在 $\ell^2(\mathbb Z)$ 上用同一符号表示卷积矩阵。由[生成式](https://dlmf.nist.gov/10.12.E1)及下降阶乘基，有
$$
 \delta_{k,\infty}=\inf \|e_0-A\|_1,\quad
 P_- A=0,\qquad (UA)_m=0\quad(m>k).                 \tag{3}
$$
事实上右边的可行 $A$ 恰是 $e^{-\lambda z}P(z)$，$\deg P\le k$，因 $e^{\lambda z}A=e^{\lambda/z}UA$ 只能有 $0,\ldots,k$ 次。其系数为 $(-1)^jh_jp(j)$，$\deg p\le k$。从有限矩等式的对偶，右端正是求两表零格差的最大值。也可把 $p(0)$ 固定后用 [Wiener 版推导 §2](reviews/graph-review-airy.md) 的延拓证明。最优解存在，因逼近空间有限维。

在临界带上，只求有限 $J$ 时用同一对偶截断误差和。取损失至多 1 的最优 $p$。$h_j\ge1$ 对 $j\le k$ 成立，故前 $k+1$ 个 $|p(j)|\le2$。牛顿展开给所有非负整数 $j$ 有 $|p(j)|\le2\cdot3^j$。补回 $j>J$ 的损失为 $o(1)$，一致于紧的 $t$ 区间。以下只用 (3)。

## 3　两端的转折与下界

记 $\nabla a_m=a_{m+1}-a_m$。任取固定 $c>0$，在半径 $e^{c/w}$ 的圆上提系数，插入 $(z^{-1}-1)^r$。由 $1-\cos u\gg u^2$，对 $r=0,1,2$ 一致有
$$
 |\nabla^r U_m|\le C_{c,r}\,w^{-1-r}e^{-cs_m}.
 \tag{4}
$$
确实 $2\lambda\sinh(c/w)=2cw^2+c^3/3+O_c(w^{-2})$，剩下的是宽度 $1/w$ 的高斯积分。若 $s_m\to s$ 有限，在同一圆上取角 $y/w$，乘 $w^{1+r}$ 后逐点被积函数趋向
$$
 (-c-iy)^r\exp\{(c+iy)^3/3-s(c+iy)\}.
$$
高斯支配和 [Airy 积分](https://dlmf.nist.gov/9.5)给极限 $\operatorname{Ai}^{(r)}(s)$，在紧区间一致。还有
$$
 \lim_{R\to\infty}\limsup_{\lambda\to\infty}
  \sup_{m\ge0,\ s_m<-R}w|U_m|=0.
 \tag{5}
$$
[同目录独立证明 §6](reviews/graph-review-airy.md) 在 $u_0=\arccos(m/(2\lambda))$ 两边分别用一阶、二阶积分估计，给出 $O(|s_m|^{-1/4})$。合并 (4)、(5) 与紧区间一致收敛，有 $\sup_{m\ge0}w|U_m-U_{m+1}|=o(1)$。

取 (3) 的最优解，把 $e_0-A$ 的第 $j$ 个系数放在 $x_j$，得总变差至多 1 的测度。沿实现下极限的子列再取弱星收敛子列，记极限为 $\mu$。对任意 $s>t$，选 $m$ 使 $s_m\to s$。把 $UA$ 在 $m$ 与 $m+1$ 的两个零式相加，乘 $w/2$。对每个固定紧区间上的 $x_j$，核趋向 $\operatorname{Ai}(s-x_j)$。当 $x_j$ 很大且 $m-j\ge0$，(5) 使核一致小。当 $m-j<0$，用 $U_{-r}=(-1)^rU_r$，两项之和成为相邻差，也一致小。这个相邻平均消除了 $j$ 靠近 $4\lambda$ 的另一处转折。由此得到 $\mathcal A\mu(s)=\operatorname{Ai}(s)$，再用总变差下半连续性，
$$
 \liminf\delta_{k,\infty}\ge D(t).                       \tag{6}
$$

## 4　有界代价的负频修补

取固定的光滑实函数 $0\le\chi\le1$，在 $(-\infty,a]$ 为零，在 $[b,\infty)$ 为 1，$a<b$。在频率 $m$ 用 $\chi_m=\chi(s_m)$，设
$$
 T=U^*\chi U,\quad M e_j=j e_j,\qquad
 B(v)=\sqrt w\|v\|_2+w^{-1/2}\|Mv\|_2.
$$
加权 Cauchy 给 $\|v\|_1\ll B(v)$。下面所有常数可以依赖固定的 $\chi$。

**间隙。** 在严格负频上，$\|P_- T P_-\|_{2\to2}\le1-c_0$，其中 $c_0>0$ 与充分大的 $\lambda$ 无关。将两端的坐标分别等距嵌为长度 $1/w$ 的阶梯函数，左端点为 $x_j,s_m$。$\sqrt\chi U P_-$ 的核是 $w\sqrt{\chi_m}U_{m-j}$。由 (4) 和转折极限，它在 Hilbert–Schmidt 范数下收敛至
$$
 1_{x<0}\sqrt{\chi(s)}\operatorname{Ai}(s-x).
$$
所需的平方可积支配直接来自 $s\ge a-O(1),x<0$ 上的 $C e^{-(s-x)}$。极限算子紧。$\mathcal A$ 由 Airy 积分是模为 1 的傅里叶乘子。若极限算子范数为 1，则有一个非零负半轴 $L^2$ 输入，其变换在 $s<a$ 为零。变换为整函数，因为在任意紧复集上，固定竖线的 Airy 积分给 $|\operatorname{Ai}(s-x)|\ll e^x$ 对 $x<0$ 成立。解析延拓及酉性排除此输入。

**列的代价。** 记 $v=U f$。由 $m U_m=\lambda(U_{m-1}+U_{m+1})$，
$$
 (UMTf)_m=\chi_m(UMf)_m+
 \lambda[(\chi_m-\chi_{m-1})v_{m-1}+(\chi_m-\chi_{m+1})v_{m+1}].
 \tag{7}
$$
方括号用二阶差分乘 $v_{m+1}$ 和一阶差分乘 $v_{m-1}-v_{m+1}$。代入 (4)，对 $j\le0$ 有
$$
 B(Te_j)\ll (1+|j|/w)e^{j/w},\qquad
 B(T(e_j-e_0))\ll |j|/w\quad(-w\le j\le0).        \tag{8}
$$
第一式中，$\chi_m v_m$ 被 $O(w^{-1}e^{-s_m+j/w})$ 控制，(7) 被 $O((1+|j|/w)e^{-s_m+j/w})$ 控制，求和范围 $s_m\ge a-O(1/w)$。第二式中用 (4) 的一阶、二阶差分望远镜相加，(7) 的第一项单独付 $|j|$。由 (8) 和 Cauchy，
$$
 B(Tz)\ll\sqrt w\|z\|_2\qquad(P_-z=z).
$$

**修补引理。** 假定 $s_{k+1}\ge b$，$A_0$ 只有非负频，$U(A_0-f)$ 已在 $m>k$ 消失，允许 $f$ 含负频。解
$$
 z=P_-T(f+z),\qquad A=A_0+z-T(f+z).
$$
间隙给 $\|z\|_2\ll\|Tf\|_2$。$A$ 没有负频，且 $UA=U(A_0-f)+(1-\chi)U(f+z)$。因此 $A$ 满足 (3)，代价
$$
 \|A-A_0\|_1\le\|T(f+z)\|_1\ll B(Tf).             \tag{9}
$$
首个不等号用 $z=P_-T(f+z)$ 直接消去负频。这里不必假定 $z$ 本身的绝对和有估计。

**离散连续性。** 固定临界参数的紧区间。将 $\chi$ 的上端点放到区间左端再向左移 2。设最优 $A_*$ 对应次数 $k$。向左平移 $0\le h\le w$ 个下标，将落到负频的系数全部折回零。记所得为 $A_0=z^{-h}A_*+f$，此处 $z$ 表圆周变量。折回是 $\ell^1$ 收缩且把相应移动过的 $e_0$ 还原。$f$ 是 $e_0-e_{-r}$、$1\le r\le h$ 的线性组合，系数绝对值和至多 $\|A_*\|_1\le2$。$U(A_0-f)$ 已在 $m>k-h$ 消失。由 (8)、(9)，
$$
 0\le\delta_{k-h,\infty}-\delta_{k,\infty}\ll h/w. \tag{10}
$$
这一步对折回的差值做修补，保留旧可行部分不动。

## 5　从连续极值到离散可行解

取 (1) 的一个可行 $\mu$，$\nu=\delta_0-\mu$。$g=\mathcal A\nu$ 有界且在 $u>t$ 消失。先乘 $d\nu_\epsilon(x)=e^{-\epsilon x}d\nu(x)$，$\epsilon>0$。则
$$
 F_\epsilon(s)=(\mathcal A\nu_\epsilon)(s)=
 \int_{-\infty}^t
 \frac{\exp\{\epsilon^3/12-\epsilon(s+u)/2-(s-u)^2/(4\epsilon)\}}
      {\sqrt{4\pi\epsilon}}\ g(u)\,du.                       \tag{11}
$$
这是 [Airy 算子](https://arxiv.org/pdf/2009.07781#page=14) 的热核作用在本题输入上的公式。直接核验时先将积分扩到整轴，代入 $g$，高斯与 Airy 的实轴有界性允许换序。用
$$
 (e^{\epsilon\partial_s^2}\operatorname{Ai})(s)
 =e^{\epsilon s+2\epsilon^3/3}\operatorname{Ai}(s+\epsilon^2)
$$
即可，上式由竖线积分完成三次项中的平移得到。这也避开了对无界谱乘子的任意换序。

固定 $0<\eta<1/4$，取 $a=t+\eta,\ b=t+2\eta$。在 $s\ge a$，(11) 和其前两阶导数有高斯尾，随 $\epsilon\downarrow0$ 一致压过 $\epsilon$ 的任意负幂。因此
$$
 \|\chi F_\epsilon\|_2+\|(s-\partial_s^2)(\chi F_\epsilon)\|_2\longrightarrow0.
 \tag{12}
$$

对固定 $\epsilon$，把 $x$ 向下取整到 $j/w$，将 $\nu_\epsilon$ 推为非负频的系数列 $f^\lambda$。有
$\|e_0-f^\lambda\|_1\le\|\mu\|_{\rm TV}$。下面用 (7) 核实
$$
 B(T f^\lambda)\ \longrightarrow\
 \|\chi F_\epsilon\|_2+\|(s-\partial_s^2)(\chi F_\epsilon)\|_2. \tag{13}
$$
在每个长度 $1/w$ 的 $s$ 格上，$w(Uf^\lambda)_m$ 趋于 $F_\epsilon(s)$，$w^2\nabla(Uf^\lambda)_m$ 趋于 $F_\epsilon'(s)$，$(UMf^\lambda)_m$ 趋于 $\mathcal A(x\nu_\epsilon)(s)=sF_\epsilon-F_\epsilon''$。对 $s\ge a-1$ 在 (4) 取 $c=\epsilon/2$，三者均被 $C_\epsilon e^{-cs}$ 控制，因为
$\int(1+x)e^{cx}|d\nu_\epsilon(x)|<\infty$。在 (7) 中合并相邻项，括号乘 $\lambda=w^3$ 后得到 $-2\chi' F_\epsilon'-\chi'' F_\epsilon$，同样有平方可积支配。再用 $U$ 的酉性和阶梯函数的格长就得到 (13)。

现在在 $k'=k+\lceil3\eta w\rceil$ 用 (9)，取 $A_0=f=f^\lambda$。先让 $\lambda$ 趋于无穷，再让 $\epsilon$ 降到零，由 (12)、(13) 得
$\limsup \delta_{k',\infty}\le\|\mu\|_{\rm TV}$。最后用 (10) 回到 $k$，其中连续性常数取自同一紧区间的固定截断，**不依赖**本节的 $\eta$。令 $\eta\downarrow0$，结合 (6) 完成 (1) 的证明。由 (10) 和紧区间子列法得局部 Lipschitz 性和一致收敛。

## 6　读数和下一问

* $D(t)$ 只在容量族内定价。恒有 $0<D(t)\le1$。取 Airy 绝对值第一个最高点 $a_*$，(2) 使 $D(t)=1$ 对 $t\le a_*$ 成立。[双频差分和反向界](reviews/graph-review-airy.md)给出 $D(t)\asymp e^{-2t^{3/2}/3}$ 对 $t\ge0$ 成立。对固定 $t>0$，[整数非负读数](reviews/airy-check.md)还给出上界 $e^{-2t^{3/2}/3}$。
* 若 $D(t)<1$，某个最优测度不需在零点留原子。事实上任意最优测度若有原子 $c$，删掉它再除以 $1-c$ 仍可行，代价关系迫使 $c=0$。
* (2) 允许用小组频率直接产生两份仍可混淆的世界。它也给一个识别局部优化的例子。只允许取一个 Airy 函数给出的下界，与允许任意多点组合所得的最优歧义是两件事。
* 已有推导给出连续变分表达。精确的平台终点以及无变分的闭式是另外两个问题。把这些逐格有界对手实现为同一个 $N$ 上的整张映射又是另一项工作。
