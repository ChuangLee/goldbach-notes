# [B] X51 · 极值函数两侧共用的全阶展开

[推过] 接 [整函数与最优测度](limit-review-envelope.md) 和 [高斯权迁移](limit-review-gauss.md)。从高斯权得到的割线最大模，和所有临界值交替为 $\pm1$，配合起来足以固定正向衰减的首项常数及负向振荡的相位。这里不假设另一个 Riemann–Hilbert 问题已经可解。

## 1　结论与归一化

沿用 $h$，令 $a_0=\beta>a_1>\cdots$ 为自右向左的临界点，$\xi_j\in(a_{j+1},a_j)$ 为对应实零点。由前两稿，$\beta<0$，$h(a_j)=(-1)^j$，全部临界点简单，全部零点实单且交错，正轴上 $h>0$。

存在实系数 $b_1,b_3,b_5,\ldots$，对任意固定整数 $m\ge0$，$x\to+\infty$ 时，
$$
 \boxed{\displaystyle
 \log(2h(x))=-\frac23 x^{3/2}
    +\sum_{\ell=0}^{m-1} b_{2\ell+1}x^{-\ell-1/2}
    +O_m(x^{-m-1/2}).} \tag{1}
$$
充分大 $x$ 时有实解析相位 $\Theta(x)$，满足
$$
 \boxed{\displaystyle
 h(-x)=\cos\Theta(x),\qquad
 \Theta(x)=\frac23 x^{3/2}+
    \sum_{\ell=0}^{m-1}(-1)^{\ell+1} b_{2\ell+1}x^{-\ell-1/2}
     +O_m(x^{-m-1/2}).} \tag{2}
$$
两展开都可逐次求导，固定 $d$ 次导数使所示余项另乘 $O_{d,m}(x^{-d})$。对充分大的 $j$，相位的整数平移完全由编号固定：
$$
 \Theta(-a_j)=\pi j,\qquad
 \Theta(-\xi_j)=\pi(j+1/2). \tag{3}
$$
因此
$$
 F(t)\sim\tfrac12 e^{-2t^{3/2}/3}\quad(t\to+\infty).
$$
这里先取整张 Poisson 表的临界极限，再令 $t\to+\infty$；同时增长的 $t,\lambda$ 要另证一致误差。

## 2　右半平面的有界函数

置 $\phi(z)=\log h(z)$，定义于 $\mathbb C\setminus(-\infty,\xi_0]$，在右侧实轴取实值。由高斯稿 (3) 和复局部一致收敛，
$$
 |h(z)|\le\exp\!\left(-\tfrac23\operatorname{Re}z^{3/2}\right)
       \quad(z\notin(-\infty,0]),
$$
取主支。令
$$
 B(v)=\phi(v^2)+\tfrac23 v^3+\log 2,\qquad\operatorname{Re}v>0.
$$
因 $\sqrt{v^2}=v$，$\operatorname{Re} B\le\log 2$。由临界窗的双侧界，正实轴上 $B(x)=O(1)$，$x\to+\infty$。由半平面 Schwarz 引理，$B$ 在右半平面的任意闭子角内趋向无穷时一致有界。具体地，$p(v)=1+\log 2-B(v)$ 有正实部，取 $r=|v|$，$p(r)>0$ 实，故
$$
 \left|\frac{p(v)-p(r)}{p(v)+p(r)}\right|
 \le\left|\frac{v-r}{v+r}\right|.
$$
当 $|\arg v|\le\pi/2-\delta$ 时，右端被一个小于 1 的常数控制。

## 3　跨过负轴的反双曲余弦

### 3.1　排除锥内线段

写 $\phi=P+iQ$。由前稿 Hadamard 乘积，$s_j=\beta-\xi_j>0$，
$$
 \phi(z)=\sum_j\left(\log(1+(z-\beta)/s_j)-(z-\beta)/s_j\right).
$$
在上半平面取各项主支。对 $y>0$ 有
$$
 Q_x(x+iy)=-\sum_j\frac{y}{(x-\xi_j)^2+y^2}<0,\qquad
 Q(\beta+iy)=\sum_j(\arctan(y/s_j)-y/s_j)<0 . \tag{4}
$$
对每个固定 $Y>0$，$x\to-\infty$ 时 $Q(x+iy)\to+\infty$ 一致于 $0<y\le Y$。因为从 $x$ 到 $\beta$ 对 (4) 中每个位于 $[x-Y,\beta]$ 的零点都不会产生负贡献，而 $[x+Y,\beta-Y]$ 中每个零点至少贡献 $\pi/2$，其数趋于无穷。

取 $\theta_0\in(\pi/3,\pi/2)$。在射线 $\arg z=2\theta_0$ 上，由第 2 节
$$
 Q(z)=-\tfrac23|z|^{3/2}\sin(3\theta_0)+O(1)\to+\infty.
$$
对固定 $y$ 向左走，$Q$ 只增不减。故存在 $R$，在锥
$$
 |z|>R,\qquad 2\theta_0\le\arg z<\pi \tag{5}
$$
内处处有 $Q>0$。

对每个整数 $j\ge1$，$Q(x+iy)=\pi j$ 在每个 $y>0$ 恰有一个解 $x=X_j(y)$。当 $y\downarrow0$ 时 $X_j(y)\to a_j$。确实，$a_j$ 两侧到最近零点为止，实轴上方的 $Q$ 边值等于 $\pi j$，因为其右方恰有 $j$ 个零点。于 $a_j$ 附近，$(Q(x+iy)-\pi j)/y$ 的延拓在 $y=0$ 为 $h'(x)/h(x)$，在 $a_j$ 有单零点，由隐函数定理与唯一性得结论。沿这条等位线，
$$
 \frac d{dy}P(X_j(y)+iy)
       =-\frac{|\phi'(X_j(y)+iy)|^2}{Q_x(X_j(y)+iy)}>0.
$$
其起点值是 $\log|h(a_j)|=0$。所以 $Q$ 为正整数倍 $\pi$ 时必有 $P>0$。锥 (5) 内的 $h$ 因而避开整个线段 $[-1,1]$。

### 3.2　支的选择与反射

在 (5) 中取
$$
 A(z)=\phi(z)+\log\!\left(1+\sqrt{1-e^{-2\phi(z)}}\right), \tag{6}
$$
二者均取主支。前一节保证根号内不会落到非正实轴。$e^A$ 是方程 $w+1/w=2h(z)$ 的模长大于 1 的根，所以 $\operatorname{Re}A>0$，$\cosh A=h$。

$A$ 以纯虚边值连续延到大负实轴。具体地，在 $|h|<1$ 的实点，$\cosh$ 的局部反函数可解析延拓；这包含 $h=0$ 的点，避免将 (6) 中两个对数的发散分别取极限。在 $h=\pm1$ 处，$h^2-1$ 有二重零点，此时 $h\pm\sqrt{h^2-1}$ 的局部两支均解析非零，仍可取对数延拓。实轴上两根都在单位圆，故边值纯虚。特别地
$$
 A(a_j)=i\pi j \tag{7}
$$
对充分大 $j$ 成立，因为在该点 (6) 首项边值就是 $i\pi j$，第二项趋零。以 $A(z)=-\overline{A(\bar z)}$ 反射到下侧，得到穿过大负轴的整段解析扇区。

该扇区里 $|A(z)|=O(|z|^{3/2})$。实部取绝对值由 $\log(2|h|+1)$ 控制。上侧虚部和 $Q$ 只差绝对值至多 $\pi/2$ 的量，而 $0<Q=O(|z|^{3/2})$。后一界令 $r=|z-\beta|$，用前稿 $\#\{s_j\le r\}=O(r^{3/2})$，在 $s_j\le2r$ 的诸项各取虚部上界 $\pi$，余项合计 $O(r^2\sum_{s_j>2r}s_j^{-2})=O(r^{3/2})$ 即可。

## 4　四个扇区共用的 Laurent 渐近

取 $\theta_0<\theta<\pi/2$。在充分大的圆外用下列四个解析函数，角度按模 $2\pi$ 解释：
$$
 \begin{array}{c|c}
 |\arg v|\le\theta & B(v)\\
 \theta\le\arg v\le\pi-\theta & C(v)=A(v^2)+\tfrac23v^3\\
 |\arg(-v)|\le\theta & -B(-v)\\
 -\pi+\theta\le\arg v\le-\theta & -C(-v).
 \end{array}
$$
四片均为 $O(|v|^3)$，在每条相接射线上的差为 $O(e^{-c|v|^3})$。在 $\arg v=\theta$ 处，
$\operatorname{Re}\phi(v^2)=-\tfrac23|v|^3\cos(3\theta)+O(1)\gg|v|^3$，
故由 (6) 得 $C(v)-B(v)=O(e^{-c|v|^3})$。另外三条射线由反射和奇性给出。特别地，穿过上方虚轴的是同一支 $C$，没有在左侧另添 $2\pi i$ 的自由度。

以下将分片值记为 $D(v)$。对 $D(v)/v^5$ 在每个截断扇环上分别用 Cauchy 公式并相加，取外半径趋于无穷。外圆因 $D(v)/v^5=O(|v|^{-2})$ 而消失。余下的积分只在固定内圆及四条射线上，射线密度是相邻两片的有向差除 $v^5$ 再乘 $(2\pi i)^{-1}$，有任意阶绝对矩。故以 $s$ 为积分变量展开
$$
 \frac1{s-v}=-\sum_{j=0}^N\frac{s^j}{v^{j+1}}
            +\frac{s^{N+1}}{v^{N+1}(s-v)} .
$$
在任一避开射线的闭子角内，射线上 $|s-v|\gg|s|+|v|$，内圆上 $|s-v|\gg|v|$，从而余项积分为 $O_N(|v|^{-N-2})$。乘回 $v^5$ 便得每一片**共用同一列系数**的全阶渐近。由正实方向 $D$ 有界，正次幂尽消；由 $D(-v)=-D(v)$，偶次幂包括常数都消失；由 $B(v)$ 在正轴为实，余下的系数均实。于是
$$
 D(v)\sim\sum_{\ell\ge0} b_{2\ell+1}v^{-2\ell-1}.
$$
局部 Cauchy 估计允许在更小闭子角内逐次求导。

取 $v=\sqrt x$ 得 (1)。取 $v=i\sqrt x$，写 $A(-x)=i\Theta(x)$，因 $(i\sqrt x)^3=-ix^{3/2}$，得 (2)。又 $\Theta'(x)=\sqrt x+O(x^{-3/2})$ 最终为正，结合 (7) 及每个交错区间唯一零点，得 (3)。

## 5　节点、单个权重和复算

置 $r(s)=(3\pi s/2)^{2/3}$。由 (2)–(3)，
$$
 -a_j=r(j)+\frac{b_1}{r(j)}+O(r(j)^{-2}),\qquad
 -\xi_j=r(j+1/2)+\frac{b_1}{r(j+1/2)}+O(r(j+1/2)^{-2}).
$$
又 $|h''(a_j)|=\Theta'(-a_j)^2=-a_j+O(|a_j|^{-1})$。故对每个固定 $t>\beta$，
$$
 \mu_t(\{t-a_j\})\sim
       (-1)^j |h'(t)|\left(\frac{3\pi j}{2}\right)^{-4/3}.
$$
这里 $\sim$ 按带符号的比值趋 1 理解。求和可重新得到前稿 (3) 的绝对尾常数 $2/\pi$。

[数值] 独立的 [高斯权实验](limit-review-gauss.py) 与 [记录](limit-review-gauss.json) 以交错点对数高度相等为方程，并在每一步利用根与临界点的 Cauchy 矩阵精确求出 Newton 方向。方法公式见脚本首段。重演命令为

~~~sh
python3 -B experiments/X51/reviews/limit-review-gauss.py --check
~~~

度数 $32,64,\ldots,16384$ 的十个有限多项式由 NumPy 双精度计算。取末 3 至 5 档，用 $n^{-2/3}$ 多项式外推，$\beta$ 约为 $-0.71746603$，$h(0)$ 约为 $0.79646163$，$h(1)$ 约为 $0.33990429$，$h(2)$ 约为 $0.09452572$。最右零点约为 $-1.96295128$，第二临界点约为 $-2.93678260$。外推变量为数值选择，以上小数不带严格误差界。此前另有 [整数证书](limit-review.py) 核验有限 Poisson 表的阈值。

