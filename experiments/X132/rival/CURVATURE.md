# 连续平移与无穷多个离散绕数

[B] X132 · 推过。接[平直环面的分支数](../WAVE.md)。只有欧氏方格时，无穷支与连续平移相伴。只动格子的形状，连续平移可以只剩一支。把度量弯一点，无穷支又可以出现在没有任何连续等距变换的曲面上。

## 去掉共同权

设闭连通黎曼流形 $M$ 截面曲率非负。光滑复闭一形式 $Z$ 用双线性内积，假设 $\langle Z,Z\rangle$ 处处相同。则 **$Z$ 平行**。不要求它满足散度方程、没有零点或周期离散。

先看与文献的对应。乘常复相位使内积为非负实数 $C$，再在 $M\times S^1$ 上添一项 $i\sqrt C\,d\theta$，问题变成模平方为零。实虚部的局部原函数 $u,v$ 给到平面的水平弱共形映射，两条梯度等长正交。若另有同一权 $w$ 使之无散度，就落在 [Ou 定理 2.2](https://arxiv.org/pdf/1103.5687#page=6) 的 $f$-调和态射中，取 $f=w$。各地原函数可相差平移，周期不必给出全局曲面靶。

这条路上曲率公式的形状值得保留。在 $p=|du|=|dv|>0$ 处令 $h=\log p$，$e_1=\nabla u/p,e_2=\nabla v/p$，上标 $\perp$ 表示垂直于这两向，$J=[e_1,e_2]^\perp/2$。换成 $p^2g$ 后，映射到平面是黎曼下沉。水平截面曲率公式以及度量的共形变换给出

$$
 \sum_{i=1,2}(p^{-1}e_i)^2 h
   =p^{-2}\left(K(e_1,e_2)+3|J|^2+|(\nabla h)^\perp|^2\right).
$$

同类水平曲率公式见 [Kasue–Washio 定理 2.3(3)](https://ir.library.osaka-u.ac.jp/repo/ouka/all/6799/ojm27_04_09.pdf#page=15)，其命题 2.5 加了调和性及伸缩率的梯度竖直。若有共同权，$p^{-1}e_i$ 保测度 $wp^2\,d\mathrm{vol}$。乘关于 $h$ 的递增截断再积分会迫使各项消失。下面直接在原度量上消去分母，任意 $C$ 一起做。

将原来 $Z$ 的实部、虚部取对偶向量场 $A,B$，令 $s=|A|^2/2$，$L=A^2+B^2$。闭性和两个常量 $|A|^2-|B|^2,A\cdot B$ 给出

$$
 \nabla_A A=\nabla_B B=\nabla s,\qquad
 \nabla_A B=-\nabla_B A=T,\qquad [A,B]=2T .
$$

按 $R(A,B)B=\nabla_A\nabla_BB-\nabla_B\nabla_AB-\nabla_{[A,B]}B$ 展开可得

$$
 Ls=|\nabla s|^2+3|T|^2+\langle R(A,B)B,A\rangle\ \ge 0.       \tag{1}
$$

取 $A^\flat$ 的普通调和代表 $a^\flat$。由 Hodge 与 [Bochner 定理](https://people.math.osu.edu/derdzinski.1/courses/7711/em.pdf#page=158)，它是平行的。这里用到的式子是 $\int(|\nabla a|^2+\mathrm{Ric}(a,a))=0$。写 $A=a+\nabla f$，则

$$
 Lf=2(A-a)\cdot\nabla s.
$$

有两种读法。

* 由 [Bony 定理 3.1](https://www.numdam.org/article/AIF_1969__19_1_277_0.pdf#page=11)，$s$ 的正最大值沿 $A$ 的流线传播。若 $\max |A|>|a|$，沿整条流线 $Af=|A|^2-A\cdot a$ 一致为正，违背 $f$ 有界。只取一条积分曲线，无需 Lie 括号张满。
* 主路给了局部写法。在 $s+\epsilon e^f$ 的最大点有 $\nabla s=-\epsilon e^f\nabla f$，由 (1) 得 $0\ge L(s+\epsilon e^f)\ge\epsilon e^f(Af)^2-O(\epsilon^2)$。若 $\max|A|>|a|$，这些点靠近 $s$ 最大集后 $Af$ 有一致正下界，再令 $\epsilon\downarrow0$ 即矛盾。

于是 $|A|\le |a|$。又 $\int |A|^2=\int |a|^2+\int|\nabla f|^2$，故 $A=a$。改用 $|B|^2/2$ 得 $B$ 也平行。上面的无分母推导也直接核对了水平曲率式，只需在等长正交时将 $s=p^2/2$ 与 $T^\perp=p^2J$ 代入 (1)。

## 哪一个格子上的整点

仍取上述流形，方程 $i\psi_t=-\tfrac12\Delta_g\psi+V\psi$，光滑共同实势，正密度影片至少有一支。用 $H^1(M;\mathbb R)$ 的平行代表作坐标，记其维数 $b$，各圈周期都在 $2\pi\mathbb Z$ 的格记为 $\Lambda$。令

$$
 S=\{e\text{ 平行一形式}\mid e^\sharp\rho(t,\cdot)=0\text{ 对所有 }t\}.
$$

每班恰好是 $\Lambda\cap S$ 的一个陪集，班数至多 $2^{b-\dim S}$。无穷支当且仅当 $\Lambda\cap S$ 含非零元素。

核对推广的三步。每帧的闭速度一形式写作 $k+df$，$k\in\Lambda$。用 $\operatorname{div}(\rho(k+df)^\sharp)=-\partial_t\rho$ 定唯一零均值 $f$。如[主路 (4)–(5)](../WAVE.md)，速度对 $k$ 仿射，线性部分记 $Wk$，有 $[Wk]=[k]$。方程实部的最高二次项是 $d\langle Wz,Wz\rangle/2$。它逐帧为零时由 (1) 和上面的结论得到 $Wz=z$ 平行，再由加权无散度得 $z\in S_\mathbb C$。最后，平行场 $e^\sharp$ 的等距流保持全部平行形式。若 $e\in S$，流还保持 $\rho,\partial_t\rho$，故保持 $f$，于是 $\langle e,k+df\rangle=\langle e,k\rangle$ 为常量。所有方程降到商空间。复射影无穷远没有共同根，[Bézout 界](https://franksottile.github.io/research/pages/ERAG/S2/1.html)给出班数。这里从未对 $\Lambda$ 在商空间中的投影要求离散。

**斜格反例。** 坐标仍为 $2\pi$ 周期，换平直常度量

$$
 g^{-1}=\begin{pmatrix}1&\xi\\\xi&1+\xi^2\end{pmatrix}.
$$

取静态正密度 $\rho=r(x)$ 非恒定，$V=\Delta_g\sqrt\rho/(2\sqrt\rho)$。每个周期类 $(m,n)$ 的唯一加权调和一形式为

$$
 (m+\xi n)\frac{c}{r(x)}dx+n(dy-\xi dx),
 \qquad c^{-1}=\frac1{2\pi}\int_0^{2\pi}\frac{dx}{r(x)}.
$$

模平方为 $(m+\xi n)^2 c^2/r^2+n^2$，必须为空间常数。若 $\xi$ 无理，仅 $(0,0)$ 留下。密度有整圈 $y$ 平移，对应的 $dy-\xi dx$ 没有非零整周期倍数。

## 同一个密度，所有绕数恰是一条二次曲线的整点

取光滑正函数 $a(y),b(x)$，均非常数，每个在各自环上平均为 $1$。令 $D>0$，$N$ 为整数。设

$$
 g^{-1}=\frac{D+1}{D a+b}\begin{pmatrix}a&0\\0&b\end{pmatrix},
 \quad \rho=\frac{\sqrt{ab}}{(2\pi)^2},
 \quad V=\frac{\Delta_g\sqrt\rho}{2\sqrt\rho}-\frac N2g^{xx}.
                                                               \tag{2}
$$

此时 $\int\rho\,d\mathrm{vol}_g=1$。对同一 $D,N$，**整部静态影片的所有解释恰好为**

$$
 \psi_{m,n}=\sqrt\rho\,\exp\left(i m x+i n y-\frac i2(D+1)n^2t\right),
 \qquad m^2-Dn^2=N,\quad m,n\in\mathbb Z.                       \tag{3}
$$

因为 $\rho\sqrt{\det g}\,g^{-1}=\operatorname{diag}(a(y),b(x))/(2\pi)^2$，两个坐标一形式都加权无散度。给了绕数后，连续性方程的唯一性排除任何额外空间相位。又 $g^{yy}=D+1-Dg^{xx}$，故实部方程给出能量

$$
 \tfrac12(D+1)n^2+\tfrac12(m^2-Dn^2-N)g^{xx}.
$$

$g^{xx}$ 非恒定，整体相位只能吃掉第一项。推导也排除静态密度下的非定态冒充者。

**空间对称已全部离散。** 取 $X'=\sqrt{b(x)},Y'=\sqrt{a(y)}$，新坐标有各自周期，

$$
 g=\frac{D/b+1/a}{D+1}(dX^2+dY^2).
$$

任一 Killing 场都是平直坐标的共形场，两个分量由 Cauchy–Riemann 方程均为周期调和函数，故为常数。分离 $X,Y$ 后要保住上面的系数，两常数都得为零。取 $a=1+\epsilon\cos y,b=1+\epsilon\cos x$，$0<\epsilon<1$，度量可在 $C^\infty$ 中任意接近标准方格。改 $D$ 时固定的是标量密度 $\rho$，坐标面积元随度量变化。

* $D=2,N=1$ 时，$(3+2\sqrt2)^j$ 给出无穷支。每条实直线与这条非退化双曲线至多有两个交点。没有任何非零固定绕数可以反复加下去。
* $N=1$，若 $D$ 无理，则仅 $(\pm1,0)$。若 $D=(p/q)^2$ 为既约有理平方，$q\mid n$，于是整数平方之差为 $1$，仍仅两支。若 $D=P/Q$ 为既约有理非平方，取 $n=Qv$，由 [Pell 定理](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/pelleqn2.pdf#page=2) 得 $m^2-PQv^2=1$ 有无穷多个解。两支和无穷支的参数都稠密。设 $D_j$ 互异并趋向某个正数，则任取对应的额外分支，必有 $|n_j|\to\infty$，因为有界 $n$ 只许可有限个 $D=(m^2-1)/n^2$。能量窗口固定时，看不到这种稠密跳变。
* 固定 $D=1$ 和同一对 $a,b$，改变势中的奇正数 $N$。$(m-n)(m+n)=N$ 的每个有号有序因子对都给一个整点，恰有 $2\tau(N)$ 支。有限支的数量在这张固定曲面上也无统一界。

**前例。** [Boscain、Le Balc'h、Sigalotti 命题 2.4 及其后](https://arxiv.org/pdf/2403.08341#page=6)给平直与积流形上的同模特征态，引言及 §4 还给量子图上跳过部分能级的无穷族。这里 $g$ 属于经典 [Liouville 环面](https://arxiv.org/pdf/1810.04232#page=25)，变元后为两单变量之和乘平直度量。原题中分离变量、调和相位、势的反演和 Pell 定理均可直接用。式 (2) 将两坐标的加权散度和能量所剩的一项同时固定，从而按一个指定二次式计尽全部波。

[数值] [复现](check.py) 的 curves 部分在有理点上直接检验两项散度、势抵消后的能量，分开列出 Pell 轨道、等差方向和有限计数。[下一步](FREE.md)固定 $V=0$，问能否在无连续等距对称的闭曲面上维持无穷多种不同能级的同一严格正密度。
