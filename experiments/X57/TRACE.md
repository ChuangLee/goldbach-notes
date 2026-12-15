# 给定大素因子时任意指定短除数权

[推过] 沿用 PROJECT 的 $b=1/2$、$\pi,\pi'$、$B,M,H,S$、$\mathcal V$、$P_\phi$，其中 $S$ 表示最大点小于 $b$ 的事件。设 $f$ 是 $[b,1]$ 上的连续分段 $C^1$ 函数，可在 $\mathcal V$ 内取 $T_f$ 使
$$
 \boxed{\quad
 T_f|_B=f(x),\qquad \mathbb E T_f=f(b),\qquad
 \mathbb E T_f^2=f(b)^2+\int_b^1(1-x)f'(x)^2\,dx .\quad}                  \tag{A}
$$
给 $f$ 任意指定的值，就知道对应短除数权在光滑部分的精确均值和二次代价。有了它，逐个中心的对称阈值至少达到 $.757$。

## 1　交集分解

先取 $f(x)=e^{-z(1-x)}$，$z>0$，令
$$
 T_f=\sum_{D\subset\pi,\ s_D\le b}\prod_{t\in D}(e^{-zt}-1).
$$
对有限子集求和，包括空集。绝对值和 $\le e^z$，截断小点再去掉靠边界项，按支配收敛知它属于 $\mathcal V$。大点 $x$ 存在时，余下各点总和为 $1-x<b$，直接乘开给第一式。令
$$
 H_z(v)=\sum_{k\ge0}\frac1{k!}
        \int_{\sum t_i\le v}\prod_{i=1}^k(e^{-zt_i}-1)\frac{dt_i}{t_i}.
$$
对 $v$ 作 Laplace 变换得
$$
 \frac1\lambda\exp\int_0^\infty e^{-\lambda t}(e^{-zt}-1)\frac{dt}t
  =\frac1{\lambda+z},
$$
故 $H_z(v)=e^{-zv}$。阶乘矩给 $\mathbb E T_f=H_z(b)$。

另取 $g(x)=e^{-w(1-x)}$。将 $T_fT_g$ 的两集合按公共子集 $C$ 分解。给定 $s_C=u$，余下两组分别在 $b-u$ 内求和，完整并集总长不超过 $2b-u\le1$，因此阶乘矩中没有额外的总长截断。两份独有点给出 $H_z(b-u)H_w(b-u)$，公共点上的测度 $d\nu(u)$ 包含空集在零点的一份质量，其 Laplace 变换是
$$
 \exp\int_0^\infty e^{-\lambda t}(e^{-zt}-1)(e^{-wt}-1)\frac{dt}t
  =\frac{(\lambda+z)(\lambda+w)}{\lambda(\lambda+z+w)}.
$$
于是 $d\nu=\delta_0+zw(1-e^{-(z+w)u})du/(z+w)$。代入
$$
 \mathbb E T_fT_g=\int_{[0,b]}e^{-(z+w)(b-u)}d\nu(u)
 =e^{-(z+w)b}+zw\int_0^b v e^{-(z+w)v}\,dv
$$
即得 (A)。逐项积分由有限区间的绝对收敛及任意正 $\lambda$ 下的绝对 Laplace 和保证。

常数单列。对 $f'$ 作 $L^2$ 逼近，取 $e^{x-1}$ 的多项式且常数系数为零，此族稠密，因为 $e^{x-1}$ 有正下界。积分后再调整 $f(b)$，得到有限指数和，原函数一致收敛，(A) 给 $T_f$ 的 $L^2$ 收敛。因此 (A) 对给定的函数类全部成立。

## 2　光滑代价与阈值

设 $\alpha\in[.75,1)$，$p=1-\alpha$，$m=\log(2\alpha)$，$s=1-\log 2$。令 $\phi$ 支撑在 $(\alpha,1]$，$0\le\phi\le C$，$h=\int\phi$。取 $f\le0$ 且 $f|_{[b,\alpha]}=0$。用 $U=P_\phi+T_f$。在 $H$ 上有 $U\le C$，在 $M$ 上 $U=P_\phi\ge0$，且 $\mathbb EU=h$。设 PROJECT (8) 原有光滑均值与二阶矩为 $A,D$。改后为
$$
 \begin{aligned}
 A_*&=A-\int_\alpha^1 f(x)\frac{dx}x,\\
 D_*&=D+\int_\alpha^1 (1-x)f'(x)^2\,dx
       -\int_\alpha^1 f(x)^2\frac{dx}x
       +2\int_\alpha^1(b\phi(x)-h)f(x)\frac{dx}x .
 \end{aligned}                                                         \tag{B}
$$
混合项来自 $\mathbb E[P_\phi T_f]=\mathbb E[F_\phi T_f]=\int_\alpha^1\phi f$，再扣去大点上的条件均值 $h+(x-b)\phi(x)$。其余项直接用 (A)。以 $U$ 替换 PROJECT (9) 的权即得
$$
  4C\,\Pr(H,H')\ge (4p-2m)h-A_*-\sqrt{sD_*}.                            \tag{C}
$$
即使 $U$ 在 $H$ 上有负值，仍可用 $U\le C$，因为第二端测试非负。

取 $\alpha=757/1000$，$y=(x-\alpha)_+/p$，
$$
 \phi(x)=1_{x>\alpha}\big(1+.15y+.55y^2+.15y^3+.65y^6\big),\qquad
 f(x)=-.025y-.035y^2-.020y^4.
$$
故 $C=2.5$。按 (B)(C)，右端大于 $.000157046790381$，极限概率大于 $.000015704679038$。对每个固定非空开窗，每个充分大的偶数，以正比例在两端同时取得超过 $N^{757/1000}$ 的素因子。

## 3　复算

运行 python3 -B verify.py，再用 python3 -B verify.py --verify。仅用分数，根号上界用整数平方根。对多项式 $R(y)=\sum_i a_i y^i$ 及 $z=1-x$，先存
$$
 \int_0^p z^k R(1-z/p)dz
  =\frac{p^{k+1}}{k+1}\sum_i\frac{a_i}{\binom{i+k+1}{i}}.
$$
对 $1/(1-z)$、$-\log(1-z)$、$-\log(1-z-z')$ 各保留至 50 次。自变量在 $[0,r]$ 时统一以 $r^{51}/(1-r)$ 估尾。附带三组对照。$f=0$ 时相同的 $\phi$ 右端约 $-.0022105$，把相同两组多项式移到 $.7571$ 时约 $-.0000875$，原来的 $.756$ 正例重算约 $.0006094$。系数试选的浮点网格不参与证书。
