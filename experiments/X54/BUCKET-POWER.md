# 二幂桶的整组频率，无条件保留正比例的真实交换

[推过 · 待复核] 记号见 [BUCKET](BUCKET.md)。可同时取所有二幂 $2\le M\le X^{1/50}$。对每个固定 $A>0$，除 $o(X)$ 个中心外，成立以下两条。

1. [BUCKET 结论 1](BUCKET.md) 仍成立。真实子表的全部 $A_{d,b}$ 一致，$G(E)\gg G$，$G(F)=0$，可独立选择 $\gg G$ 个相互不交的交换。
2. 放宽新增第一端为大因子半素数时，从完整表出发，保持全部 $A_{d,b}$，可使真表示数降至 $O_A(G/L^A)$，共改变 $(3/2+o(1))G$ 行。

这里不用 GRH。上述第二条留有未动的坏桶。[BUCKET](BUCKET.md) 的 GRH 版或多对数范围能逐个处理全部桶，降至零。

## 0 固定一个可用的幂

取 $C=97/200$。把 [SWAPS §3](SWAPS.md) 的三因子对称积分限制到三个分数全小于 $C$，则每个分数都大于 $u_0=1-2C=.03$。同一对称性给该区域的积分为
$$
       \frac12\int_{u_0}^C \frac{\log(C/(1-C-u))}{u}\,du > .56028 .
$$
用 $z=(u-u_0)/(1-u)$，被积函数含前面的二分之一由下方估为 $(z+z^3/3)/u$，因为 $\log(C/(1-C-u))=2\operatorname{arctanh} z$。下界单调增，因 $z/u=(1-u_0/u)/(1-u)$ 单调增。四十等分取左端点，用有理数求和即得上述严格下界，见 [复算](verify_bucket.py)。故可在内部取有限矩形，积分仍 $>.55$。选取后对充分大 $X$，所有实际因子 $>X^{.029}$ 且 $<X^{.486}$，任意两因子积 $>U$，最大因子 $>X^{.32}$。使用 [BUCKET](BUCKET.md) 的三因子段时取 $\delta=.01$，每段实际的 $D\gg X^{.029}$。

## 1 要估的是偏离桶均值的平方和

用 $S(\theta)$ 表示第一端的素数和或半素数和，$T(\theta)$ 表示另一端的素数和或三因子和。此处两者均**没有分桶**。对 [BUCKET (4)](BUCKET.md) 用 $a=1,Y=X$，记 $D=1$。对 [BUCKET (5)](BUCKET.md) 用 $a\asymp D$ 为该段素数，$Y=X/D$，$T$ 是素数 $u$ 的和。所有底层整数均奇，傅里叶系数至多为 1。

令 $T_r$ 只取底层整数 $\equiv r\pmod M$ 的项，$r$ 奇。记
$$
 E_{a,r}(N)=[e(N\theta)]\ S(\theta)
       \big(T_r(a\theta)-T(a\theta)/\varphi(M)\big).
$$
方括号表示取相应 Fourier 系数。对任意固定 $F>0$，要证
$$
 \boxed{\sum_{N,a,r}|E_{a,r}(N)|^2
          \ll_F \frac{X D Y^2}{M L^F}.}                              \tag{P1}
$$
$N$ 可取全体整数。$a=1$ 的情形不另求和。记 $K_M=\{0,M/2\}$。把桶经有限 Fourier 反演展开，$j=0,M/2$ 两项恰好是奇桶的均值。偶桶都为零。对 $N,r$ 作 Parseval，左边等于
$$
 \frac1M\int_0^1 |S(\theta)|^2
       \sum_a\sum_{j\bmod M,\ j\notin K_M}|T(a\theta+j/M)|^2\,d\theta.     \tag{P2}
$$
整个证明都保留这组频移。

令 $Q=L^B$，$B$ 按 $F$ 充分大，令 $t=M\theta\bmod 1$。大弧取 $|t-h/q|\le MQ/X$，$(h,q)=1,q\le Q$。小弧由 Dirichlet 取 $Q<q\le\lceil X/(M Q)\rceil$，$|t-h/q|\le q^{-2}$。后面仅需 $M\le X^{.02}$，受桶限制的余因子尺度 $Y\gg X^{1/2}$。

## 2 小弧

**有乘子的情形。** 将 (P2) 中的 $j$ 补全，$a$ 扩为整个整数段。展开平方后 $u-u'$ 必为 $M$ 的倍数。每个差的重数 $O(Y)$，所以
$$
 \sum_{a,j}|T(a\theta+j/M)|^2
 \ll MY\left(D+\sum_{1\le l\ll Y/M}\min(D,1/\|lt\|)\right)
 \ll MY\big[D+(Y/(Mq)+1)(D+q\log q)\big].
$$
最后一步按长 $q/2$ 的块分组。右侧除以 $DY^2$ 至多常数乘
$M/Y+1/q+L/D+MqL/X\ll L/Q$。由 $\int|S|^2\le X$，得 (P1) 的小弧界。

**$a=1$ 情形。** 此时 $S$ 必为素数和。这里的整组界按有限 Fourier 正交与 [Salmensuu 引理 4.3，第 11 页](https://arxiv.org/pdf/2106.00778#page=11) 的剩余类均方同构。取原文 $r=M,\alpha=t$，$q$ 的上下限可先收紧一个固定对数幂，吸收 $\lceil X/(M Q)\rceil$ 及分部求和的端点。下面保留直接推导。所需为
$$
                  \sum_{j\bmod M}|S(\theta+j/M)|^2
                     \ll X^2 L^{O(1)}/Q.                             \tag{P3}
$$
先证明奇数上的 $\Lambda$ 和，允许将 $I$ 上端任意截短。素幂余量每个频率 $O(\sqrt X L^2)$，$M\le X^c$，故可扣去再分部求和。

令 $V=X^{1/4}$，在狄利克雷卷积下用恒等式
$$
 \Lambda=\Lambda_{\le V}+\mu_{\le V}*\log-
         \mu_{\le V}*1*\Lambda_{\le V}
        +\mu_{>V}*1*\Lambda_{>V}.
$$
第一项在窗内为零。以下分二进段，额外对数因子计入 $L^{O(1)}$。

* 后一项为 $d\asymp Z,\ n\asymp W,\ ZW\asymp X$ 的双线性和，$Z,W\gg V$。取 $d$ 为 $\mu_{>V}$ 的变量，另一系数 $\sum_{v\mid n,v>V}\Lambda(v)\le\log n$。对 $d$ 用 Cauchy；每个奇 $d$ 上把 $j d\bmod M$ 重新排列成 $j$，随后把外层非负和扩至所有 $d$。展开后 $n-n'$ 是 $M$ 的倍数。给定 $n,n'$，允许的 $d$ 是一个区间。故平方和至多
$$
  ZMW L^{O(1)}\left[Z+(W/(Mq)+1)(Z+q\log q)\right].
$$
按上一段同样的除法即得 (P3)。

* 中间两项中，$d\asymp Z\ll X^{1/2}$，系数 $\ll L$，$n$ 是长度 $O(W)$ 的奇数区间，$W=X/Z$，权为 1 或 $\log n$。定 $d$ 后取几何和，分部求和处理对数。$2d(\theta+j/M)$ 的点模 1 是步长 $2/M$ 的网格，每点出现两次，最靠近零点的距离是 $2\|dt\|/M$。把这两项单列，余下用倒数平方求和。再对 $d$ 用 Cauchy，得到平方和上界
$$
 Z L^{O(1)}\sum_{d\asymp Z}
       \left[M^2+W\min\left(W,\frac{M}{\|dt\|}\right)\right].
$$
右侧扩大至所有 $d$。设二进段是 $Z\le d<2Z$。当 $2Z\le q/2$，所有 $\|dt\|\ge1/(2q)$ 且两两间距至少 $1/(2q)$，最小值之和 $\ll M q\log q$。当 $Z>q/4$，按长 $q/2$ 的块给 $\ll (Z/q+1)(W+M q\log q)$。合计上界
$$
             L^{O(1)}\big[ Z^2M^2+X(X/q+MZ+Mq)\big]
             \ll X^2L^{O(1)}/Q.
$$

于是 (P3) 成立。在 (P2) 把 $T$ 的频移补全。该整组和与小弧都对 $\theta\mapsto\theta+j/M$ 不变，可将 $|S|^2$ 替换为 (P3) 左边除以 $M$。用 $\int\sum_j|T(\theta+j/M)|^2\le MX$ 即得 (P1) 的小弧界。

## 3 强幂模数与大弧

先核实所需的素数定理。设 $W=Mq$，$q\le L^B$。对每个 $X^{.32}\le Z\le 2X$ 的固定比例区间及其中任意子区间 $J$，一致有
$$
 \sum_{p\in J,\ p\equiv v\bmod W} 1
     =\frac{1}{\varphi(W)}\int_J\frac{du}{\log u}
       +O_{B,R}\left(\frac Z{\varphi(W)L^R}\right),\qquad (v,W)=1,    \tag{P4}
$$
其中 $R>0$ 任意。用 [Thorner–Zaman 推论 3.1](https://arxiv.org/pdf/2108.10878#page=6)。先取两端均与 $Z$ 同阶、长度也与 $Z$ 同阶的区间。$W\le Z^{.07}$，$\operatorname{rad}(W)\le2Q$。可能的例外实特征的导子 $f\mid8\operatorname{rad}(q)$，因为奇素数幂上的二次特征只需模该素数，二幂部分只需模 8。由 [同文 (1.2)、(1.5)](https://arxiv.org/pdf/2108.10878#page=2) 对导子使用 Siegel 定理，$1-\beta_1\gg_B L^{-1/3}$，故 $\lambda=1+O(\exp(-c_B L^{2/3}))$。即便取 $\theta=32/37$，仍有 $\lambda |J|/\varphi(W)\ge Z^{\theta+1/20}$，式中可把 $Z$ 换成右端点。推论 3.1 中误差为 $\exp(-\Omega_B(L^{1/4}/(\log L)^{3/4}))$。任意子区间用从同一较小起点开始的两个长区间相减，再分部求和即可。这里允许常数无效。

固定大弧 $h/q$，写
$$
   \theta_j=\frac{h+jq}{qM}+\beta,\quad j\bmod M,\quad |\beta|\le Q/X.
$$
对向量 $(S(\theta_j))_j$ 和 $(T(a\theta_j))_j$ 分别断言：去掉一个至多含两点的共同指标集 $\mathcal J$ 后，余下平方和分别为 $O_R(X^2/L^R)$ 和 $O_R(Y^2/L^R)$。两组全平方和分别为 $O(X^2)$ 和 $O(Y^2)$。若有两个指标，其差为 $M/2$。

确实，用 $Z=X,Y$ 依次表示两和的尺度，并写相应乘子 $e_0=1,a$。各变量底层整数与 $W$ 互素。按整数值的模 $W$ 类分组，附上慢变相位 $e(e_0 n\beta)$。每个可逆类上的和都是同一主值 $C_0/\varphi(W)$ 加 $O_R(Z/(\varphi(W)L^R))$，$C_0\ll Z$。对单素数这是 (P4)，相位变差 $O(Q)$ 可吸收。对三因子或两因子先定其余素因子，末因子类唯一，且对剩余变量的倒数和有界。最后一个变量均在 $X^{.32}$ 以上。半素数的首因子只需 $v>X^\eta$，因为 $v$ 必为奇数且对充分大的 $X$ 有 $v>q$，并不要求 $v>M$。主值无须替换成连续积分。

主值在 $j$ 处是 $C_0\mu(d_j)/\varphi(d_j)$，其中 $d_j$ 为 $(h+jq)/(qM)$ 的既约分母，因为 $e_0$ 与 $W$ 互素。$q$ 偶时所有 $d_j$ 都被 4 整除。$q$ 奇时只有 $h+jq\equiv0\pmod{M/2}$ 的两点可能非零。余项记为 $e_v$。整组误差用 $j$ 正交而不逐点相加，
$$
 \sum_{j\bmod M}\left|\sum_{v\bmod W}e_v e\!\left(\frac{e_0v(h+jq)}{qM}\right)\right|^2
 \le M\sum_{w\bmod M}\left(\sum_{v\equiv w\bmod M}|e_v|\right)^2
 \le M^2 q^2\max_v |e_v|^2 .
$$
因 $W/\varphi(W)\ll\log\log X$，调整 $R$ 即证断言。

在 (P2) 对这一大弧的 $M$ 个位置同时求和。$a$ 奇，所以对固定 $j$，$a\theta_j+l/M$ 在 $l\notin K_M$ 时恰遍历 $a\theta_i\bmod1$，其中 $i-j\notin K_M$。于是 $i,j$ 不会同时落在 $\mathcal J$。每个 $a$ 的整组乘积和至多 $O_R(X^2Y^2/L^R)$。总共 $O(Q^2)$ 个原始弧，单弧积分长 $2Q/X$，(P2) 中还有 $1/M$，故大弧贡献为 $O_R(X D Y^2Q^3/(ML^R))$。先定 $B$，再取 $R>F+3B$ 完成 (P1)。

## 4 返回交换

用 [SWAPS §2](SWAPS.md) 的未分桶估计作为桶均值，包括每个 $a$ 上的均值。对 (P1) 取容差 $Y/(M L^4)$，则坏的 $(N,a,r)$ 数量为 $O_F(XDM L^{8-F})$。令 $A'=A+5$。在 (4) 情形，除 $o(X)$ 个中心外，坏桶数 $O(M/L^{A'})$。在 (5) 情形记 $b=ar\bmod M$；对每个 $a$ 这是奇桶的置换。先只丢 $o(X)$ 个中心使每段坏 $(a,b)$ 至多 $DM/L^{A'+14}$，再逐段丢至多 $M/L^{A'+4}$ 个桶，余下每桶每段至多 $D/L^{10}$ 个坏 $a$。取 $F>2A'+40$ 足够同时处理 $O(L)$ 段及 $O(L)$ 个 $M$。未分桶的坏 $a$ 另有 $O(D/L^{10})$ 个，与 $b$ 无关。

坏桶各容纳至多 $O(X/M)$ 行，故其真表示总量 $O(X/L^{A'})=O(G/L^A)$。在此幂范围内 [BUCKET (7)](BUCKET.md) 仍成立。该式固定两枚因子后，第三因子长度尺度 $Z\gg X^{.029}$，故分桶后 $Z/M\gg X^{.009}$，筛至 $X^{.01/30}$ 时 $2(.01/30)<.009/4$，仍可用同一大筛。好桶内据此删除含不合格 $a$ 的三因子行，每段代价
$\ll D L^{-10}\mathfrak S(N)X/(M D L^2)\ll G_b/L^{10}$，所有段合计 $o(G_b)$。正比例真实交换的供需论证照用。放宽首端时，各好桶只做 $\lfloor G_b/2\rfloor$ 组三换三，不必完成逐桶奇数补项。共多留至多 $M=o(G/L^A)$ 个真表示，得到两条结论。

[灵感] 无条件版本的余量来自少数桶。要清到零，可对其补作逐桶的定向交换，或直接对剩余桶的整数矩量作联合取整。仅靠对所有桶的平方和估计，不能排除少量空供应桶。
