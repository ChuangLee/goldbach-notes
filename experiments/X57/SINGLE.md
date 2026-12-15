# 固定中心的单标记跨过平方根

[推过] 保持 PROJECT 的任意固定内窗和每个充分大的偶数 $N$。令 $\tau=17/33$。其分离引理 (3) 中的左端短集合总长可由 $<1/2$ 放大为 $<\tau$，包括只有一个素数标记的情况，另一端仍是任意完整形状函数。于是 (1) 的对称阈值可取
$$
 \boxed{\quad \alpha=.761 \quad}
$$
若只用原有投影、TRACE 和本篇的单标记，不用 BEYOND 的两枚标记分离定理，可取 $.758$。

[Fouvry–Radziwiłł，推论 1.1(i) 及其后面关于小素数的说明](https://arxiv.org/pdf/1811.08672#page=3) 给出了 $17/33$ 及不平衡卷积的方法，推论要求 $|a|\le x/12$。当反射中心是输入整数 $N$ 时，$a=N$ 且乘积就在 $(0,N)$。这里直接在没有小因子的模数族上用 [Bettin–Chandee 定理 1，第 2 页](https://arxiv.org/pdf/1502.00769#page=2)。[Pascadi 定理 5.2，第 48 页](https://arxiv.org/pdf/2611.34917#page=48) 的最新小余数幂区间较大，但其 $|a|\le x/12$ 和第三个长度上界 $x^{3/4}|a|^{-1/4}/N_{\rm short}$ 在这里均需另处理。

## 1　一段均方估计

令 $X=N$，$\kappa,\xi>0$ 固定。只需考虑
$$
 X^{1/2+\xi}<Q<X^{17/33-\xi},\quad X^\eta\le U\le X^\delta,\quad
 MU\asymp X,\qquad 0<\eta<\delta<\kappa/4 .
$$
$\delta$ 由 $\kappa,\xi$ 取得足够小。$q\sim Q$ 只取与 $N$ 互素且所有素因子均大于 $X^\kappa$ 的模数，$u\sim U$ 只取不整除 $N$ 的素数。$\gamma_q,\beta_u$ 为模不超过 1 的任意复数，$d\sim M$。则有某个 $c>0$ 使
$$
 \sum_{d\sim M}\left|\sum_{q,u}\gamma_q\beta_u
       \left(1_{ud\equiv N\bmod q}-\frac1q\right)\right|^2
 \ll M U^2 X^{-c}.                                                    \tag{7}
$$
常数可依赖固定参数。可把外层换成 $\psi(d/M)$，其中 $\psi$ 是支撑在 $(1/2,3)$、在 $[1,2]$ 不小于 1 的非负光滑函数。

展开后，$u=u'$ 的部分是 $O(MU)$。因为 $ud-N\ne0$，$|ud-N|\ll X$ 的所有大于 $X^\kappa$ 的素因子按重数总计 $O_\kappa(1)$，所以其可选除数 $q$ 只有 $O_\kappa(1)$ 个。$\sum_{q\sim Q}1/q=O(1)$。

若 $u\ne u'$ 且 $(q,q')>1$，两个同余不能同时成立。否则两式模公共素因子相减，因其与 $N$ 互素，会迫使它整除 $u-u'$。其余交项在 $d$ 上求和后每组 $\ll M/Q^2$，因 $M>Q$。有公因子的模数对至多 $\ll\sum_{r>X^\kappa}(Q/r)^2\ll Q^2X^{-\kappa}$，此块有幂节约。

余下 $u\ne u'$ 且 $(q,q')=1$。对 $d$ 作 Poisson 求和，零频被中心化抵消。含单个同余的非零频因 $M/Q$ 超过固定正幂而任意快速衰减。双同余非零频至多需取 $0<|h|\le H X^\epsilon$，$H=Q^2/M$，其中 $\epsilon>0$ 可任意小。其项为
$$
 \frac{M}{qq'}\widehat\psi\left(\frac{hM}{qq'}\right)
 e\left(hN\left(\frac{\overline{u q'}}q+
                  \frac{\overline{u' q}}{q'}\right)\right).             \tag{8}
$$
各逆元的模数为所在分母。由互反公式，
$$
 \frac{\overline{u q'}}q+\frac{\overline{u' q}}{q'}
 \equiv(u'-u)\frac{\overline{uu'q'}}q+
       \frac1{u'qq'}-\frac{\overline{qq'}}{u'}\pmod1 .
$$
固定 $u,u'$ 及 $q,q'\bmod u'$，末项只改变 $h$ 的系数。中项及 (8) 的光滑权作三变量分部求和。在归一化二倍盒上，$|hN/(u'qq')|\ll |h|/H$，$\widehat\psi$ 及其导数快速衰减，所以各变量至多求导一次的混合导数均为 $O(M/Q^2)$。也可用 $O(X^{O(\epsilon)} M/Q^2)$。对负频取共轭即可。

将 $|h|\sim A$，长度 $L_1\asymp U^2 Q$ 的变量取 $uu'q'$，长度 $L_2\asymp Q$ 的变量取 $q$，$\vartheta=N(u'-u)$。第一变量在不是 $uu'$ 的倍数处系数补零。两个长系数的二范数各 $O(\sqrt Q)$，频率系数的二范数 $O(\sqrt A)$。$\gcd(uu'q',q)=1$ 正好是定理的互素要求。Bettin–Chandee 的界为
$$
 \ll Q\sqrt A\left(1+\frac{|\vartheta|A}{L_1L_2}\right)^{1/2}
 \Big((A L_1L_2)^{7/20+\epsilon}(L_1+L_2)^{1/4}
 +(A L_1L_2)^{3/8+\epsilon}(A L_1+A L_2)^{1/8}\Big).
$$
额外根号 $\ll X^{\epsilon/2}$。将 $A$ 放大到 $HX^\epsilon$，支付 $O(U^2)$ 个余数类组合与 $O(U^2)$ 个小素数组合，再乘 $M/Q^2$。除以 $MU^2$ 后，合计上界为
$$
 \ll X^{O(\delta+\epsilon)}
      \left(Q^{-1/20}H^{17/20}+Q^{-1/8}H\right)
 \ll X^{O(\delta+\epsilon)}
      \left((Q^{33}/X^{17})^{1/20}+(Q^{15}/X^8)^{1/8}\right).
$$
两个括号均有固定负幂余量，因 $17/33<8/15$。先取 $\delta,\epsilon$ 足够小，(7) 成立。

## 2　分离与大点中段

与 BEYOND 第一节相同，给定短集合的点在固定正下限以上，它们的乘积 $q$ 自带 (7) 的无小因子条件。阶乘和在每个模数上的系数有固定上界，含 $N$ 因子的情形由单边际删去。右端形状 $F$ 先截去低于某个正数的点。给右端 $m$ 插入
$$
 K(m)=\frac{\sum_{X^\eta<u\le X^\delta,\ u\nmid N}1_{u\mid m}}
             {\sum_{X^\eta<u\le X^\delta,\ u\nmid N}1/u},
$$
其中 $u$ 只取素数。由阶乘矩 $\mathbb E(K-1)^2\to1/\log(\delta/\eta)$。删掉整除 $N$ 的 $u$ 只损 $O_\eta(X^{-\eta})$ 的倒数和。令 $m=ud$，有 $F(m)=F(d)$，奇数条件可交给 $d$。将光滑窗在二倍盒内按任意固定精度分离，(7) 再用 Cauchy 可将 $1_{ud\equiv N\bmod q}$ 换成 $1/q$，每盒误差 $O(MUX^{-c/2})$。主项由素数倒数和给出。令 $X\to\infty$，再令 $\eta\downarrow0$，即得超过 $1/2$ 的分离。总长在 $1/2$ 附近的薄带及靠近 $17/33$ 的薄带由单边际去掉。小于 $1/2$ 的部分沿用 PROJECT。

在有大点 $x$ 时，单点 $x\in(b,\tau)$ 的读数因而与另一端完整形状独立。令
$$
 Y(\pi)=2\mathbb E[F'\mid\pi],\qquad F'=x'1_{x'>\alpha}.
$$
由 PROJECT，$0\le Y\le1$。给定 $x$ 时，在上述区间有 $\mathbb E[Y\mid x]=2p$。取 $2\alpha>1+\tau$，且 $\phi\ge1$ 于 $(\alpha,1]$。在 $b<x<\tau$ 时，原投影等于
$$
 P_\phi=\sum_{t>\alpha-x} t\phi(x+t)
$$
其中 $t$ 取余因子中的点。因 $\alpha-x>(1-x)/2$，至多出现一项。按阶乘矩，出现概率为 $\log((1-x)/(\alpha-x))$，出现时权至少 $\alpha-x$。于是
$$
 \mathbb E[P_\phi(1-Y)\mid x]
 \ge(\alpha-x)\left(\log\frac{1-x}{\alpha-x}-2p\right).
$$
BEYOND 的附加权 $C$ 和 TRACE 的 $T_f$ 在此处均消失。故在 BEYOND (6) 或 TRACE (C) 的右端可加
$$
 2\int_b^\tau(\alpha-x)\left(\log\frac{1-x}{\alpha-x}-2p\right)\frac{dx}{x}
 \ge 2(\alpha-\tau)\left(\log\frac b{\alpha-b}-2p\right)\log(\tau/b),     \tag{9}
$$
后一个下界用于括号为正的本例。系数 2 来自将原先 $\tfrac12 \mathbb E[1_M P_\phi]$ 替换为 $\tfrac12 \mathbb E[1_M P_\phi Y]$ 后整式再乘 4。

## 3　两条数值路径

[证过] 运行 python3 -B single.py 和 python3 -B single.py --verify。保持 BEYOND 的 $u,\lambda$ 和 $\phi$ 的系数，改 $\alpha=.761$，同步改 $p=1-\alpha$。原 (6) 右端约 $-.00147457$，(9) 增量至少 $.00252600$，合计大于 $.0010514$，极限概率超过 $.0001168$。保持 TRACE 的两组多项式系数，改 $\alpha=.758$，合计大于 $.0002966$。后一路用到 Bettin–Chandee 单一外部三线性输入。两个对数下界都取双曲反正切展开的前 20 项。所有分母及平方根的舍入沿原程序。
