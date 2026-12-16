# X89 · 从逐中心整数直接删去两端恰为三枚的未知量

2026-12-16 [B]。[推过]。本稿用光滑线性权，独立于形状极限、层密度上界和平方权的主项。指数估计见 [LONGPAIR](LONGPAIR.md)，四维整数积分见 [CAPACITY](CAPACITY.md) §4。后者的原推导用平方权，本文把每侧的额外模长从 $2\eta$ 减到 $\eta$，并给出另一种实现。

## 1　量词

固定闭区间 $I\subset(0,1)$，$|I|>0$。令 $N$ 趋于无穷经过所有偶数，$L=\log N$，
$$
 S=\prod_{p\mid N}\frac p{p-1}\prod_{p\nmid N}(1-(p-1)^{-2}),\qquad
 [F,G]=\frac{L^2}{S|I|N}\sum_{x+y=N,\ x/N\in I}F(x)G(y).
$$
$P=1_{\rm prime}$，$g_N=[P,P]$。把每个平方自由的 $n$ 记为递增列 $t_i=\log p_i/\log n$。令 $\mathcal M_{N;k\ell}$ 为上式归一的计数测度，限制到两端均平方自由且分别有 $k,\ell$ 枚因子，横纵坐标分别为两份列。参考 $\nu_k$ 是单纯形 $\sum t_i=1$ 递增部分上的 $dt_1\cdots dt_{k-1}/\prod t_i$，$\nu_1$ 是单点质量一。置 $\Delta_{N;k\ell}=\mathcal M_{N;k\ell}-\nu_k\otimes\nu_\ell$。每一项都只对绝对可积的权求值。

**定理。** 对每个 $c<.020415992$，存在固定整数 $D$，以及有限个与 N 无关的有界分片光滑函数 $V_{k\ell}$，使
$$
 \liminf_{N\to\infty,\ 2\mid N}
 \left(g_N-\sum_{k,\ell\ge3,\ 7\le k+\ell\le D}
        \int V_{k\ell}\,d\Delta_{N;k\ell}\right)>c.                 \tag{1}
$$
特别地，一条有 $g_N\to0$ 的偶数列在同一批有限层上必须有小于 $-c$ 的固定有号偏差。取 $c=.019$ 即可使用。若每个有至少三枚对四枚的层的偏差对紧内域上的连续函数都趋零，则由下述边界和小片估计，$\liminf g_N\ge.020415992$。这里的层条件同时含交换左右。公式 (1) 本身不需要此假设。

## 2　统一小因子和层尾

对任意固定 $B\ge1$，$0<\gamma\le1$，定义
$$
 H_U(n)=\prod_{p\mid n}B\min(1,U\log p/L)^\gamma,\qquad U\ge1.
$$
每个不同素数只取一次。存在常数 $C=C(B,\gamma)$ 使
$$
                       [H_U,H_V]\ll_{B,\gamma,I}(1+U+V)^C .          \tag{2}
$$

**证明。** 取 $\rho=.01$。对 x 所有 $\le N^\rho$ 的不同素因子按递增排列。若其乘积不超过 $N^\rho$，取全体之积 d，置 $z=\rho$，余下代价 $\le B^{1/\rho}$。否则取第一次越过 $N^\rho$ 的前缀积 d，末个素数在 $(N^{z/2},N^z]$，$z=\rho 2^{-j}$，$j\ge0$。此时 $N^\rho<d\le N^{2\rho}$，余下代价 $\le B^{2/z}$。对 y 独立取 e、$z'$。记 $v=\min(z,z')/2$。

给定 d、e，有解必需 $(d,e)\mid N$，此时 x 落在模 $[d,e]_{\rm lcm}$ 一个余类上。每个 $\ell\le N^v,\ \ell\nmid de$ 排除 $x,y$ 之一被 $\ell$ 整除的余类，即 $\ell\nmid N$ 时两类，反之一类。上界筛与 Mertens 乘积给归一行数上界
$$
       \ll_I v^{-2}\frac{(d,e)}{de}
                 \prod_{\ell\mid de}(1+C_1/\ell).                   \tag{3}
$$
可用 [Ford，定理 2.4](https://ford126.web.illinois.edu/sieve2023.pdf)，筛限 $N^v$。因 $[d,e]_{\rm lcm}\le N^{4\rho}$，筛的余项 $O(N^v\log(2N^v))$ 一致可吸收。若 $vL$ 有界直接计数。跳过 2 也由绝对常数覆盖。

在发生越界的一侧再乘 $d^{A/(zL)}e^{-A\rho/z}\ge1$，这里指数函数的底为自然常数。另一侧同理。放开前缀和乘积限制，保留素因子上限。局部展开包含四项，除常数外，分子最多为常数乘单侧权或两侧权之积，分母均为 p。双侧同现时只允许 $p\mid N$，去掉此限制仍足够。对每侧有
$$
 \sum_{p\le N^z}\frac{\min(1,U\log p/L)^\gamma}{p}
        \ll_\gamma 1+\log(1+U),\quad
 \sum_{p\le N^z}\frac{p^{A/(zL)}-1}{p}\ll_A 1 .
$$
前式在 $N^{1/U}$ 切开后用 Mertens 或分部积分，后式用 $e^{At}-1\le Ae^A t$。双权积的额外指数按两个因子分别展开，任一因子 $\le e^A$。Euler 积因此至多为 $(1+U+V)^{O_{B,\gamma}(1)}$ 乘只依赖 A、B、$\gamma$ 的常数。取 $A\rho>2\log B$，越界情形的 $z^{-2}B^{2/z}\exp(-A\rho/z)$ 几何可和。得 (2)。

**后果。** 对在零点左方光滑延拓为紧支撑的固定函数 f，置
$$
 Df(n)=\sum_{d\mid n}\mu(d)f(\log d/\log n),\qquad
 Df(t)=\sum_{J\subseteq[k]}(-1)^{|J|}f\big(\textstyle\sum_{i\in J}t_i\big).
$$
Fourier 反演使绝对值由 $H_{C_I(1+|\xi|)}$ 对 $|\widehat f(\xi)|d\xi$ 的积分控制，取 $B=2,\gamma=1$。在平方自由行可任意增大 B，从而（两端各用一个光滑核，或把一端换成 P）对每个固定 $b>1$，$k+\ell>D$ 的绝对贡献 $\ll_{b,f,g,I} b^{-D}$。若某个素因子 $\le N^\delta$，改用 $\gamma=1/2$，再提出一份 $(U\delta)^{1/2}$，得到 $O(\sqrt\delta)$。对更大的平方因子，用 $N^{o(1)}$ 的逐行上界及 $O(N^{1-\delta}+\sqrt N)$ 的行数。先取 N 极限再令 $\delta\downarrow0$ 即可删去非平方自由行。这些估计允许乘任何固定数量、下端点有正下界的素因子计数，因为各计数有固定上界。

相应的参考积分同样满足上述尾界。在未排序单纯形除以 $k!$，选最大坐标支付 $1/t_{\max}\le k$，余下每项积分为 $B(\gamma^{-1}+\log U)$，于是总和按至多 $k^2/k!$ 乘该数的 $k-1$ 次幂可控。对给定紧内域，形状坐标靠近任一固定内点的实际质量也可控制。取 $0<\delta$ 小于各坐标下界及 $\rho$，所有素因子大于 $N^{\delta/2}$。指定一枚因子 $p$，其指数在长度 $\epsilon$ 的固定小区间，端点远离 0、1。若 $p\mid N$，其行总数有幂节约。否则对 $x=pm,y=N-pm$ 的 m 作两类上界筛，取筛指数小于 $\delta/4$ 和 $1-\log p/L$ 的一半。所得归一和 $\ll_\delta\sum_p1/p\ll_\delta\epsilon+o(1)$。故标记段可取开、闭或半开，且 $\log p/\log n$ 可在段标记中换为 $\log p/L$。这个论证只用于单个因子坐标的固定分段面。
## 3　两个校准和第一次消元

取光滑非增函数 $\psi_a$，在 $[0,1/2-a]$ 上为一，$[1/2-a/2,\infty)$ 上为零，中间用固定函数缩放。设 $0<h<a/2,\ 0<a<1/66$。置
$$
 \phi_a(t)=\tfrac12(\psi_a(t)+1-\psi_a(1-t)),\qquad
 J=D\phi_a,\quad Z=D\psi_h .
$$
按常值把 $\psi_a$ 向负半轴延拓，故 $\phi_a$ 在 $1/2+a$ 起恒零。平方自由时互补子集正好给出
$$
 D\phi_a=1_{\{k\ {\rm odd}\}}D\psi_a,\qquad J=P-T,\qquad Z=P+B_h+Y .
$$
这里 $T=-1_{k\ge3}J,\ B_h=1_{k=2}Z,\ Y=1_{k\ge3}Z$。由 §2 只用在平方自由表上的等式。

实际表上，一致有
$$
 [P,Z],[Z,P],[J,Z],[Z,J],[J,J]=o(1) .                                \tag{4}
$$
每个固定参数分别取极限。前两式用 Bombieri–Vinogradov，后三式用任意系数双端校准，后者只需 Bettin–Chandee 定理 1。细节如下。以 $L^C$ 段冻结 $\log x,\log y$，用固定除数矩，C 任意足够大。前两式的模数严格短于 $N^{1/2-\epsilon}$ 且系数有界。与 N 不互素时素数端整除 N，至多 $O(L)$ 个地址。主项 $\sum_{(d,N)=1}\mu(d)\psi_h(\log d/\log X)/\varphi(d)$ 对任意固定 A 为 $O_A(L^{-A})$，因为该级数等于 $1/\zeta(1+s)$ 乘局部比值
$$
 \prod_p\frac{1-1_{p\nmid N}p^{-s}/(p-1)}{1-p^{-1-s}} .
$$
记 $\tau=1/(10\log L)$。后者的绝对系数在 $s=-\tau$ 的和至多 $L^{O(1)}$，按 $p\mid N$ 在 $L^2$ 切开，$p\nmid N$ 用 $1+O(p^{-2+\tau})$。大于 $N^\lambda$ 的卷积变量因而节约 $N^{-\lambda\tau}$，取固定小 $\lambda>0$。其余变量用光滑核在 0 附近恒一及 $\sum_{d\le X}\mu(d)/d\ll_A(\log X)^{-A}$ 分部求和。

后三式的两个模长均小于 $N^\theta,\ \theta<17/33$。对一般有界系数，均值等于 CRT 主项
$$
 |I|\sum_{(d,e)\mid N}\frac{(d,e)}{de}\alpha_d\beta_e
                    +O_A(L^{-A})                                    \tag{5}
$$
（均值在此用 $1/N$ 归一）。具体地，提取 $r=(d,e)\mid N$ 后两模数各除 r，中心 $R=N/r$。对第一个倍数作 Poisson。光滑化内窗及分离见 [ENERGY](ENERGY.md) §2，改用 $L^{-C'}$ 宽度。两模长 $M,Q\le R^\theta$，频长 $H\ll (MQ/R)R^\epsilon$。用 [Bettin–Chandee，定理 1](https://arxiv.org/pdf/1502.00769#page=2)，参数取 $\pm R$。三列二范数之积 $\ll(HMQ)^{1/2}$。乘回 $1/(rMQ)$ 后，该定理的两项分别至多
$$
       r^{-1}R^{(33\theta-17)/20+O(\epsilon)},\qquad
       r^{-1}R^{(15\theta-8)/8+O(\epsilon)} .
$$
两指数负，$R\ge N^{1-\theta}$，对数损失可吸收。对应的零频即 (5)。对 d 的 Möbius 列固定 e，上述 Euler 比值改为
$$
                 \prod_{p\mid e}
                   \frac{1-1_{p\mid N}p^{-s}}{1-p^{-1-s}} .
$$
在 $-\tau$ 处绝对系数和的上界记为 $B(e)=\prod_{p\mid e}(1+1_{p\mid N}p^\tau)/(1-p^{-1+\tau})$。即使对固定 j 再乘除数函数 $\tau_j(e)$，也有
$$
    \sum_{e\le N}\tau_j(e)B(e)/e\ll_j L^{O_j(1)}.
$$
按局部几何级数和前述分界可得。卷积估计完全相同。这里也证明了 (5) 主项中一端有短平顶 Möbius 核、另一端任意固定阶除数有界时的消失。

由 (4) 得 $[T,Z]=[Z,T]=o(1)$，展开 $[J,J]$ 得
$$
 g_N=\int K\,d\mathcal M_N+O_{I,a}(h)+o(1),\qquad
 K=-T\otimes T-T\otimes Y-Y\otimes T .                             \tag{6}
$$
确实，漏项为 $-[T,B_h]-[B_h,T]$。$|B_h|\le1$ 且仅当 $y=pq$ 的小因子 $p$ 在 $N^{1/2-h+O_I(1/L)}$ 与 $\sqrt N$ 之间时非零。固定 p，对 $q,x=N-pq$ 用 §2 的前缀筛，只在 x 上选择 d。因 p 大于筛限，筛密度在 $\ell\nmid d$ 时仍为一类或两类，候选长 $N/p\ge\sqrt N$，余项仍可吸收。每个 p 的归一贡献 $\ll_{I,a}1/p$，求和即得 $O_{I,a}(h)+o(1)$。

参考表也满足 (6)，左边为 1。事实上任意光滑紧支撑 f 有
$$
                       \int Df\,d\nu=-f'(0).                         \tag{7}
$$
对 $f(t)=e^{i\xi t}$，在总长度 $r>0$ 的未排序单纯形上把各层加总。它是 $(1-e^{i\xi t})/t$ 的卷积指数减去原点质量。对 r 作 Laplace 变换得到 $\exp(\log((s-i\xi)/s))-1=-i\xi/s$，所以在 $r=1$ 处为 $-i\xi$。各固定有界 r 区间上卷积级数局部一致收敛，Fourier 反演由 §2 的参考尾界保证。故 $\int T\,d\nu=1,\ \int Y\,d\nu=-1+O(h)$。相减得
$$
                g_N=1+\int K\,d\Delta_N+O_{I,a}(h)+o(1).             \tag{8}
$$
## 4　在两端同时超过半长的盒上做减法

平衡三片 $C$ 满足最大坐标严格小于 $1/2$。在一端写成 $(d,x-d,1-x)$，另一端写成 $(e,y-e,1-y)$。本节 x、y 为坐标和。取 [CAPACITY](CAPACITY.md) §2 所定义的开集 $\mathcal O\subset C\times C$。每个内点有两端各两枚标记的四维坐标盒 Q，闭包仍服从一次固定分拆的 [LONGPAIR](LONGPAIR.md) 条件，有严格余量。取段 $B_1,B_2$、$B_3,B_4$ 按升序且每端两两分离。任何被选两枚在三片层必为最小两枚，合计小于 1，余片比第二枚大。令 $M_{ij}$ 为落入对应两段的素因子数之积。取光滑 f 在 0 附近恒一，支撑在 $[0,\eta)$，$\eta$ 小于上述四个段及余片长度的下界，也小到在两模长各加 $\eta$ 仍可用同一不等式。置
$$
                     W_Q=(M_{12}Df)\otimes(M_{34}Df).
$$
权的限制为
$$
   W_Q=0\ \text{若某端少于三片},\qquad (W_Q)_{33}=1_Q,\qquad
                       \int W_Q\,d\Delta_N=o(1).                    \tag{9}
$$
前两项逐点成立。末项甚至在实际表和参考表各自趋零。

实际表先按 §2 冻结分母并改标记为 $\log p/L$。两枚被选素数 p、q 都大于 $N^\eta$，对 $pq\mid x$ 的条件展开 Df 时直接得到模数 $pqd$。一端把一枚作单独的第一变量、另一枚与 d 合成第二变量，对面全合成第三变量。各合并系数由固定阶除数函数控制。由 LONGPAIR 得到 (5) 的 CRT 主项，误差有固定幂节约。先删去标记素数整除 N 的项和两端有共同标记的项。实际表每个这类整除条件节省固定幂。主项中固定一枚 $p\mid N$，模数 $D,E$ 的系数各为 $N^{o(1)}$，在 $p\mid D$ 下按 $r=(D,E)\mid N$ 求和，每个 r 最多为 $N^{o(1)}/[r,p]_{\rm lcm}$，合计 $\ll N^{o(1)}/p$。同标记必整除 N。其余情形四标记各提出倒数，与任一端的短核模数全互素，主项剩余为两个短核的 CRT 和，按 §3 省任意对数幂。各段倒素数和有界。参考表先挑出所标两枚 $s,t$，其测度为
$$
                \frac{ds\,dt}{st}\frac1r\,d\nu_j,\qquad r=1-s-t,
$$
其中 j 是余片数，余片归一到 1。Df 在余片上用 $v\mapsto f(rv)$，(7) 给零。§2 允许绝对交换。证毕。

## 5　只付未校准区域的参考质量

令 $\tau_u=-D\psi_u$ 限在三片，写 $s\le t\le r$。有
$$
 \tau_u=
 \begin{cases}
   \psi_u(t)+\psi_u(r),&r<1/2,\\
   \psi_u(t)-\psi_u(s+t),&r\ge1/2 .
 \end{cases}                                                       \tag{10}
$$
边界两式相同。故 $0\le\tau_u\le2$，在 C 上 $\tau_h\ge\tau_a$。三三层
$$
        K_{33}=\tau_a\otimes\tau_h+\tau_h\otimes\tau_a
                                      -\tau_a\otimes\tau_a .
$$
只要**至少一端**属于 C，便有 $K_{33}\ge0$。在 §4 的任意固定有限批紧内盒上，a 足够小且 $h<a/2$ 时恒等于 4。只剩两端均在 C 外时的负贡献，至多 $\tau_a\otimes\tau_a$。以下给出一致上界
$$
 \limsup_N\int_{C^c\times C^c}\tau_a\otimes\tau_a\,d\mathcal M_{N;33}
                   \ll_I a(1+|\log a|)^4 .                         \tag{11}
$$

在 $r\ge1/2$ 上非零强制 $s+t>1/2-a,\ t<1/2-a/2$，且由导数界 $\tau_a\ll\min(1,s/a)$。此处 $t>1/5$。在第一端固定最小两枚素数之积 m，其指数在 $[1/2-a+O_I(1/L),1/2]$。置 $x=mp,\ y=N-mp$，p 是大素数。若 $(m,N)>1$，第二端与 m 共享素因子；以下的计数包括此情形。在第二端取所有 $\ell\le N^\rho$ 的因子之积 d。因仅三枚，$d\le N^{3\rho}$。第二端权至多常数乘
$\prod_{\ell\mid d}\min(1,\log\ell/(aL))$，因为至多一枚指数小于 a。对 p 的条件要求 $(d,m)\mid N$，给出模 $d/(d,m)$ 的一个余类。对 $\ell\le N^\rho,\ell\nmid dm$ 筛去 $\ell\mid p(N-mp)$。照 (3) 归一行数至多
$$
               \ll_I\frac1m\frac{(d,m)}d\prod_{\ell\mid dm}(1+C_1/\ell).
$$
这里 $N/m\ge\sqrt N$，筛余项仍可吸收。d 与 m 共享的素数只有至多两个候选。其余至多三枚的带权和各为 $O(1+|\log a|)$。求和 d 后得 $O_I((1+|\log a|)^3/m)$。固定 m 的较小素因子，另一枚的指数至少 $1/5+o(1)$ 且限制在长度 $a+O_I(1/L)$ 的区间，倒素数和 $\ll a+o(1)$。较小一枚乘 $\min(1,\log p/(aL))$ 再求倒数和仅花 $O(1+|\log a|)$。这给 (11)。

对参考表用 (10) 得 $\int_{C^c}\tau_a\,d\nu_3=O(a(1+|\log a|))$，可按 $s+t$ 积分，t、r 远离零。C 上用有界收敛，$\nu_3(C)=\pi^2/12$。故
$$
                 \int K_{33}\,d(\nu_3\otimes\nu_3)
                              =4\nu_3(C)^2+o_{a\to0}(1)             \tag{12}
$$
对 $0<h<a/2$ 一致。

令 $\epsilon>0$。由 [CAPACITY](CAPACITY.md) §4 的整数界，可在 $\mathcal O$ 取固定有限个互不相交、闭包在有效域内的 Q，使其并集以外的 $C\times C$ 参考质量小于 $.244896002+\epsilon$。可取紧内小盒并缩小以留出边界空隙。置 $W=\sum W_Q$。由 (9)–(12)，
$$
 \liminf_N\int(K-4W)_{33}\,d\Delta_{N;33}
          \ge-4(.244896002+\epsilon)-o_{a\to0}(1).
$$
先定盒，再取 a 小、h 更小，最后按 §2 取固定 D。令 $V_{k\ell}=(K-4W)_{k\ell}$，代回 (8) 即得 (1)，因为 $1-4(.244896002)=.020415992$。

**接口。** (9) 允许用任意满足同样精确低层读数及校准的权，亦可令 $(W_Q)_{33}$ 等于盒内任意取值于 $[0,1]$ 的紧支撑光滑乘积权。只需总权在三三层不超过一。同一个 Q 若有两种不同实现，其差是高层偏差必须服从的一个齐次方程。权的实现改变 $V_{k\ell}$，并不改变三三层扣除的参考质量。
