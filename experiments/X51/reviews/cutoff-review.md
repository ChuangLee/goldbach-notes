# [B] X51–X52　同一个目标的素数配额与短除数交换

[推过] 首条引理允许合数系数、与主弧分母共因子、随着目标和系数移动的区间。$\log$ 为自然对数，$X\le N\le2X$，$N$ 偶，$L=\log X$。沿用 [X50](../../X50/RESULTS.md) 的完整奇异级数

$$
 S(N)=2\prod_{p>2}\left(1-\frac1{(p-1)^2}\right)
            \prod_{p>2,\ p\mid N}\frac{p-1}{p-2},
 \qquad
 \kappa(s)=\prod_{p\mid s}\left(1-\frac1{(p-1)^2}\right)^{-1}
$$

其中 $s$ 为奇数，各积均按不同素数取。记 $T=X/L^2$。

## 1　可直接调用的形式

**固定 $0<\eta<1,\ 0<\gamma<1/2$，任意 $A>0$。** 除 $O_{A,\eta,\gamma}(X L^{-A})$ 个 $N$ 外，对每个其余 $N$，存在一份例外系数集 $\mathcal E_N\subset[1,X^{1-\eta}]$，

$$
 \sum_{s\in\mathcal E_N}\frac1s\ll_{A,\eta,\gamma} L^{-A}.
$$

对其余一切正整数 $s\le X^{1-\eta},\ (s,N)=1$，以及一切区间 $U\subset[\gamma N,(1-\gamma)N]$ 同时有

$$
 \boxed{\quad
 \#\{p+sQ=N:\ p,Q\text{ 素},\ sQ\in U\}
 =
 \frac{S(N)\kappa(s)}{\varphi(s)}
 \int_U\frac{du}{\log(N-u)\log(u/s)}
 +O_{A,\eta,\gamma}\left(\frac X{s L^A}\right).
 \quad}                                                       \tag{1}
$$

端点可开可闭，空区间主项为零。$s$ 不必平方自由。$s=1$ 自动包含，因充分大时坏集倒数和小于 1。可在看过 $N,s$ 后再选 $U$。这里没有给出单独指定 $N$ 的误差界。

若 $0<\ell<\rho<1$ 固定，$x=s/\sqrt N$，要求 $Q>\sqrt N$，则直接取 $U=(N\max(\ell,x),N\rho)$。这涵盖 $s\le\sqrt N$ 的全段，选择 $\eta<1/2$ 即可。记 $w=(\rho-\max(\ell,x))_+$。当 $w>0$，积分等于

$$
 \frac{wN}{\log N\log(N/s)}(1+O_{\eta,\ell,\rho}(L^{-1})).
$$

此处相对误差单独记账。要任意对数幂的加性余误，保留 (1) 的积分。若 $U$ 长度 $\gg X$，则 (1) 给 $\gg S(N)X/(\varphi(s)L^2)$ 个地址，常数依赖窗口及固定参数。

### 1.1　模数上同时压低坏类的比例

令 $\theta(t;m,b)=\sum_{p\le t,\ p\equiv b\bmod m}\log p$。对 $t\asymp_\gamma X$ 和任意 $D>0$，有

$$
 \sum_{m\le X^{1-\eta/2}}\sum_{b\bmod m}^{*}
 \left|\theta(t;m,b)-t/\varphi(m)\right|^2\ll_D X^2 L^{-D}.       \tag{2}
$$

这是 [Kumchev §5.3 定理 5.3，式 (5.23)，PDF 第 86 页](https://tigerweb.towson.edu/akumchev/distributionofprimesnotes.pdf#page=86) 的 Barban–Davenport–Halberstam 估计。其 $\psi$ 版本右端为 $O_D(t^2\log^{-D}t+M t\log t)$，取 $M=X^{1-\eta/2}$。换成 $\theta$ 时，每个模数的所有类上高次素数幂的平方和不超过总权平方 $O(XL^4)$，仍可吸收。

设主弧分母上限 $Z=L^B$。$B$ 是可按最终精度增大的固定数。对于 $s\le X^{1-\eta}$ 置 $Y=X/s$。对任意固定 $K$、$D_1$，称 $(s,c)$ 坏，若 $(c,s)=1,\ 0\le c<s$，且有 $q\le Z,\ 0\le d<q,\ (c+sd,sq)=1$，在 $t\in[\gamma X/3,3X]$ 某处

$$
 |\theta(t;sq,c+sd)-t/\varphi(sq)|>Y L^{-K}.
$$

则

$$
 \sum_s\frac{\#\{c:(s,c)\text{ 坏}\}}{s^2}\ll_{B,K,D_1,\gamma,\eta} L^{-D_1}.      \tag{3}
$$

先在间隔 $X/L^{K+4}$ 的网格应用 (2)。任意相邻网格间误差的额外变化至多
$O((X/(sq L^{K+4})+1)L+X/(\varphi(sq)L^{K+4}))=o(Y L^{-K})$，因为 $Y\ge X^\eta$。每个 $s,q$ 下，$(c,d)\mapsto c+sd\bmod sq$ 无重复。坏类的 $1/s^2$ 可用对应格点误差的平方乘 $4L^{2K}/X^2$ 支付。$sq\le X^{1-\eta/2}$，同一模数的分解至多 $Z$ 种。格点数和重复数都是固定对数幂，(2) 中的 $D$ 任取即可。这一步不用把 BDH 当作模数内最坏类估计。

### 1.2　压缩素数所在的剩余类

给定好类 $(s,c)$ 和满足 $N\equiv c\bmod s$ 的偶数 $N$，记 $t=(p-c)/s,\ b_N=(N-c)/s$。于是 $p+sQ=N$ 化为 $t+Q=b_N$。先固定一个网格区间 $I\subset[\gamma X/2, 5X/2]$，限制 $p\in I$。令 $J=[\gamma Y/3,3Y]$，定义无权和

$$
 F(\alpha)=\sum_{\substack{p\in I,\ p\equiv c\bmod s\\p\text{ 素}}}
                       e((p-c)\alpha/s),\qquad
 G(\alpha)=\sum_{Q\in J,\ Q\text{ 素}}e(Q\alpha),\qquad e(t)=e^{2\pi i t}.
$$

主弧为 $\alpha=a/q+\beta$，$(a,q)=1,\ q\le Z,\ |\beta|\le Z/Y$，在模 1 意义下互不相交。若有素数同时整除 $s,q$，则

$$
 \sum_{\substack{0\le d<q\\(c+sd,sq)=1}} e(ad/q)=0 .
$$

因为在该素数的完整素数幂分量上对 $d$ 无任何限制，非平凡加性特征之和为零。若 $(s,q)=1$，把 $d$ 改为 $c+sd$ 后，此和为 $\mu(q)e(-a\bar s c/q)$，$\bar s$ 是 $s$ 在模 $q$ 下的逆元。$q=1$ 按相位为 1 处理。主弧上定义

$$
 V_I(\beta)=\int_I\frac{e((t-c)\beta/s)}{\log t}\,dt,\qquad
 V_J(\beta)=\int_J\frac{e(t\beta)}{\log t}\,dt.
$$

由 (3) 给出的好类性质和分部求和，

$$
 F(a/q+\beta)=
 1_{(s,q)=1}\frac{\mu(q)e(-a\bar s c/q)}{\varphi(sq)} V_I(\beta)
 + O(q(1+Z)Y L^{-K}).
$$

指示函数为零时直接将主项定义为零。区间内 $p>sq$，故没有非单位素数。对 $G$ 用 Siegel–Walfisz 后分部求和，任意 $K'>0$ 有

$$
 G(a/q+\beta)=\frac{\mu(q)}{\varphi(q)} V_J(\beta)+O_{K'}(Y L^{-K'}).
$$

这里 $q\le L^B\ll_\eta(\log Y)^B$。主弧总长 $O(Z^3/Y)$，两和原始大小 $O(Y)$，先定 $B$ 再增大 $K,K'$，替换误差可做到 $O(Y L^{-D_2})$，$D_2$ 为任意固定目标。乘相位 $e(-b_N\alpha)$ 后，$b_N+\bar s c\equiv\bar s N\bmod q$。求和得截断系数

$$
 \mathfrak S_{s,Z}(N)=
 \sum_{\substack{q\le Z\\(q,s)=1}}
         \frac{\mu^2(q)c_q(N)}{\varphi(q)^2},
$$

$c_q$ 为 Ramanujan 和。余下积分带前因子 $1/\varphi(s)$。分部积分给
$V_I\ll s\min(Y,|\beta|^{-1})/L$、$V_J\ll_\eta\min(Y,|\beta|^{-1})/L$。系数绝对值和 $\ll S(N)\ll \log L$，且 $s/\varphi(s)\ll\log L$。将 $\beta$ 延至实轴的总误差 $\ll Y(\log L)^2/Z$。傅里叶反演给

$$
 \int_{\mathbb R}V_I(\beta)V_J(\beta)e(-b_N\beta)\,d\beta
 =
 \int_{\substack{t\in I\\(N-t)/s\in J}}
      \frac{dt}{\log t\log((N-t)/s)} .
$$

换元中的因子 $s$ 与 $dQ=|dt|/s$ 抵消。主项最后除以 $\varphi(s)$，无额外的 $s$。

### 1.3　尾和、次弧与全部例外量词

因 $(s,N)=1$ 且 $N$ 偶，无穷级数为 $S(N)\kappa(s)$。每个 $p\mid s$ 删除的局部因子正是 $1-1/(p-1)^2$。取对所有 $s$ 同时支配的尾估计

$$
 R_Z(N)=\sum_{q>Z}\frac{\mu^2(q)|c_q(N)|}{\varphi(q)^2},\qquad
 \sum_{N\le2X}R_Z(N)\le 2X\sum_{q>Z}\frac{\tau(q)}{\varphi(q)^2}
       \ll X Z^{-1+o(1)} .
$$

这里用 $|c_q(N)|\le\sum_{d\mid(q,N)}d$ 及 $\sum_{d\mid q}d\lfloor2X/d\rfloor\le2X\tau(q)$，即使 $q>X$ 也适用。故只需增大 $B$，除 $O(XL^{-A-1})$ 个目标外，所有 $s$ 的截断误差同时 $\le L^{-A-3}$。若只需固定比例下界，另可对所有 $N$ 用 Rankin 指数 $1/\log L$ 得 $R_Z(N)\ll e^{-B}S(N)$，因为 $\sum_{p\le L}(p^{1/\log L}-1)/p\ll1$，$p>L,\ p\mid N$ 的增量合计 $O(1)$。固定正指数的 Rankin 尾估计对这里的对数幂截止不够。

对任一所需固定 $D_3$，先将 $B$ 取得足够大，则次弧 $|G(\alpha)|\ll Y L^{-D_3}$。用 [Tao Notes 8 命题 18](https://terrytao.wordpress.com/2015/03/30/254a-notes-8-the-hardy-littlewood-circle-method-and-vinogradovs-theorem/) 取 $\delta$ 为足够小的固定负对数幂，对 $J$ 的每一初始区间一致成立，随后去掉高次幂并分部求和。若不满足次弧界，该命题给 $q\ll\delta^{-2}\log^{O(1)}Y$ 和 $\|q\alpha\|\ll\delta^{-5}\log^{O(1)}Y/Y$，已落主弧。由 $\int|F|^2\ll Y$ 和 Bessel，次弧对所有整数 $b$ 的误差平方和

$$
 \sum_{b\in\mathbb Z}\left|\int_{\rm minor}F(\alpha)G(\alpha)e(-b\alpha)d\alpha\right|^2
 \ll Y^3L^{-2D_3}.
$$

对 $I$ 的两个端点各用网格步长 $X/L^{A+4}$，区间总数 $O(L^{2A+8})$。取 $D_3$ 足够大并合并这些区间，对每个 $s,c$，次弧误差在任何网格区间超过 $Y L^{-A-1}$ 的 $b_N$ 只有 $O(Y L^{-D_4})$ 个，$D_4$ 可先任选。由网格换到真实区间 $I=N-U$，每个端点最多影响 $O(Y L^{-A-4}+1)$ 个整数，积分变化也足够小，每个相关 $Q$ 都在 $J$。这给出区间一致性。

最后合并。对每个 $s$，每个坏类 $c$ 对应 $O(X/s)$ 个 $N$。按 (3)，在全部目标上对这些 $(N,s)$ 的 $1/s$ 求和为 $O(X L^{-D_1})$。次弧的坏 $(N,s)$ 对应倒数和至多

$$
 \sum_{s\le X^{1-\eta}}\frac1s\,s\cdot O((X/s)L^{-D_4})
 \ll X L^{1-D_4}.
$$

取 $D_1,D_4>2A+3$，再用 Markov，并加上坏奇异级数目标，得到 (1) 精确的两层例外。所有参数的选择次序是先定 $A,\eta,\gamma$ 和次弧节省，再定主弧宽度 $B$，再定主弧内精度 $K,K'$ 和 (2) 中的节省。没有对任意指定的单一大模数、单一剩余类要求素数定理。


## 2　全额装载的窄带检验

[推过] 令 $\ell=.55,\ \rho=.60$，$Q>\sqrt N$，记 $C_s$ 为 (1) 在此窗口的实际行数。取

$$
 .57\sqrt N<m<.60\sqrt N,\qquad
 \mu^2(m)=1,\quad (m,N)=1 .
$$

删去任何具有坏因子 $s\mid m,\ s\in\mathcal E_N$ 的 $m$，包括 $s=m$。对充分大的好 $N$，所有余下 $m$ 可同时装载其全部 $C_m$ 行，即对每个需用到的真因子 $s$，

$$
 \sum_{\substack{m\text{ 保留}\\s\mid m,\ m>s}} C_m
 \le (6\pi/19+o(1)) C_s<C_s .                         \tag{4}
$$

证明时 $s$ 自动 $\le .20\sqrt N$，因 $m$ 奇且 $u=m/s\ge3$。故 $w_s=.05$，$w_m\le.03$。把 $u$ 的范围记为 $(a,b)$，$a=.57\sqrt N/s,\ b=.60\sqrt N/s,\ b/a=20/19$。$\kappa(m)/\varphi(m)$ 因平方自由而按 $s,u$ 分解。用 (1)，将各项的精确积分作相对 $O(1/L)$ 的替换。加性余误即使 $w_m$ 极小时也可单独加总，上界为
$O((N/(sL^A))\sum_{a<u<b}1/u)=O(N/(sL^A))=o(C_s)$。故只需估计

$$
 \frac{.03}{.05}\sum_{\substack{a<u<b\\ u\text{ 奇}}}
 \frac{\mu^2(u)\kappa(u)}{\varphi(u)}
 \frac{\log(N/s)}{\log(N/(su))}.
$$

若 $b\le L$，对数比为 $1+o(1)$。去掉平方自由限制后，以
$h(d)=\mu^2(d)\prod_{p\mid d}1/(p-2)$ 记奇数上的非负权，有

$$
 \sum_{\substack{a<u<b\\u\text{ 奇}}}
 \frac{\mu^2(u)\kappa(u)}{\varphi(u)}
 \le \frac1a\sum_{\substack{u\le b\\u\text{ 奇}}}
             \prod_{p\mid u}\frac{p-1}{p-2}
 =\frac1a\sum_{\substack{d\le b\\d\text{ 奇}}}h(d)
                     \#\{v\le b/d:v\text{ 奇}\}
 \le\frac ba\, C ,
$$

$$
 C=\prod_{p>2}\left(1+\frac1{p(p-2)}\right)
   =\prod_{p>2}(1-(p-1)^{-2})^{-1}
 \le\prod_{i\ge1}(1-(2i)^{-2})^{-1}=\pi/2 .
$$

若 $b>L$，对数比至多 2。此时 $d\le\sqrt b$ 的奇倍数计数至多 $(1/2+O(1/\sqrt b))b/d$，而 $d>\sqrt b$ 用 $\sum h(d)/d$ 的绝对收敛，尾为 $o(1)$。故对数比的 2 被奇倍数的 $1/2$ 抵消。两段代价均至多 $.6\cdot(20/19)\cdot\pi/2+o(1)=6\pi/19+o(1)$。这是严格小于 1 的余量。

坏因子删去的 $m$ 仅 $O(\sqrt N L^{-A})$ 个，因为每个坏 $s$ 最多有 $\sqrt N/s$ 个倍数。它们各自至多 $O(\sqrt N)$ 行，合计 $O(N L^{-A})$，可取任意 $A>2$。每个 $sQ$ 都有唯一的大于 $\sqrt N$ 的素因子，故不同 $s$ 的库存不会冲突。同一 $s$ 只需按需求无放回分配即可。窗口若包含 $Q=\sqrt N$，另有这一枚可能的素数，至多产生 $O(\sqrt N)$ 个地址。

## 3　多因子输入和 $2/3$ 以下的交换

[推过] 以下结论同样可取除 $O_A(X L^{-A})$ 以外的所有偶数，且与 (1) 使用同一批好目标。在 $N/4<p\le N/3$ 和 $.40N\le p\le.45N$ 都成立。更一般地可用任何固定的 $0<\alpha<\beta<1$ 的素数窗口。所有素数带数目固定，隐常数可依赖于各带。

### 3.1　分离指数带

指定 $r\ge2$ 枚素数 $q_i$，对应两两分离的固定开指数区间 $(a_i,b_i)\subset(0,1)$，即 $X^{a_i}<q_i<X^{b_i}$。要求存在内点 $\xi_i\in(a_i,b_i)$ 使 $\sum_i\xi_i=1$。则有 $\gg S(N)T$ 个反射行 $N-p=\prod_i q_i$。平方自由与表示唯一由分离直接保证。固定任意真子集的素因子及其乘积 $s$ 后，这类行的数量 $\ll S(N)T/s$。

先将 $N\in[X,2X]$ 划为有限个足够短的比例块。在每一块各取一段公共的 $p$ 区间 $I$，长度 $\asymp X$，包含于所有 $(\alpha N,\beta N)$ 内，另取固定区间 $J\subset[cX,2X]$ 容纳该块的全部 $N-I$，其中 $c>0$ 固定。把前 $r-1$ 带缩成包含 $\xi_i$ 的固定小子带，使每个允许乘积 $b=\prod_{i<r} q_i$ 的 $J/b$ 都在末带中，尺度 $\ge X^\delta$，$\delta>0$ 固定。令

$$
 A(\theta)=\sum_{p\in I}(\log p)e(p\theta),\qquad
 B(\theta)=\sum_b\sum_{Q\text{ 素},\ bQ\in J}(\log Q)e(bQ\theta).
$$

第一串求和也只取素数。第二串每个频率 $n$ 的系数不超过 $\sum_{d\mid n}\Lambda(n/d)=\log n$。次弧只估第一串，第二串用 Parseval 即得除了 $O_A(XL^{-A})$ 个目标外，卷积误差小于任一预定常数倍 $X$。这里与第 1 节同法取分母和弧宽参数。

主弧上所有 $b$ 均与 $q\le Z$ 互素，因各素数带下限为固定正幂。对 $J/b$ 的末枚素数用 Siegel–Walfisz 和分部求和，每项主项是
$\mu(q)\int_J e(t\beta)\,dt/(b\varphi(q))$，每项误差 $\ll_K X/(bL^K)$。前 $r-1$ 带互不干涉，故 $\sum_b1/b$ 等于对应素数倒数和的乘积，趋向严格正的常数。另一串的主项同样对应 $I$。由第 1.3 节，卷积主项为 $S(N)|I|\sum_b1/b$，积分延长与截断余误均足够。去掉两端素数对数权即得下界。

固定真子积 $s$ 的上界只需把剩余素因子中一枚放在末位 $Q$，其余自由者乘积记 $v$。对 $Q,N-svQ$ 作 [X50 第 4 节](../../X50/RESULTS.md) 两线性式上筛，得 $O(S(N)T/\varphi(sv))$。所有因子都在固定正幂带，故 $\varphi(sv)\asymp sv$，对 $v$ 的倒数和 $O(1)$。即使 $(sv,N)>1$ 也不会多出行，因窗内 $p$ 大于 $sv$ 的每枚素因子。

### 3.2　逐个子积的库存

取有限组指定真子积 $s$，要求各自素数指数上限之和 $<1$。用 (1) 即有 $\gg ST/s$ 个 $p+sQ=N$ 的配额，除非 $s$ 含有 $N$ 的素因子或列于 $\mathcal E_N$。前种情形第 3.1 节的行本就不存在。后一种用刚证的逐 $s$ 上界扣去至多 $O(ST\sum_{s\in\mathcal E_N}1/s)=o(ST)$ 个原行。若希望用 $Q>\sqrt N$ 保证库存互异，将子积的指数和限制到 $<1/2$ 即可。

即使配额常数小于上界常数，仍可贪心保留固定比例。把每个原行看成对固定多个子积各需求一份。尽量多选到再也不能添行。未选行必含某个耗尽配额的子积。每个耗尽者能解释的原行数至多为已用配额的常数倍，所有配额的消耗总和至多为所选行数乘每行的固定需求数。因此已选仍 $\gg ST$。若同一子积在一次需求中要固定多份，预先把可用配额除以该常数再取整，因配额 $\gg ST/s\to\infty$ 而无影响。

这直接涵盖把 $abc$ 换成 $uabc$，并把三种系数换成 $ua,ub,uc$ 的版本。选取四个分离指数带，指数和存在等于 1 的内点，且各 $ux$ 的上界 $<X^{1/2-\delta}$。各 $ux$ 的表示由分带唯一，$uxQ$ 的 $Q$ 也唯一。若还需要 $uQ$ 库存，就把 $u$ 加到指定子积中。

### 3.3　核验原三因子交换

取 $\theta<2/3$，三个带在 $1/3$ 附近互不重叠，指数和能达 1，且每个指数在 $(0,\min(1/2,1-\theta))$ 内。于是每个两因子乘积严格超过 $N^\theta$，每枚相应 $Q_x=(N-p_x)/x$ 也严格超过 $N^\theta$，$x=a,b,c$。第 3.1–3.2 节给 $\gg ST$ 个原行和彼此不重复的 $aQ_a,bQ_b,cQ_c$ 库存。由 (1) 的 $s=1$，还能每次配两枚新的反射素数，必要时把批量截为原常数比例。

一边放 $abc$ 与两枚真素数，另一边放 $aQ_a,bQ_b,cQ_c$。总行数都为 3。对所有 $1<d\le N^\theta$，可能被计的只有 $a,b,c$ 中的在界内者，每种两边恰各一次。每张袋均为一张真平方自由子表。全部 $A_d$ 一致，素数数目相差 $\gg ST$。若还要共同背景，可在两边加入两袋并集之外的任意相同真行。未给予原始名单或逐行数值。

另有两项边界。

* 若同时读全部 $\le N^\xi$ 的素因子任意阶共现，只要 $\xi<\min(1/2,1-\theta)$，就可令 $b,c$ 两带均严格高于 $\max(\xi,1/3)$ 而低于 $\min(1/2,1-\theta)$，$a$ 的指数用余量补到 1。每行最多一枚在小因子范围内，因而整份小因子集合的直方图也一致。
* 若仅要求小素因子任意阶共现且 $\xi<1/2$，直接用两枚都高于 $N^\xi$ 的分离素因子及真素数作等量替换即可。两边的所有小因子集合都为空。只有在同时要求更大范围的 $A_d$ 时，才需另外检查两因子中是否有一枚会被读到。

**复核来源。** 先用本地 recall 的“匿名反射子袋共享全部短除数读数，三枚分离素因子同址交换”，沿 prior 查看 **fact:X42-common.rough**、**paper:KT-BV**、[X50 第 3–4 节](../../X50/RESULTS.md)、[graph-check 第 5 节](graph-check.md)。原先只对 $s\le X^{1/2-\delta}$ 每模最坏类用 BV 的证明足够覆盖分离带，但不能覆盖全体 $s\asymp\sqrt X$。第 1 节明确换成按剩余类均方的 BDH 估计，补上这一范围。
