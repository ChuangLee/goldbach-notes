# 同一侧平方的两个长变量和相反倾斜

2026-12-16 [B]。[推过] 以下不需 GRH、Aquila、H2′。目标是把 [CROSS](CROSS.md) 和 [EVEN](EVEN.md) 的窄带步骤都改成经典输入。此前 [STRIP](STRIP.md) 是另一种条件路线。此处的固定幂 $\epsilon=.03$ 仅为一个方便数值。

## 1　结论

取大偶数 $N$，内区间 $x/N\in I\Subset(0,1)$，$y=N-x$，$L=\log N,\ H=\log L$，$h=L^{.03}$。固定 $0<\delta<1/2$，$z=1$ 或 $L^b$（$b>0$ 固定）。写 $R_z(x)=1_{P^-(x)>z}$。考虑
$$
 D(x)=R_z(x)\sum_{d\mid x}\mu(d)F(x,d).
$$
设 $|F|\le1$，其 $\log d$ 支撑在 $[\delta L,(1-\delta)L]$ 内某一长至多 $10h$ 的区间。以下允许的核满足

* 固定 $x$，关于 $\log d$ 的总变差有统一常数上界。
* 可以在固定有限条 $\log d=\text{常数}$ 处分段。每段内，在 $(\log(x/N),\log d)$ 坐标中有统一 Lipschitz 常数。段端点可单列为点区间。常数和分段点的具体位置可随 $N$ 变。

例如 $F$ 可取区间指示，也可取 $h^{-1}\log(\sqrt x/d)_+$ 再限 $d$ 于平方根附近，除以固定常数即可。$D'$ 可另选中心、分段及核。则
$$
 \sum_{x/N\in I}\Lambda(y)|D(x)|\ll N H^C h L^{-.072},\qquad
 \sum_{x/N\in I}|D(x)D'(y)|\ll N H^C h^2 L^{-.154}.                  \tag{T1}
$$
$C$ 为固定常数。实际上证明给 $.07214\ldots$ 和 $.15428\ldots$。支撑若更窄，右边的 $h$ 可相应缩小至至少 1。第一式的常数按 $I,\delta,b$ 和核的统一常数计。

**后果。** 当两窄带系数各有一个额外 $O(h)$，以上仍均为 $o(N)$。从 [CROSS §2–3](CROSS.md) 的 $U_-=\sqrt N e^{-H^3}$ 移到任意 $U\in[\sqrt N e^{-h},\sqrt N e^{h}]$，或改为 $U(x)=\sqrt x$，所有 $[A,\Lambda],[\Lambda,A],[A,A]$ 各为 $|I|N S(N)+o(N)$。真素数一侧直接用 (T1) 第一式。对于 $[A,A]$，当一端是变化量，另一端中 $d\le U_0=\sqrt N e^{-2h}$ 的部分按原 CRT 及 (CROSS 7) 处理，取截点之差后只剩 $O_A(NL^{-A})$。移动端点时在 CRT 的每组解上再限 $x\ge d^2$，部分求和的代价仍是 $O(L^2)$，主积分内的 Euler 卷积估计对各个 $x$ 一致。余下两端同时窄，用 (T1) 第二式。这里的粗筛 $b$ 不需要随大筛精度变化，可以取任意固定大值。特别地，[EVEN (4)](EVEN.md) 成为无条件的**合数配对公式**。尚需证明相应有号总和有正的线性下界。

## 2　要计算的同侧二次矩

设
$$
 t=7/10,\quad Z=\exp(L^{.9}),\quad V=\exp(L^{.995}),\quad
 \mathcal P=\{L^{b_0}<p\le Z,\ p\nmid N\},\quad b_0>\max(b,10),\quad
 w(n)=t^{\Omega_{\mathcal P}(n)},
$$
$\Omega_{\mathcal P}$ 含重数。误差所需的 $b_0$ 可以任取固定大值。记
$$
          u=.9(1-t)=.27,\qquad v=.9(1/t-1)=.385714\ldots.
$$
将用到两种反面权 $Q$。第一种 $Q(y)=R_V(y)$，并在 $x$ 上要求 $(x,N)=1$；第二种 $Q(y)=1/w(y)$，无此要求。相应取
$$
      \xi=-.995 \quad\text{或}\quad \xi=v.
$$
若第一种加单位条件，写 $J(n)=1_{(n,N)=1}$，否则 $J(n)=1$。核心估计为
$$
 \sum_{x/N\in I} |D(x)|^2 w(x) J(x)Q(y)
       \ll N H^C h^2 L^{\xi-2u},                                   \tag{T2}
$$
以及
$$
 \sum_{x/N\in I} w(x)^{-1}J(x)R_V(y)\ll N H^C L^{v-.995}.            \tag{T3}
$$
(T3) 中取第一种 $J$。先用 $L R_V$ 盖住真素数权，素数幂和 $p\mid N$ 的代价均小于 $N^{.6}$。Cauchy 对 (T2) 第一种和 (T3) 给 $N H^C h L^{.005+v/2-u}$，指数 $-.072142\ldots$。对于第二式，在两端分别用 $w(x)/w(y)$ 和其倒数，Cauchy 给 $N H^C h^2 L^{v-2u}$，指数 $-.154285\ldots$。

## 3　截断与同侧拆分

以下对任一指定 $A$，可在绝对误差 $O(N L^{-A})$ 下用
$$
 Q(y)=\sum_{d\mid y,\ d\le V^{H^2}}\rho(d),\qquad
 \rho=\mu*Q .
$$
这里 $V=\exp(L^{.995})$，$V^{H^2}=N^{o(1)}$。第一种 $\rho$ 就是 $V$-光滑数上的 $\mu$，第二种只含 $\mathcal P$ 素数且 $\rho(p^j)=(1-t)t^{-j}$。若 $\sigma=1/\log V$，两种均有
$\sum|\rho(d)|d^{-1+\sigma}\ll L^{O(1)}$，故尾的绝对一阶平均 $\ll L^{O(1)}e^{-H^2}$。其固定高次平均至多 $L^{O(1)}$，可由绝对除数和的乘性在 $1+1/L$ 处使用 Euler 积，$\mathcal P$ 的下端保证每个固定幂次的几何级数收敛。与任何固定除数幂同乘后，用 Cauchy 或 Hölder 插值即给所述误差。第一种只需 $(d,N)=1$，因 $(x,N)=1$；第二种按定义已有 $(d,N)=1$。对于 $|\rho|$ 也有
$$
 \sum_{d\le V^{H^2}}\frac{|\rho(d)|^j}{\phi(d)}
                \ll_j L^{O_j(1)}                                  \tag{T4}
$$
对任意固定 $j$ 成立。

令 $f(n)=w(n)J(n)R_z(n)$，完全乘法。展开 $|D(x)|^2$，两除数写成 $ga,gb$，其中 $g$ 是 gcd。于是
$$
 x=gabc,\quad (a,b)=(g,ab)=1,\quad
 \mu(ga)\mu(gb)=\mu^2(g)\mu(a)\mu(b).                               \tag{T5}
$$
非平方自由 $x$ 不需删除，$c$ 可与前三者有任意公共因子。注意 $b$ 在 (T5) 表示整数变量，与固定粗度指数分开。平方项的其余因子为
$$
   f(g)f(a)f(b)f(c)\,F(x,ga)\overline{F(x,gb)}Q(N-x).
$$
两核支撑强迫 $|\log(a/b)|\le 10h$。分成 $\max(a,b)>N^{\delta/4}$ 和余下两类。第一类两个 Möbius 变量都至少 $N^{\delta/5}$。第二类
$g\ge N^{3\delta/4}$ 且 $c=x/(ga b)\gg_I N^{3\delta/4}$，此处 $ga\le N^{1-\delta}$。

## 4　两个 Möbius 变量均长

这一类有任意固定对数节省。为使变量可分，先固定 $g,c$，把 $a,b$ 各自按对数网格 $L^{-C_0}$ 切，并在 $ga,gb$ 的各个分段断点切开。矩形上给定 $x=gabc$，两核用常数逼近，误差 $O(L^{-C_0})$ 可乘固定除数矩。$x/N$ 窗边只涉及 $O(NL^{-C_0}+1)$ 个整数，Cauchy 后同样可用。$C_0$ 先取决于所需精度，矩形数为固定对数幂。

用 $\sum_{k\mid a,b}\mu(k)$ 展开互素，$k>L^{C_1}$ 的尾仅在 $x$ 有 $k^2\mid x$ 时出现。此类整数至多 $O(N L^{-C_1})$，每个 $x$ 用固定除数权与绝对截断权控制，取 $C_1$ 足够大。对 $k\le L^{C_1}$ 令 $a=k a',b=k b'$，非零项要求 $k$ 平方自由且 $(a'b',kg)=1$。给定 $g,c,k$，只需估计长 $A_1,A_2\ge N^{\delta/6}$ 的两个区间（长度至多其尺度），其端点带 $|\mu|f\le1$，实际系数为 $\mu(n)f(n)1_{(n,kg)=1}$。模 $d$ 条件为
$$
              a'b'\equiv N(gck^2)^{-1}\pmod d,
$$
非单位则无解。正交展开，写 $d=q r$，$q$ 是本原导子。对固定 $r$ 只须在两段各另加 $1_{(n,r)=1}$，原始特征自己处理 $q$ 的单位条件。

若 $q\le L^{C_2}$，每个长和都任意省对数，包括主特征。事实上对任意 $M\le N^4$，
$$
 \mu(n)f(n)1_{(n,M)=1}=\mu*\nu_M(n),
 \quad \nu_M(p^j)=1-f(p)1_{p\nmid M}\quad(j\ge1).
$$
在 $1-1/\log V$ 的绝对级数 $\ll L^{O(1)}$，因为额外素数只在 $p\le Z$ 或 $p\mid MN$ 上。$p\mid MN$ 中大于 $L^{10}$ 的至多 $O(L)$ 枚。第二因子超过 $N^{\delta/20}$ 的调和尾任意省对数，其余用 Möbius 形式的 Siegel–Walfisz，允许在长区间内取任意子段。用 (T4) 求和，低导子总贡献为 $O_B(A_1A_2 L^{-B})$，$B$ 任取。

高导子时先去掉 $|\rho(d)|>L^{C_3}$ 的项。固定 $d$ 的同余求和计数至多 $A_1(A_2/d+1)$ 的常数倍，因 $d=N^{o(1)}$；(T4) 允许先取 $C_3$ 充分大。也可先在拆导子之前作此截断。剩下取 $q\asymp Q_0>L^{C_2}/2$，对固定 $r$ 两边用 [乘法大筛](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/) 和 Cauchy，绝对贡献至多
$$
 \frac{L^{C_3+O(1)}}{\phi(r)Q_0}
     \big((A_1+Q_0^2)A_1 (A_2+Q_0^2)A_2\big)^{1/2}
   \ll \frac{L^{C_3+O(1)}A_1 A_2}{\phi(r)Q_0}.
$$
这里 $\phi(qr)\ge\phi(q)\phi(r)$，可在大筛前丢掉 $q$ 的剩余限制。$\sum_{r\le V^{H^2}}1/\phi(r)\ll L^{O(1)}$。取 $C_2$ 够大即可。各矩形 $A_1A_2\ll N/(g c k^2)$，所以总和仍有任意指定节省。


## 5　普通变量 $c$ 长时保留精确局部平均

先给一个局部计算，同样证明 (T3)。固定 $G=gab$，$N/G\gg N^{\delta/2}$。令 $\gamma=\mu*f$，故 $f=1*\gamma$，其中 $\gamma(p^j)=(f(p)-1)f(p)^{j-1}$。同 §3 在 $1-1/\log V$ 的绝对级数至多固定对数幂，可把 $k$ 截在 $V^{H^2}$。对 $Q$ 的截断已在 §3 统一处理。对 $\gamma$ 的截断可先在所有 $x$ 的总和内做，因 $k\mid c$ 必有 $k\mid x$，同一套一阶尾和固定矩估计适用。

当 $(d,G)=1$，在 $k\mid c,\ Gc\equiv N\bmod d$ 中恰须 $(k,d)=1$，密度为 $1/(kd)$。若 $(d,G)>1$ 则无解。对两核的乘积在 $c$ 上部分求和，变差 $O(1)$，只有一个内窗。每组 $d,k$ 地板误差 $O(1)$，权和至多 $N^{o(1)}$。而
$\sum_{G\ll N^{1-\delta/2}}\tau_3(G)\ll N^{1-\delta/2+o(1)}$，故总地板误差可忽略。局部平均可把两截断延长，绝对调和尾给任意对数节省。所得密度因子恰为
$$
 M(G)=\sum_{\substack{(d,NG)=1\\(k,d)=1}}\frac{\rho(d)\gamma(k)}{dk}
      =M(1)\prod_{p\mid G} R(p),                                   \tag{T6}
$$
写 $c_p=1+\sum_{j\ge1}\gamma(p^j)/p^j$，
$q_p=1_{p\nmid N}\sum_{j\ge1}\rho(p^j)/p^j$，则
$M(1)=\prod_p(c_p+q_p)$，$R(p)=c_p/(c_p+q_p)$。因 $N$ 偶，$q_2=0$，各 $c_p+q_p$ 正且 $R(p)=1+O(1/p)$。把 $R$ 延拓成强乘法权，即 $R(p^j)=R(p)$。第一种 $Q$ 有 $q_p=-1/p$ 在 $p\le V,p\nmid N$，第二种只在 $\mathcal P$ 上有 $q_p=(1/t-1)/p+O(1/p^2)$。两种在 $\mathcal P$ 上均有 $c_p=1+(t-1)/p+O(1/p^2)$。余下 $c_p\le1$。所以
$$
                        M(1)\ll H^C L^{\xi-u}.                    \tag{T7}
$$
这里 $\sum_{p\mid N}1/p\ll1+\log H$，来自分开 $p\le L^2$ 及余下至多 $O(L)$ 枚。

若把 $f$ 换成 $J/w$，仅在本段取第一种 $Q$ 和 $G=1$，同样的截断与局部平均给 (T3)。此时 $\gamma(p^j)$ 在 $\mathcal P$ 上是 $(1-t)t^{-j}$，各固定高矩仍有界到对数幂；$c_p$ 的主系数从 $t-1$ 换为 $1/t-1$。

## 6　短 Möbius 块只有可求和的平方代价

写 $F_0(n)=f(n)R(n)$。对任一 $M\le N^4$，设
$$
       b_M(n)=\mu(n)F_0(n)1_{(n,M)=1}.
$$
若 $i=0,1,\ldots$，任意子区间 $J_i\subset[e^i,e^{i+1})$ 都有
$$
              \left|\sum_{n\in J_i}\frac{b_M(n)}n\right|
                     \ll H^C (1+i)^{-t}.                          \tag{T8}
$$
证明如下。写 $b_M=\mu*\lambda_M$，
$\lambda_M(p^j)=1-F_0(p)1_{p\nmid M}$。在 $\mathcal P$ 通常有绝对值 $1-t+O(1/p)$，在其余普通素数为 $O(1/p)$。例外只来自 $p\le z$ 或 $p\mid MN$，故
$$
 \sum_{n\le e^{i+1}}\frac{|\lambda_M(n)|}n
       \ll H^C(1+i)^{1-t}.
$$
在单个对数桶上再乘 $\log n$。按 $p^j\Vert n$ 展开 $\log n=\sum j\log p$，余下的整数记 $m$。固定 $m$ 的内和满足
$$
 \sum_{e^i/m\le p^j<e^{i+1}/m}
           \frac{|\lambda_M(p^j)|j\log p}{p^j}\ll1,
$$
因为 $j=1$ 用 Chebyshev，$j\ge2$ 的无限和收敛。除以 $i$ 给单桶绝对和 $O(H^C(1+i)^{-t})$，$i=0$ 直接取常数。卷入 $\mu$ 时，用素数定理给任意子区间 $J_j$ 上的 $\sum_{n\in J_j}\mu(n)/n\ll_A (1+j)^{-A}$，按 $\lambda_M$ 的整数先分桶，再求尾，得到 (T8)。

另需一个正的均值。对 $T\ge N^{\delta/3}$，
$$
               \sum_{T\le g<eT}\frac{F_0(g)}g
                        \ll H^C L^{-u}.                           \tag{T9}
$$
同样的 $\log g$ 分解给单桶上界为
$O((\log T)^{-1}\prod_{p\le eT}(1+F_0(p)/p+O(1/p^2)))$。因 $T>Z$ 且 $\mathcal P$ 上的主项是 $t$，(T9) 成立。

## 7　先积分，再按三个对数坐标求和

在 $a,b\le N^{\delta/4}$ 中，§5 已将 $c$ 求和换成 $x=Gc$ 的积分，$dc=dx/G$。原来 $(a,b)=(g,ab)=1$，故 $R(gab)=R(g)R(a)R(b)$，先原样分离，再展开 $(a,b)=1$。余下被积式除去 $M(1)$ 为
$$
 \sum_g \frac{\mu^2(g) F_0(g)}g
 \sum_{\substack{k\le N^{\delta/4}\\(k,g)=1}}
     \frac{\mu(k)\mu^2(k) F_0(k)^2}{k^2}
 \sum_{a',b'\le N^{\delta/4}/k}
    \frac{b_{kg}(a')b_{kg}(b')}{a'b'}
             F(x,gka')\overline{F(x,gkb')}.                        \tag{T10}
$$
这里 $a=k a',b=k b'$。原来 $c$ 的长下界来自核支撑与 $a,b$ 的上界，引入积分后无须另设耦合边界。$x$ 固定，各核只看各自一条变量。对 $a',b'$ 分别在第 $i,j$ 个对数桶内部分求和，(T8) 给上界
$H^C(1+i)^{-t}(1+j)^{-t}$。对于固定 $k,i,j$，要让两核非零，必须 $|i-j|\le10h+2$，且 $\log g$ 落在一条长 $O(h)$ 的区间，$g\ge N^{\delta/3}$。所以 (T9) 的总代价为 $H^C h L^{-u}$。因 $2t>1$，
$$
       \sum_{|i-j|\le10h+2}(1+i)^{-t}(1+j)^{-t}\ll h
$$
由逐位移 Cauchy 得出。$\sum_k F_0(k)^2/k^2\ll1$。合并 (T7)、(T10) 和积分长 $O(N)$ 即为 (T2)。在 (T10) 之前把短块逐个取绝对值会丢掉 (T8) 的抵消。

## 8　比较与复用

这条路线没有把短除数均值继续推到一般超半模数。前端 CRT 和 BV 仍在原来可用的范围。只把**有 Möbius 符号、总变差可控、窗口很窄**的代数余量转到同侧平方。若准许 $F$ 任取每个 $d$ 的符号，(T8) 后的部分求和失效。$t$ 的连续优化在 $t=1/\sqrt2$ 附近。在 $V=\exp(L^{1-\eta}), Z=\exp(L^{1-2\eta})$、$\eta>0$ 任意小的版本，真素数一侧的 $h L^{-.072}$ 可换成 $h L^{-(3-2\sqrt2)/2+O(\eta)}$。两侧各多乘 $h$ 时可以统一取 $\log$ 宽 $L^\epsilon$，任意固定 $\epsilon<(3-2\sqrt2)/4$。

[X18 的中央切片](../../x/kg/research-middle.md) 先剥最小与最大素因子，在平方自由数与另一端素数的条件下处理平滑余项，可达到更宽的切片。本篇加入两端同时窄及非平方自由情形，未由 (T1) 直接推出 X18 的固定比例宽。相关题面包括 [Koukoulopoulos](https://arxiv.org/pdf/0905.0163#page=1) 的移位素数除数区间、[Granville–Koukoulopoulos–Maynard](https://arxiv.org/pdf/1606.06781#page=1) 的截断筛权高矩。它们的标题和摘要所列目标与此处的双有号真配对不同。阅读记录另列。

## 9　操作顺序

§4 的 $|\rho(d)|>L^{C_3}$ 截断统一放在模 $d$ 的特征正交展开之前，按整个同余的正计数 $O(A_1(A_2/d+1))$ 和 (T4) 截除。然后才分解 $d=q r$ 及大小导子。若仅对高导子分量套用这个正计数，低导子相消项未必保留。
