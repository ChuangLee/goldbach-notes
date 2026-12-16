# X54 · 从单个大模数的逐行地址到多层路径

[推过 · 待独立复核] 沿 QUERY 的候选窗，固定 $1/2<u<1$，$U=X^u$，$L=\log X$。全部 $d\le U$ 免费给计数。每次选 $d>U$，给出子表里全部 $d\mid x$ 的地址。问一个任意区间内的该类计数是它的弱化。$G$ 为子表里素数行的数量。本文取每支一个不同的真素数行，半素数行及更多因子行共同消去免费计数。

## 1　读数

对除 $o(X)$ 个中心外的所有偶数 $1.5X\le N\le1.65X$，下列数量的独立支同时存在，各高模逐行地址至多碰到一支：
$$
 T\gg_u
 \begin{cases}
 U\varphi(N)/N,&3\mid N,\\
 U L^{-1/2}\displaystyle\prod_{\substack{p\mid N\\p\equiv1\bmod3}}(1-1/p),&3\nmid N.
 \end{cases}                                                        \tag{1}
$$
因此对精确值、任意模数、存在性和零对一承诺都得到同一下界，含固定双边错误率小于 $1/2$ 的随机自适应模型。QUERY (6) 去掉与 $N$ 不互素的大模数给 $G\bmod2$ 的上界 $O_u(U\varphi(N)/N)$，因此 $3\mid N$ 时两种接口上模 2 和零对一的最坏价格均同阶。删模时只需验证候选行与 $N$ 互素。若 $N-x$ 同时整除 $x$，由于两者都在 $(X/2,X]$，只能 $x=N/2$。该例外是一条已知地址，可单问一行，按回答从其它计数中扣除。对 QUERY (6) 的小 $r\le U/\sqrt{X/2}$，数 $d\ll U/r^2$ 与 $N$ 互素者至多 $O(U\varphi(N)/(r^2N)+\tau(N))$。其余费用 $O(\sqrt X\log X+(U/\sqrt X)\tau(N))$ 为低阶。

另一个逐行上界适用于每个固定模 $m\ge3$。将 $m^{\omega(n)}=h_m*\tau_m(n)$ 展开为整除卷积，其中 $\tau_m$ 是有序 $m$ 因子分解数，$h_m$ 的局部多项式为 $(1+(m-1)z)(1-z)^{m-1}$。$h_m$ 支撑在平方满数上。对每个 $r$ 取 $a=X/2,\ y_r=\min(a/U,(a/r)^{1/m})$。$x/r$ 的每种分解至少一份大于 $y_r$。按哪些份大于 $y_r$ 用包含排除，指定其中一份残量 $x/(rd)$，其余份的条件仅由 $d$ 确定。若 $rd\le U$，$x>rd y_r$ 自动，否则每个 $r,d$ 有价一窗。问数
$$
 \ll\sum_{r\ {\rm squarefull},r\le X}\left(U/r+X^{1-1/m}/r^{1-1/m}\right)
 \ll_m U+X^{1-1/m}.
$$
用平方满数可写成 $b^2c^3$ 即得收敛。整数先求和再除 $m$，模 $m$ 检出单素因子幂，再逐行减去高次幂。这里用整数计数回答。

## 2　矩形上的任意子集

以下预备结论把质数条件放回真实整数乘法。取
$$
 0<\delta<\min(.01,(2u-1)/8,(1-u)/8),\qquad t\le X^\delta .
$$
可去掉一批 $t$，总倒数和 $O(L^{-20})$，还可去掉 $o(X)$ 个中心，并对每个余下的中心再去掉一批总倒数和 $O(L^{-20})$ 的 $t$。对剩下的 $(N,t)$ 要求 $(t,N)=1$。

取两段固定比例的素数，尺度 $D,V\ge X^\eta$，$DV\asymp X/t$，下文取固定 $\eta>0$ 远小于 $1-u$。要求全矩形 $N-tvw\in(X/2,X)$。若 $3\mid N$，两段都取所有素数。若 $3\nmid N$，本构造只用 $t\equiv1\pmod3$，一段取素数 $1\bmod3$，另一段取 $-N\bmod3$。段内点数记 $n_1,n_2$。令
$$
 C_t=\frac t{\varphi(t)}
       \prod_{\ell\nmid t}\left(1+\frac{c_\ell(N)}{(\ell-1)^2}\right),
 \qquad C'_t=(1+1_{3\nmid N})C_t .
$$
$C_t$ 有绝对正下界。任取两段的点子集 $A,B$，所占比例 $\alpha,\beta$，则
$$
 \left|\frac{\sum_{v\in A,w\in B}\Lambda_0(N-tvw)}{C'_t n_1 n_2}-\alpha\beta\right|
 \le (.34)\sqrt{\alpha(1-\alpha)\beta(1-\beta)}+O(L^{-20}),           \tag{2}
$$
其中 $\Lambda_0(p)=\log p$，其余为零。误差对全部子集同时成立。还得到 $\gg X/(t L^2)$ 个素数 $R\in(.75X/t,.90X/t)$，使 $N-tR$ 为素数。以下按顺序推导。

### 2.1　放大参数上素数和的 Fourier 余项

固定一个足够大的常数 $A_0$，后文可任意放大。取 $P=4A_0+100$，$W=L^P$，$Q=W^{10}$，$M=X/t$。令 $a$ 是模 $t$ 的一个单位代表，$0\le a<t$。在 $tm+a\in(X/2,X]$ 上设
$$
 K_t(tm+a)=\frac t{\varphi(t)}
       \sum_{\substack{q\le W\\(q,t)=1}}\frac{\mu(q)c_q(tm+a)}{\varphi(q)},
 \qquad f(m)=\Lambda_0(tm+a)-K_t(tm+a).
$$
区间外置 $f=0$。除总调和权 $O(L^{-80})$ 的 $t$ 外，同时对所有这样的 $a$，
$$
 \|\widehat f\|_\infty\ll M L^{-A_0},\qquad \sum_m|f(m)|^4\ll M L^{30}. \tag{3}
$$

先看 $\|t\theta-b/r\|>Q/M\cdot t$ 对所有 $r\le Q$ 的情形。对 $\theta$ 与 $t\theta$ 用 Dirichlet，分母上界分别为 $\lceil M/Q\rceil$ 与 $\lceil M/(tQ)\rceil$。两分母都大于 $Q$，否则落入排除的弧。用 Vaughan 恒等式，两个分段参数均取 $X^{1/4}$，先用 $\Lambda$，去掉高次幂花 $O(\sqrt X L^2)$。I 类中外因子 $d\le\sqrt X$，内因子在模 $t$ 的一个类上，因 $(d,t)=1$。去掉对数权后的内和至多
$$
 \ll\min(M/d,\|d\theta\|^{-1}).
$$
外系数至多 $O(L)$，因为 $\sum_{k\mid d}\Lambda(k)=\log d$。设 $\theta$ 的近似分母为 $q$，按 $q/2$ 长分块，首块 $d<q/2$ 还与 0 分离，求和 $\ll (M/q+\sqrt X+q)L^{O(1)}$。

II 类写成 $ij\asymp X,\ i\asymp D_0,j\asymp V_0$，两者 $\gg X^{1/4}$，$ij\equiv a\bmod t$。外系数均方和 $\ll D_0 L^3$，内系数 $\ll L$。对 $i$ 用 Cauchy 再展开，$j'=j+th$，$i$ 在一个模 $t$ 的类的区间中。故平方和界为
$$
 \ll X L^5\left\{D_0/t+\sum_{1\le h\ll V_0/t}
                 \min(D_0/t,\|ht\theta\|^{-1})\right\}
 \ll M^2 L^6/Q.
$$
最后使用 $t\theta$ 的逼近分母 $Q<q\le\lceil M/(tQ)\rceil$，同样分块。二倍段数只损对数。$K_t$ 的频率分母 $\le W$，当前弧外每项几何和 $\ll M/Q$，系数绝对和 $\ll L W$。

其余情形有 $\theta=b'/q+\beta$ 既约，$q\mid tr$，$r\le Q$，$|\beta|\le Q/M$。用 [Baier–Zhao 定理 4 式 (2.8)](https://arxiv.org/pdf/math/0602116#page=2) 的平方模 Bombieri–Vinogradov。取 $R=tr$，$R\le X^{.02}$ 对充分大的 $X$ 成立。对任意固定 $B_0$，可同时对 $r\le Q$、$z\in[X/2,X]$ 及所有单位类 $b\bmod R^2$ 得
$$
 |\psi(z;R^2,b)-z/\varphi(R^2)|\ll X/(R^2 L^{B_0})
$$
除开总倒数和 $O(L^{-80})$ 的 $t$。确实，先取间距 $X/L^{B_0+5}$ 的固定网格。定理 4 给每个网格点坏 $R$ 的倒数和任意对数幂省；固定 $r$ 时换为 $1/t$ 多乘 $r$，再对 $r$ 取并。网格间用等差数列长度乘 $L$。$tq\mid R^2$，故按 $m\bmod q$ 展开，分部求和后得到均匀单位类主项。提升到 $R^2$ 时多出的素因子所致非单位类只可能贡献该素数的幂，总误差可并入 $O(\sqrt X L^2)$。$B_0$ 可比 $P$ 任意大。

在 $\theta=b'/q+\beta$，主乘子为
$$
 \frac t{\varphi(t)}
 \begin{cases}
 \mu(q)e(-a\bar t b'/q)/\varphi(q), &(q,t)=1,\\
 0,&(q,t)>1,
 \end{cases}
$$
乘以区间上 $e(m\beta)$ 的积分。若 $q>W$，主乘子 $\ll L/\varphi(q)$ 已足够小。否则恰为 $K_t$ 相同频率的项，格点和与积分差 $O(1+Q)$。其它分母 $\le W$ 的频率与此点相距至少 $1/(qW)$，总贡献 $O(LW^2q)$。这给出第一界。

第二界可用 $|K_t(n)|\ll L^3\sum_{d\mid n,d\le W}1$。四次展开，$d_1,\ldots,d_4$ 的最小公倍数 $D'$ 至多 $W^4$，若有解则与 $t$ 互素。总和至多
$$
 \ll M\prod_{\ell\le W}\left(1+\sum_{e\ge1}
 \frac{(e+1)^4-e^4}{\ell^e}\right)+W^4
 \ll M(\log W)^{15}+W^4.
$$
上式所估为截断除数数目的四次和，乘回 $L^{12}$ 即可。

### 2.2　四次迹降为单一差值

令 $n=(N-a)/t$。对整数矩形 $v\asymp D,w\asymp V$，$DV\asymp M$，先不筛顶点，矩阵 $F_n(v,w)=f(n-vw)$。对任意固定 $B_1$，只要 (3) 的 $A_0$ 足够大，
$$
 \sum_n {\rm tr}\big((F_n F_n^*)^2\big)\ll M^3 L^{-B_1}.           \tag{4}
$$
令 $k=v'-v,\ g_h(z)=f(z)\overline{f(z-h)}$。式 (4) 左侧按 $n$ 的 Parseval 等于
$$
 \int_0^1\sum_k\sum_v\left|\sum_w
      \widehat g_{kw}(\theta)e(vw\theta)\right|^2d\theta ,
$$
其中 $v,v+k$ 都在原段。此次 $\widehat g_{kw}$ 与 $v$ 无关。

取 $Q_1=L^{B_1+50}$。在分母 $Q_1<q\le\lceil M/Q_1\rceil$ 的 Dirichlet 逼近点，按差值和 $2|bc|\le|b|^2+|c|^2$ 控制内矩形的平方和，至多
$$
 O\big(D+(V/q+1)(D+qL)\big)\sum_w|\widehat g_{kw}(\theta)|^2
 \ll M L/Q_1\sum_w|\widehat g_{kw}(\theta)|^2 .
$$
而 $\sum_{k,w}\int|\widehat g_{kw}|^2\ll M^2 L^{30}$。余下弧总长 $O(Q_1^3/M)$，直接对 $w$ 用 Cauchy，付 $O(M)$ 后需估
$$
 \sum_{k,w}|\widehat g_{kw}(\theta)|^2\le
 O(V M^2 L^{30}) + O\left(\sum_{1\le |h|\ll M}\tau(|h|)|\widehat g_h(\theta)|^2\right).
$$
第一项是 $k=0$。第二项用
$$
 \sum_h|\widehat g_h(\theta)|^2\le\|\widehat f\|_\infty^2\|f\|_2^2,\qquad
 \max_h|\widehat g_h(\theta)|\le\|f\|_2^2.
$$
前者是对差值 $h$ 再取一次 Fourier 变换。与 $\sum_{h\ll M}\tau(h)^2\ll ML^3$ 配合，得第二项 $\ll M^3 L^{-A_0+25}$，足以支付弧长和 $O(M)$。这证明 (4)。

取 $B_1$ 足够大，对 $n$ 用 Markov，并把 $a$ 的剩余类合回来，除 $O(X/L^{100})$ 个 $N$ 外，算子范数可取 $\ll M^{1/2} L^{-30}$。取并覆盖全部二倍矩形，目标矩形可按 $O(1)$ 个二倍矩形截取，算子范数不增。再按 $t$ 的调和权对中心用一次 Markov 即得 §2 的统一例外。用 $M$ 尺度上的单变量卷积同理，单列 $R$ 的素数指示作另一因子，(3) 的 Fourier 上界和 Parseval 给 $O(X/L^{100})$ 的坏中心，局部主项由下节的常数项及素数的 SW 给出。

### 2.3　只留下模 3 的一个等号情形

矩形内的局部核为 $K_t(N-tvw)$。因顶点是大素数，全部模 $q\le W$ 都是单位。对 $\ell\nmid t$，$-\frac{c_\ell(N-tvw)}{\ell-1}$ 在单位群上的常数项是 $m_\ell=c_\ell(N)/(\ell-1)^2$。若 $\ell\mid N$，没有非常数项。否则每个非主乘法特征的系数是 $-\ell/(\ell-1)^2$ 乘模为 1 的相因子，取特征作用在 $tvw/N$ 上。

展开平方自由分母。对每个平方自由 $r\le W,(r,Nt)=1$ 和其每个本原特征，系数为
$$
 \frac t{\varphi(t)}\frac{\mu(r)r}{\varphi(r)^2}
 \sum_{\substack{s\le W/r\\(s,tr)=1}}\frac{\mu^2(s)c_s(N)}{\varphi(s)^2}
$$
乘以该特征在 $tvw/N$ 上的值。$r\le\sqrt W$ 时，可将和补齐，归一化除以 $C_t$ 后系数为 $\mu(r)\prod_{\ell\mid r}(\ell-2)^{-1}$ 加 $O(L^{-40})$。此处 $r$ 为奇数。补齐用 QUERY 的绝对尾均值和 Markov，只需删掉 $o(X)$ 个中心，不依赖 $t$。$r>\sqrt W$ 的单系数绝对值除以 $C_t$ 后 $\ll r^{-1+o(1)}$，因为绝对欧拉积和正常欧拉积的比有绝对上界。

$3\mid N$ 时所有非常数主系数的绝对值至多 $1/3$。若 $3\nmid N$，在所选的两类上 $\chi_3(tvw/N)=-1$，故 $r,3r$ 相同基向量的贡献相加，常数项翻倍，除以 $C'_t$ 后其它系数最大绝对值仍 $\le1/3+o(1)$。对 $r$ 或 $3r$ 超过 $\sqrt W$ 的项，两者的贡献都很小。不同本原特征在各段的素数上按归一化内积近似正交，误差可小于任意负对数幂，因 SW 只需模数 $\le3W^2$。按 Gram 矩阵的行和，Bessel 常数为 $1+O(L^{-50})$。因此对 $1_A-\alpha,1_B-\beta$ 用 Cauchy 得 (2)。在 $r$ 系数上用最大值，在 Gram 误差上才需对全部特征求和。剩余矩阵 $F_n$ 的算子范数给至多 $O(L^{-28})$ 的归一化误差。

## 3　同一对端点在所有除数层上连通

固定合适的 $N$，取 $s\le X^\delta$ 方自由且 $(s,N)=1$，每个 $t\mid s$ 都通过 §2，并要求 $\tau(s)\le L^4$。若 $3\nmid N$，还要求 $s$ 的素因子全部 $\equiv1\bmod3$。则
$$
 \sum_{s\ {\rm retained}}\frac1s\gg_\delta
 \begin{cases}
 L\varphi(N)/N,&3\mid N,\\
 L^{1/2}\prod_{p\mid N,\ p\equiv1\bmod3}(1-1/p),&3\nmid N .
 \end{cases}                                                       \tag{5}
$$
确实，先只用 $\le X^{\delta/5}$ 的允许素数展开 $\prod_p(1+1/p)$，两行分别用 Mertens 和模 3 的素数定理。按此权随机选 $s$，$\mathbb E\log s\le(\delta/5+o(1))L$，所以删掉 $s>X^\delta$ 仍有常数比例。$\tau(s)>L^4$ 的倒数总和 $\ll L^{-4}\sum_{s\le X^\delta}\tau(s)/s\ll L^{-2}$。有坏因子的倒数总和 $\ll L\sum_{t\ {\rm bad}}1/t\ll L^{-19}$。

对固定 $s$ 令 $Q_s=1.05 U/s$。公共端点 $q,q'$ 是以 $Q_s e^{.01},Q_s e^{-.01}$ 为中心、对数半径 $.003$ 的段内素数。若有模 3 条件，则首段取 $1\bmod3$，末段取 $-N\bmod3$。给每个 $t\mid s$，取
$$
 D_*=\log(Q_s^2 t/(.92X)),\qquad m=\lceil D_*/.18\rceil,\quad h=D_*/m.
$$
有 $m\asymp_u L,\ .16<h\le .18$。依次排出对数半径 $.003$ 的素数段，中心为
$$
 Q_s e^{.01-jh},\qquad Q_s e^{-.01-(m-j)h}\qquad(0\le j\le m).
$$
偶位与首段同类，奇位与末段同类。全段互不相交，首尾正是指定的公共端点段。内点均小于 $U/s\le U/t$，全体顶点大于 $X^\delta$。最小段尺度 $\gg X/U$。按相邻 $v,w$ 取行 $x=tvw$，奇边积中心 $.92X$，偶边积中心 $.92X e^{-h}$，均落在允许窗且满足 §2 的整矩形条件。要求 $N-x$ 素时连边。

每个 $s$ 依次构造 $\lfloor c U/(sL)\rfloor$ 支，$c>0$ 取足够小的固定常数。每支在各个 $t\mid s$ 上各构造一条路径。全局用过的 $vw$ 一律禁用，包括同支其它层。已用边数始终 $\ll U L^5$，单矩形中的归一化权损失至多
$$
 \ll \frac{U L^6}{n_1n_2}\ll\frac{U tL^8}X=o(L^{-100}).
$$
因此删边后 (2) 仍成立。由 (2) 取一侧为全段可知，首末段除 $O(L^{-20})$ 比例外，每个点到相邻段的度至少为相邻段点数乘 $c_1/L$，用到了 $\Lambda_0\le L$ 与 $C'_t\gg1$。对全部 $t\mid s$ 取并，每个公共端点段都还剩 $1-O(L^{-16})$ 比例。故可选一对 $q,q'$，要求不与此 $s$ 已经用过的端点相同。为免刚选的另一层路径碰掉该点的全部边，注意单支至多删 $O(L^5)$ 条边，邻段度有固定正幂下界。

从 $q$ 出发一步，至少到达下一段 $c_1/(2L)$ 比例的点。从一个比例 $\alpha$ 的可达集出发，若下一段仍不可达的比例为 $\beta$，则
$$
 \alpha\beta\le .34\sqrt{\alpha(1-\alpha)\beta(1-\beta)}+O(L^{-20}).
$$
若 $c_1/(2L)\le\alpha\le1/4$，可达比例必超过 $2\alpha$，否则左边至少 $\alpha/2$，右边至多 $.34\sqrt2\,\alpha+o(\alpha)$。若 $\alpha\ge1/4$，可达比例必超过 $1/2$。因而 $O(\log L)$ 步后一直可达逾半。右端反向同理。两边在中间同段相交，得到所需奇长路径。每个 $t$ 再由 §2 取不同的 $R_t>U$ 素数，使 $tR_t$ 为真行。全局不复用 $R_t$，供应 $\gg X/(tL^2)\gg U L^5$。

## 4　实体地址与符号

对每支所用 $s$ 和公共端点 $q,q'$，所有 $t\mid s$ 的奇边赋号 $\mu(s/t)$，偶边赋反号，再给 $tR_t$ 赋 $-\mu(s/t)$。最后整支乘 $-\mu(s)$，此时 $R_1$ 恰为唯一的真表示且取正号。

* 裸 $r\mid t$ 在该层一行单位项和整条路径间消净。内点 $v$ 上的 $rv$ 在相邻边消净。每个 $vw\gg X/X^\delta>U$，故没有其余可见内部坐标。
* 每个 $r\mid s,\ r<s$ 的端点 $rq,rq'$ 全可见，因为 $r\le s/2$，其符号和均为 $\sum_{r\mid t\mid s}\mu(s/t)=0$。$sq,sq'$ 则大于 $U$。
* 所有高于 $U$ 的标签只有三类：$sq,sq'$，各 $rR_t$，各 $rvw$。第一类的唯一大素因子小于 $2U$，第二类的唯一大素因子大于 $2U$，第三类有两个大素因子。这里大素因子指大于 $X^\delta$。同类间由端点在同一 $s$ 内不重复、$R_t$ 全局不重复、$vw$ 全局不重复分别保证不交。原始行本身也是高模，故行也互不相交。

由 (5) 相加即得 (1)。不同支可在低模坐标上重叠，真实行从未共享。若令 $F$ 为这些支的负号行，逐支切换即可。$F$ 也可加入所有支之外的合数行。

## 5　来源和下一次区分

* [Baier–Zhao, Bombieri-Vinogradov Type Theorem for Sparse Sets of Moduli](https://arxiv.org/pdf/math/0602116#page=2)，第 2 页式 (2.8) 的 $q$ 权、$\max_a$、分母 $q^2$ 和 $q\le x^{2/9-\varepsilon}$。相邻式 (2.6)、(2.7) 仅比对。这里按有限网格把固定 $x$ 扩为所需区间。
* [Jordan Bell 的 Vaughan 分解](https://jordanbell.info/LaTeX/mathematics/vinogradov-estimate/) §2 四项恒等式及 §3 起始估计。§2.1 的带进位算术级数与双线性估计在上文给出。SW 来源同 QUERY。
* 下一次先在 $3\nmid N$ 上试用含 $2\bmod3$ 因子的 $s$。当 $t\equiv-1\bmod3$ 时，奇长路径要求 $q q'\equiv-N/t\bmod3$，与 $t=1$ 冲突。在同一矩形上增加点数不会消除此冲突。可改端点为带符号的多点组，或反向寻找相应的上界。

## 6　有限真表和去条件反例

[数值] 运行 python3 -B row_check.py，复核 python3 -B row_check.py --verify。程序与 check.py 同目录，row_cuts.json 藏各层的真实顶点串、单位行、共同端点和核验读数。有限试验用 QUERY 的宽图版本选择每层路径，每个参数最多取 12 支。$X=10^8$，$U=580000$。核验直接生成每行的所有正因子，检查全部低模、全部高标签和真正的素数标记。

| N | s | 各层 | 独立支 | 改动行数 |
|---|---:|---|---:|---:|
| 150000006 | 35 | 1,5,7,35 | 12 | 978 |
| 150000002 | 35 | 1,5,7,35 | 0 | 0 |
| 150000016 | 7 | 1,7 | 12 | 890 |
| 150000002 | 7 | 1,7 | 12 | 912 |

第二例的图中四层分别有 9117、6699、4756、2370 条真实边。所有顶点素数均大于 35，所有补数素数也大于 3。共同端点若存在，沿每条奇长路径将相邻乘积的模 3 式相消，$q q'$ 依次必须等于 $1,2,1,2$，同时成立不可能。换成 $s=7$ 后同一 $N$ 的要求成为 $1,1$。
