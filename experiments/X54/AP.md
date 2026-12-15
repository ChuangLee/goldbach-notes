# 真素数单位行、三因子行与平方行在小模数上的同时分配

[推过 · 待独立复核] 接 [PARITY 第 2 节](PARITY.md)、[HEIGHT 第 5 节](HEIGHT.md)。记 $X/2<x\le X$，$N\in[3X/2,33X/20]$ 偶，$p=N-x$ 必须是 $(X/2,X]$ 中的素数。令 $I=(X/2,X],\ J_N=I\cap(N-I),\ L=\log X$，$\mathfrak S(N)$ 与 [SWAPS 第 2 节](SWAPS.md) 相同。以下 $M$ 表示剩余类的模数，位置区间写成 $K$。

## 1　可同时使用的结论

先固定 $A,B,C,H,J>0$，$0<\eta<1/10$，以及下文任意固定有限种形状。取
$$
 K\subset J_N,\qquad \Delta=|K|\ge X/L^B,\qquad
    W_d(K)=\frac{\mathfrak S(N)\Delta}{d L^2},\qquad 1\le M\le L^C .
$$
可将 $B$ 放大一单位以容纳任意固定比例因子。放大参数 $d$ 为 1，或满足
$$
       X^\eta\le d\le X^{1-\eta},\qquad P^-(d)>X^\eta.
$$
取 $x=dy$，$y\equiv a\bmod M$。对这样的 $d$，$(d,M)=1$ 自动成立。称 $a$ 可用，若
$$
                       (a(N-da),M)=1.
$$
每个模数有恰好
$$
 \mathcal A_M(N)=M\prod_{\ell\mid M}
 \left(1-\frac{1+1_{\ell\nmid N}}{\ell}\right)>0                       \tag{1}
$$
个可用类，乘积只按素数取。特别地，若 $M=2^m,\ m\ge1$，则所有奇类均可用，$\mathcal A_M(N)=M/2$。

给定 $d,M,a,K$，令 $R$ 为 $y$ 的计数，要求 $dy\in K,\ y\equiv a\bmod M,\ N-dy$ 素，$y$ 具有下列任一形状。
- $y$ 为素数，记 $w(t)=1/\log t$。
- $y$ 为固定个数 $r\ge2$ 的素数乘积。前 $r-1$ 个素因子各自的指数 $\log p_i/L$ 落在给定的互不相交的固定小区间 $I_i$。最后一个由乘积窗确定，要求所有允许实点上它的指数均与前面各段保持固定正距离。所有指数均有固定正常数下界。记
$$
 w(t)=\int_{\prod_{i<r}I_i}
 \frac{d\beta_1\cdots d\beta_{r-1}}
 {\beta_1\cdots\beta_{r-1}\log(t/X^{\beta_1+\cdots+\beta_{r-1}})} .
$$
各区间长度为固定正数。三素因子的例子为 $d=1$ 且前两枚指数在 $.30,.33$ 的小邻域，末枚接近 $.37$。第 7 节禁带所需的有限多个不同中心也可同时用。

除 $O(X/L^H)$ 个中心 $N$ 外，以下结论**同时**对所有 $K,M,a$ 和上述固定形状成立。
$$
 R=\frac{\mathfrak S(N)}{\mathcal A_M(N)}
      \int_{K/d}\frac{w(t)}{\log(N-dt)}\,dt
       + O\left(\frac{X}{d L^J}\right) \qquad (a\text{ 可用}).          \tag{2}
$$
不可用类的实际计数为零，因为 $y$ 各素因子及 $p$ 均超过 $M$。对放大参数的量词为

1. $d=1$ 无额外例外。
2. 对每个二倍段 $[D,2D]$，至多另有 $O(D/L^A)$ 个 $d$ 例外，例外集在该中心上可对所有 $K,M,a$ 及形状统一。各二倍段可由标准二进制段覆盖。若要各段坏数的总调和权 $\ll L^{-A}$，把段内的 $A$ 放大 2 即可。
3. 另有独立的平方版本。若 $d=u^2$，$u$ 为素数，$u>X^\eta$ 且 $u^2\le X^{1-\eta}$，每个 $[P,2P]$ 段至多有 $O(P/L^A)$ 个 $u$ 例外。该例外界不能直接从第 2 条取子集，证明见第 4 节。

$J$ 可任取，特别选 $J>B+C+3$ 后，(2) 给出
$$
                R\gg \frac{W_d(K)}{\mathcal A_M(N)}
                         \ \ge\ \frac{W_d(K)}{M}.                      \tag{3}
$$
这里 $\gg$ 的常数可依形状，所有误差常数可依先固定的参数。任意多组预定箱、微箱，以及依原始读数移动边界后形成的箱，只需长度均在以上范围内。某些粗 $d$ 仍可能是例外，不能据此要求每个 $d$ 无条件有供应。

若指定的是 $x\bmod M$ 为 $c$，可取 $a=c d^{-1}\bmod M$，只需 $(c(N-c),M)=1$。若指定的是首端 $p\bmod M$ 为 $b$，则 $c=N-b$。允许在看过 $N,d$ 后选择模数与可用类。

## 2　大弧局部因子

取 $Q=L^P$，此处 $P$ 为可任意放大的固定指数。以 $e(v)=\exp(2\pi i v)$ 记加法特征。对分母 $q\le Q$ 的既约点 $h/q$ 取半宽 $Q/X$。令
$$
 S(\theta)=\sum_{p\in I,\ p\text{ 素}}e(p\theta),\qquad
 T(\theta)=\sum_{\substack{y\in K/d,\ y\equiv a\bmod M\\y\text{ 满足形状}}}e(y\theta).
$$
$R$ 为 $S(\theta)T(d\theta)$ 的第 $N$ 个 Fourier 系数。以下大弧计算可对每个 $d,K$ 直接做。第 5 节在使用小弧均方前会将 $K/d$ 换成与 $d$ 无关的固定区间。

对 $\theta=h/q+\xi$，由 [Siegel–Walfisz，Harper 第 11 页 §7](https://warwick.ac.uk/fac/sci/maths/people/staff/harper/elementarymethodsnotes2.pdf#page=11)，两边的连续积分为
$$
 I_0(\xi)=\int_I e(v\xi)\frac{dv}{\log v},\qquad
 J_d(\xi)=\int_{K/d}e(dt\xi)w(t)\,dt .
$$
$S$ 的乘子为 $\mu(q)/\varphi(q)$。令 $R_0=[q,M]$ 为最小公倍数。$T(d\theta)$ 的乘子为
$$
 F_q(h)=\frac{1}{\varphi(R_0)}
 \sum_{\substack{b\bmod R_0\\(b,R_0)=1,\ b\equiv a\bmod M}}e(dhb/q).
$$
因为 $R_0\le L^{P+C}$，逐素数变量用逐类素数定理和分部求和，所有变量都有固定正幂下界，乘积在单位群均匀。固定其他变量后最后变量的容许集是区间，积分换元 $t=\prod v_i$、$\beta_i=\log v_i/L$ 给出 $w(t)$。逐层替换的误差可为 $O_{C'}((X/d)L^{-C'})$，其中 $C'$ 任大。各层对其他变量的倒数求和、对剩余类求和和弧上变差均只损固定对数幂。若 $q$ 不平方自由，$S$ 的主项已为零，故只需处理平方自由 $q$。

写 $q=r s$，$r\mid\operatorname{rad}(M)$，$(s,M)=1$。于是 $[q,M]=Ms$。记 $\bar s$ 为 $s$ 模 $r$ 逆元，分母 1 的特征理解为 1。由 CRT 及 $(dh,s)=1$，
$$
 F_q(h)=\frac{e(dh\bar s a/r)}{\varphi(M)}\frac{\mu(s)}{\varphi(s)} .
$$
乘上 $S$ 的乘子和 $e(-Nh/q)$ 后，对既约 $h\bmod q$ 求和得
$$
 \frac1{\varphi(M)}
 \frac{\mu(r)c_r(N-da)}{\varphi(r)}
 \frac{\mu^2(s)c_s(N)}{\varphi(s)^2}.                               \tag{4}
$$
可用性保证 $c_r(N-da)=\mu(r)$。这一步保留了 $q$ 与 $M$ 的全部公共素因子。将 $q$ 的和补齐，就得到
$$
 \begin{aligned}
 \mathfrak S_M(N)
 &=\frac1{\varphi(M)}
 \prod_{\ell\mid M}\left(1+\frac1{\ell-1}\right)
 \prod_{\ell\nmid M}\sigma_\ell(N)\\
 &=\frac{M}{\varphi(M)^2}\prod_{\ell\nmid M}\sigma_\ell(N)
   =\frac{\mathfrak S(N)}{\mathcal A_M(N)},                         \tag{5}
 \end{aligned}
$$
其中 $\sigma_\ell(N)=\ell/(\ell-1)$ 若 $\ell\mid N$，否则为 $1-1/(\ell-1)^2$。最后一步可逐素数幂代入，亦可检查对所有允许类求和恰好得到 $\mathfrak S(N)$。若将大弧中的 $q$ 直接限为与 $M$ 互素，会少掉 $M/\varphi(M)$。

**截断。** 令 $E_Z(N)=\sum_{s>Z}\mu^2(s)|c_s(N)|/\varphi(s)^2$。由 [HEIGHT 第 5 节](HEIGHT.md)，$X^{-1}\sum_{N\le2X}E_Z(N)\ll Z^{-1/2}$。因 $r\le M$，式 (4) 中 $rs>Q$ 的绝对尾至多
$$
 \frac1{\varphi(M)}\sum_{r\mid\operatorname{rad} M}\frac1{\varphi(r)} E_{Q/L^C}(N)
 =\frac{M}{\varphi(M)^2}E_{Q/L^C}(N).
$$
此界与 $a,d$ 无关，对全部 $M$ 同用一个尾项。$P$ 充分大时，除 $O(X/L^H)$ 个 $N$ 外它可小于任一给定负对数幂。连续积分各有上界 $O((X/L)/(1+X|\xi|))$、$O((X/(dL))/(1+X|\xi|))$，因为单个区间截断只引入两个端点，且 $w$ 的总变差为 $O(1/L)$。补齐实轴的误差为 $O(X/(dQL^2))$ 乘截断奇异级数。式 (5) 与 $\mathfrak S(N)\ll\log\log X$ 控制该乘子。Fourier 反演给出 (2) 的积分。首端限制 $I$ 在网格边界暂时要保留指示 $1_{N-dt\in I}$，最后因 $K\subset J_N$ 可去掉。

## 3　普通放大参数的小弧

给定一个 $D$ 段，$Y=X/D$。先令 $T$ 的 $y$ 区间为尺度 $Y$ 的固定区间，与 $d,N$ 均无关。固定 $M,a$ 和形状后，系数的绝对值有界。若在临时网格段上因最后一个素因子的区间发生轻微重叠，也可按有序分解计，重数至多 $r!$。实际使用的形状有固定间隔。

小弧上由 Dirichlet 取既约 $h/q$，$Q<q\le\lceil X/Q\rceil$，$|\theta-h/q|\le q^{-2}$。扩充 $d$ 到 $[D,2D]$ 的全部整数，按两个 $y$ 的差值展开。每个差的重数 $O(Y)$。按长度 $q/2$ 分块，块内特征自变量两两距离至少 $1/(2q)$，得
$$
 \begin{aligned}
    \sum_{d\asymp D}|T(d\theta)|^2
       &\ll Y\left(D+\sum_{1\le n\ll Y}\min(D,\|n\theta\|^{-1})\right)\\
       &\ll Y\left(D+(Y/q+1)(D+q\log q)\right)
          \ll DY^2 L^{1-P}.
 \end{aligned}
$$
最后一步用 $D,Y$ 都有固定正幂下界。把 $S$ 的均方 $\le X$ 乘进去，按 $N$ 用 Parseval，小弧系数的总平方和 $\ll XDY^2 L^{1-P}$。超过 $Y/L^{J+1}$ 的 $(N,d)$ 对数至多 $O(XD L^{2J+3-P})$。

$d=1$ 时改用 [Vaughan 素数指数和估计，Bell 定理 7](https://jordanbell.info/LaTeX/mathematics/vinogradov-estimate/)，扣去高次幂并分部求和，$\sup_{\rm minor}|S|\ll(XQ^{-1/2}+X^{4/5})L^{O(1)}$，与 $\int|T|^2\ll X$ 合用。于是同样可将小弧误差超过 $X/L^{J+1}$ 的中心压到任意固定负对数幂比例。这包括 $d=1$ 的三因子储备。

固定 $M,a$ 再求均方很重要。若所需 $a$ 随 $d$ 变化，先按第 5 节将所有固定类的例外取并，随后才按 $d$ 选类。

## 4　平方放大参数的小弧

用 $D_0$ 表示 $u$ 的尺度，$D_0^2Y=X$。为免混淆，第 1 节的平方段参数这里记成 $D_0$，大弧的对数幂指数仍为 $P$。按 $h=y-y'$ 展开，置 $F_h=\sum_{D_0\le v\le2D_0}e(hv^2\theta)$，其中 $v$ 遍历整数。由 Cauchy，
$$
 \sum_{v\asymp D_0}|T(v^2\theta)|^2
 \ll D_0Y+Y\left(Y\sum_{1\le h\ll Y}|F_h|^2\right)^{1/2}.
$$
双平方差 $v^2-v'^2=n\ne0$ 的重数 $\le\tau(|n|)$，故
$$
 \sum_{1\le h\ll Y}|F_h|^2
 \ll D_0Y+\sum_{n\ll D_0^2}\tau(n)\min(Y,\|n\theta\|^{-1}).
$$
第二项的平方由 Cauchy、$\sum_{n\ll D_0^2}\tau(n)^2\ll D_0^2 L^3$ 和第 3 节的分块估计控制，至多为
$$
       O\left(D_0^2 L^3Y(D_0^2/q+1)(Y+q\log q)\right).
$$
除以 $(D_0^2Y)^2$ 得 $O(L^3(1/q+L/Y+1/D_0^2+qL/X))=O(L^{4-P})$。因而
$$
                  \sum_{v\asymp D_0}|T(v^2\theta)|^2
                  \ll D_0Y^2 L^{1-P/4}.
$$
再乘首端均方并对 $N$ 用 Parseval，超过 $Y/L^{J+1}$ 的 $(N,u)$ 对数至多 $O(XD_0 L^{2J+3-P/4})$。展开差时只用到 $T$ 的系数绝对值有界，故加入 $y\equiv a\bmod M$ 完全适用。大弧上 $u^2$ 与 $qM$ 互素，已由第 2 节处理。

## 5　一次性覆盖全部窗口、模数与允许类

此处写清参数的先后。先取任意固定 $A,B,C,H,J$。取 $T_0>B+C+J+10$。对每个尺度 $Y$，将可能的 $K/d$ 两端各自移动到步长 $Y/L^{T_0}$ 的固定网格。每个尺度共 $O(L^{2T_0})$ 个区间。对每个实际 $N,d$，不论 $K$ 如何选，移动引起的计数误差至多 $O(Y/L^{T_0}+1)$，大弧主项积分误差同阶再乘 $O(\log\log X)$，均为 $o(Y/L^J)$。网格区间只需取略宽于 $[Y/8,2Y]$ 的固定倍长范围。前面大弧处理的是主积分保留 $1_{N-dt\in I}$ 的情形，移回后每个实际区间都在 $J_N/d$ 内。若移动前允许任意开闭端点，端点误差 $O(1)$ 同样可忽略。

$M\le L^C$ 的所有类一共 $O(L^{2C})$ 个。尺度数 $O(L)$，形状数固定。对每个尺度、固定网格区间、固定 $M,a$，按第 3、4 节对坏参数对的总数，取
$$
             P/4>A+H+2J+2T_0+2C+20
$$
并在必要时把 $P$ 再放大，以吸收 $d=1$ 的 Vaughan 界中固定的对数幂和第 2 节的尾项。按中心对每段坏数用 Markov，或先对同尺度的坏参数对取并后再用 Markov，可使除 $O(X/L^H)$ 个中心外，每尺度例外至多 $D/L^A$ 个普通参数，或 $D_0/L^A$ 个平方参数。$d=1$ 直接排除坏中心。所有固定形状、全部网格窗口和剩余类都已纳入同一个例外集。最后在大弧上用足够大的 Siegel–Walfisz 误差指数，以吸收已固定的对数幂。由此完成 (2) 的证明。

## 6　对真实回填的三个用途

**单位行。** 取 $U=X^{1/2+\nu}$，$1<d<X/(2U)$，并用第 1 节的粗度条件。若 $y$ 为素数，$dy\in K$ 自动给 $y>U$，所以这正是 [PARITY](PARITY.md) 的 $V_d$。对好 $d$ 的每个可用 $x\bmod M$ 或 $p\bmod M$，同时有 (3)。若只知道某坐标剩余 $\kappa V_d$ 条单位行，不能直接断言各剩余类也都还富余。可在分配前随机保留每行，独立保留概率取 $\kappa/2$。以趋于 1 的概率，总保留量小于 $\kappa V_d$，且每个可用类至少留住原量 $\kappa/4$。用有界独立和的指数尾与 (3)，对 $O(L^{2C})$ 类及所有好 $d$、所有位置箱求并，因每个类的期望有固定正幂下界。再用未保留的行完成不带剩余类要求的原先回填。此结论不适用于事先任意指定且不可更改的分配。

**三因子储备。** $d=1$ 且 $y$ 是预定三因子形状时，每类都有 $\gg W_1(K)/M$ 条。若继续要求 [PARITY 第 4、5 节](PARITY.md) 的每个因子坐标都可用，先用任意大的坏集指数，使被坏集有限层扩张删去的行总数 $O(W_1(K)/L^{C+2})$。这比最小类的供应还小。三因子形状事先避开边界与选定禁带时，其余行均有 $g=h=1$。第 6 节独立取整中选中和未选中两边的概率都与零隔开，故所有这些类的两边仍同时各有 $\gg W_1(K)/M$ 条。此后即使先花 $\sqrt X L$ 条修正首坐标，数量级也不变。

**指定类的 $u^2q$。** 取 $\gamma=.30$ 或 $.31$，$u\in[X^\gamma,2X^\gamma]$ 素数，$q$ 为素数。给定可用类 $c$，令
$$
                    u^2q\equiv c\bmod M,\qquad q\equiv c u^{-2}\bmod M.
$$
对除 $O(X^\gamma/L^A)$ 枚外的每一枚 $u$，(3) 给出 $\gg W_{u^2}(K)/M$ 枚 $q$，要求 $u^2q\in K$、$N-u^2q$ 为素数。这里的 $q$ 小于 $U$，它充当平方行的一个可见因子。若另需 $u,q$ 的单位行供应良好，可从第 1 节普通参数例外中删除坏 $u,q$。坏 $q$ 至多 $O(X^{1-2\gamma}/L^A)$，取 $A>B+C+5$ 便远少于可用数。坏 $u$ 同理。甚至可先逐类指定 $u\equiv b\bmod M$，$(b,M)=1$，由 Siegel–Walfisz 在任一长度 $\gg X^\gamma/L^{B'}$ 的微段中先给出 $\gg X^\gamma/(\varphi(M)L^{B'+1})$ 枚 $u$，再取 $A>B'+C+5$ 足够。此时 $q$ 的类由 $b$ 确定。若还有 $q$ 的位置要求，将相应乘积窗与 $K$ 取交，只要交长仍为 $X$ 除以固定对数幂，就可统一使用第 5 节。其他固定的 $\gamma$ 只需满足各尺度有固定正幂下界和具体列形所需的不等式。

## 7　前例与范围

[Juho Salmensuu，The Goldbach conjecture with summands in arithmetic progressions](https://arxiv.org/pdf/2106.00778#page=3) 第 3 页定理 1.4 前的 $\mathfrak S_r(h)$ 是式 (5) 不计 $M$ 的素因子时的 Euler 乘积。[第 7 页命题 3.3](https://arxiv.org/pdf/2106.00778#page=7)的大弧主项以模 $r$ 的商变量计长，换到整数实长时因子正是 $r/\varphi(r)^2$。该文还处理大模数的平均。本文只需对数幂模数，另把放大参数、平方放大参数、固定形状和全部微窗的例外统一。

式 (2) 使用的模数范围是每个固定 $C$ 的 $M\le(\log X)^C$。若 $M=2^m$，直接覆盖 $m\le C\log_2\log X$。若需要 $m$ 为常数乘 $\log X$，须另用逐层提升或其他原理，不能把本引理直接用到多项式大小的模数。第 1 节里的 $J$ 只控制计数误差，与可选模数的大小分开。

[数值] [ap_check.py](ap_check.py) 对 $18$ 个偶数、$1\le M\le100$ 直接枚举 (1) 并用有理数核对 (5)，记录丢掉共同素因子项的差异。$X=10^6,N=1648552$ 的原窗中，$d=37,M=15$ 时可用类 $2,8,14$ 分别有 36、29、21 条素数行。$d=1,M=24$ 的小三因子例用第一因子 $41,43,47,53$，第二因子 $59,61,67,71$，末因子大于 71。四个可用类各有 6、6、10、11 行。平方例 $u=41,M=8$ 在类 3 和 5 无行。迁移到 $X=1200000,N=1931126,u=43,M=16$ 仍有四个允许类无行。这些固定有限输入不保证避开例外。[复算原件](ap_check.json)可用 python3 -B ap_check.py 重建。
