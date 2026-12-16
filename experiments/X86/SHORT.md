# 一份半长输入上的有界非线性观测

2026-12-16 [B] X86。[推过，使用 Dirichlet GRH]。从 [ROTATE](ROTATE.md) 的相位恢复问题回来。对每个本原特征取一份半长输入和函数方程相位。对同一份输入作一批有界读数，可以在任意多对数精度恢复固定模数的奇特征能量。剩下的任务是对这些共同输入上的联合读数取得单侧估计。

## 1　陈述

令 Q 为大偶数，$L=\log Q,\ H=\log L$。固定实函数 $F\in C^\infty_c(0,1)$，$F(x)=F(1-x)$，$F\ne0$，满足
$\|F^{(j)}\|_\infty\le C^{j+1}(j!)^2$。
例如在 $a<x<1-a$ 用 $\exp(-1/((x-a)(1-a-x)))$，其余为零，$0<a<1/2$。对所有奇特征均匀平均，记 $\mathbf E_-$。设 $\xi$ 为 $\chi$ 对应的本原奇特征，模 q。取输入
\[
 X_\chi=\left((\xi(n))_{n\le M_q},
              (\varepsilon_\xi\overline{\xi(n)})_{n\le M_q}\right),
 \quad \varepsilon_\xi=\frac{\tau(\xi)}{i\sqrt q},\qquad
 M_q=\lceil C_A\sqrt q\,H^{3/2}\rceil .                              \tag{1}
\]
当 $q<Q^{3/4}$ 时允许直接返回零。相位 $\varepsilon_\xi$ 是单独给出的一个标量。它的直接 Gauss 和公式涉及 q 项。下文不将相位的获取成本算成短前缀。

**读数。** 任意固定 $A>0$，有显式复数线性形式 $B_{q,j}$，正数 $s_l$，复系数 $a_{jl}$ 和常数 $a_0$，使
\[
 Z_\chi=a_0+\sum_{j,l} a_{jl}
         \frac{|B_{q,j} X_\chi|^2}{s_l+|B_{q,j} X_\chi|^2}             \tag{2}
\]
满足
\[
 \begin{split}
   &\#j=O_A(LH^3),\quad \#l=O_A(H^2),\qquad
   s_l^{\pm1}\le L^{O_A(1)},\\
   & |a_0|+\sum_{j,l}|a_{jl}|\ll_A LH,\qquad
       \sum_n |(B_{q,j})_n|^2\ll_A L H^{O(1)} .
 \end{split}                                                        \tag{3}
\]
阈值和外层系数在所有特征上相同。$B_{q,j}$ 只依赖导子、总模数和网格。并且
\[
 P_\chi=\frac1{\sqrt Q}\sum_n\Lambda(n)\chi(n)F(n/Q),\qquad
    \mathbf E_-|P_\chi-Z_\chi|^2\ll_A L^{-A}.                        \tag{4}
\]
读数的程序不以素数或素数幂标签为输入。

**实际目标。** 令 $g_F=Q^{-1}\sum_{p+p'=Q}(\log p)(\log p')F(p/Q)^2$，p 与 $p'$ 均素，按顺序计。提高 (4) 中的 A 后，
\[
      \boxed{\quad
         g_F=L\int F^2+\int F(x)^2\log x\,dx
                          -\mathbf E_-|Z_\chi|^2+O_A(L^{-A}).
                         \quad}                                     \tag{5}
\]
因为奇特征正交，精确对角为
$Q^{-1}\sum_{(n,Q)=1}\Lambda(n)^2 F(n/Q)^2$。由素数定理得前两项。删去高次幂及不互素的行总共只花 $O(L^3/\sqrt Q)$，交叉更换由 Cauchy 和 $\mathbf E_-|P_\chi|^2\ll_F L$。奇特征总数为 $\varphi(Q)/2$，所以这里没有额外因子二。给出右侧主差的任何固定正下界，即能推出所有充分大的偶数在指定窗有表示。

这个构造把广泛的比值平均需求换成指定读数组合。若按项给出有界读数的所有一阶和二阶平均，每项精度 $o(1/(L^2H^2))$ 即足以将 (5) 右边误差压到 $o(1)$。也可只控制这个二次型。尚未对该平均给出要求的严格上界。

## 2　把对数模变成素数和

记 $b=1/L,\ \sigma=1/2+b$。写
\[
 J(u)=u e^{bu}\sqrt{e^u/Q}\ F(e^u/Q),\qquad
 K(t)=\frac1{2\pi}\int_{\mathbb R}J(u)e^{itu}du .
\]
J 的支撑是 $L+O_F(1)$，完全在正半轴。对任一本原奇特征，
\[
 \int_\mathbb R K(t)\log |L(\sigma+it,\xi)|^2dt
                   =\frac1{\sqrt Q}\sum_n \Lambda(n)\xi(n)F(n/Q).   \tag{6}
\]
确实，在右半平面取由绝对 Euler 积延拓的解析对数。拆成
$\log L(\sigma+it,\xi)+\log L(\sigma-it,\bar\xi)$，
前一项将 t 线下移到实部 2 的 L 函数，后一项上移。级数中 n 的频率分别为 $\log n$ 和 $-\log n$，后一组被支撑完全删掉。第一组的 $1/\log n$ 由 J 抵消，连同 $n^{-\sigma}$ 恰为右边。移线用 GRH、局部零点数和从实部 2 积分来的粗对数界。$\xi$ 换 $\chi$ 只在 $p\mid Q$ 的幂上变化，差 $O(L^2/\sqrt Q)$。

在 $|\Im t|\le b/2$ 上有
\[
 |K(t)|\ll_F L e^{-c_F\sqrt{|\Re t|}},\qquad
 |\log L(\sigma\pm it,\xi)|\ll L(L+\log(2+|\Re t|)).
\]
第一式由 J 在去掉平移后的统一二阶 Gevrey 界，分部积分 $O(\sqrt{|\Re t|})$ 次得到。第二式用实部离零点至少 $1/(2L)$，沿水平段积分对数导数。此处两个正负号的特征也可取成共轭。故 (6) 的积分换成
$t_j=j\Delta,\ \Delta=c_A/(LH),\ |t_j|\le T=C_A H^2$
的等距和，误差任意省对数。具体地，对两个解析项分别 Poisson 求和，非零频沿上、下边移动得到 $O(L^3\sum_{n\ge1}e^{-\pi n/(L\Delta)})$，再用根指数衰减截尾。这里及以下所需精度可预先调大常数，$\Delta\sum_j|K(t_j)|\ll L$。
## 3　旋转 theta 积分至半长

令 $s=\sigma+it_j$，$z=e^{i\arctan t_j}$，
$\vartheta_\xi(y)=\sum_{n\ge1}n\xi(n)e^{-\pi n^2 y/q}$。
由 Poisson 公式，$\Re y>0$ 时
$\vartheta_\xi(y)=\varepsilon_\xi y^{-3/2}\vartheta_{\bar\xi}(1/y)$。
在 Mellin 积分以 z 为分点，将无穷端转向 z 的射线，零端换成倒变量。两射线在右半平面内，指数衰减保证合法。得
\[
 L(s,\xi)=\frac{(\pi/q)^{(s+1)/2}}{\Gamma((s+1)/2)}
 \int_1^\infty
 \left\{\vartheta_\xi(zr)(zr)^{(s+1)/2}
     +\varepsilon_\xi\vartheta_{\bar\xi}(\bar z r)(\bar z r)^{(2-s)/2}\right\}
                      \frac{dr}r .                                  \tag{7}
\]
把两组和截在 $M_q$，这就定义 $B_{q,j}X_\chi$。每组第 n 个系数都满足
\[
                   |b_j(n)|\ll (1+|t_j|)^{C}
                     n^{-1/2}e^{-c n^2/(q(1+|t_j|))}.              \tag{8}
\]
说明如下。$(zr)^{(s+1)/2}$ 和 $(\bar z r)^{(2-s)/2}$ 的相位模均有 $e^{-t_j\arctan(t_j)/2}$，在 Stirling 公式中抵消 $e^{\pi|t_j|/4}$ 到常数倍。保留指数的一半，在另一半积分并向零延长，得到一组 $n^{-\sigma}$，另一组 $q^{1/2-\sigma}n^{\sigma-1}$，只多付固定次 $1/\Re z\ll1+|t_j|$。当 $n>q$ 时剩余 $n^b$ 的影响由指数再吸收。故系数平方和满足 (3)。

当 $q\ge Q^{3/4}$，从 $M_q$ 到 $q-1$ 的尾项按模 q 全体特征正交，平方均值不超过
\[
       C (1+T)^C\sum_{n>M_q}\frac1n e^{-c n^2/(q(1+T))}
              \ll (1+T)^C e^{-c M_q^2/(q(1+T))}.
\]
实用时先分开两组，以 $|x+y|^2\le2(|x|^2+|y|^2)$ 处理模，根数相位消失，再去掉本原限制。$n\ge q$ 的余和按绝对值可任意省幂。故调大 (1) 的常数，合并全部 $q\mid Q$ 并在所有 $O(LH^3)$ 高度并合，以任意固定对数精度近似 (7) 的失败比例仍可取任意固定对数负幂。这个论证使用特征族的平均，逐特征绝对截尾没有同样的短长度保证。

由 [VALUES](VALUES.md)，先把例外比例压到 $O(L^{-B_1})$，得到其余特征在全部高度满足 $L^{-B_2}\le |L(s,\xi)|\le L^{B_2}$。再取 (7) 的逼近精度优于 $L^{-B_2-B_3-2}$，例外比例仍至多 $O(L^{-B_1})$。在余下特征上，用 $x=|B_{q,j}X_\chi|^2$ 替换真实模方，产生的对数误差 $\ll L^{-B_3}$。常数选择的次序为先 $B_1$，再 $B_2$，再截断系数。

## 4　有界分式及误差

对任意 x 正，
\[
         \log x=\int_{\mathbb R}
              \left(\frac{x}{x+e^v}-\frac1{1+e^v}\right)dv .
\]
取 $v_l=l\eta,\ \eta=c_{B_3}/H,\ |v_l|\le C_{B_2,B_3}H$。对 $|\log x|\le (2B_2+2)H$，截尾误差 $O(L^{-B_3})$，网格误差也是同阶。因为被积函数在 $|\Im v|\le\pi/2$ 解析，两边界的绝对积分 $\ll1+|\log x|$，上文的 Poisson 估计可再用一次。令
$s_l=e^{v_l},\ a_{jl}=\Delta\eta K(t_j)$，
$a_0=-\sum a_{jl}/(1+s_l)$。这证明 (2)、(3)。即使 $x=0$，有限和仍有意义。

对非例外特征，(6) 的总误差为 $O(L^{1-B_3})$ 加上预定的积分离散及删项误差。对例外特征，(2) 始终 $O(LH)$，而 (6) 的粗界给 $P_\chi=O(L^3)$。这是对小导子也成立的界，因为奇特征的本原导子大于一。取 $B_1>A+8$ 和足够大的 $B_3$ 即得 (4)。

**代价的含义。** 数量 (3) 指实数公式项数。Gamma 积分、相位获取和全特征求平均还需单独计算。每个分式作为复输入 $w=B_{q,j}X_\chi$ 的函数，梯度模至多 $2/\sqrt{s_l}$，故在一次复线性读数之后只要求固定多对数精度。该结论允许在共同的固定输入上交叉相乘，而 [ROTATE](ROTATE.md) 所保留的各个频率模长没有包含这种共同输入。
## 5　消去独立给出的根数相位

还能保持 (3)–(5) 的数量级，只给出 $\xi(1),\ldots,\xi(\lceil C_A\sqrt q H^{3/2}\rceil)$，用一份共用的三次多项式替换 $\varepsilon_\xi$。因而每个分式内的复读数只需一次项与四次项（含共轭）。构造系数仍可能使用 q 项。

取 $Y=\lfloor\sqrt q\rfloor$，对每个 $r\in(\mathbb Z/q)^\times$，若有
$abc\equiv r\bmod q,\ 1\le a,b,c\le Y$，
固定字典序最小的一组。已覆盖的集合为 R，定义
\[
         E_3(\xi)=\frac1{i\sqrt q}\sum_{r\in R}
                    e^{2\pi i r/q}\xi(a_r)\xi(b_r)\xi(c_r).
\]
这条定义不查询任何素性标签。所有三元组互异，张量系数的平方和至多一。用 GRH 证明覆盖度。以 $Y$ 以内与 q 互素的素数上的均匀概率为 w，底群为单位群。由标准 GRH 显式公式，所有非主特征 $\psi$ 有
$|\widehat w(\psi)|\ll q^{-1/4}\log^2 q$。分部求和及删去素数幂即得，诱导特征漏项只花对数幂。于是
\[
  \frac{|R^c|}{\varphi(q)}
      \le \varphi(q)\sum_r |w^{*3}(r)-1/\varphi(q)|^2
      =\sum_{\psi\ne 1}|\widehat w(\psi)|^6
      \ll q^{-1/2}\log^{12}q .
\]
对本原特征，差 $\varepsilon_\xi-E_3(\xi)$ 恰是未覆盖 r 的 Gauss 和。用全部特征正交，
\[
     \frac1{\varphi(q)}\sum_{\xi\ {\rm primitive,\ odd}}
             |\varepsilon_\xi-E_3(\xi)|^2\le |R^c|/q
                                        \ll q^{-1/2}\log^{12}q .
\]
要与 (7) 的第二半相乘，先以 (8) 和特征正交将所有网格上第二半的模限制在某固定对数幂内，失败比例可取任意对数负幂。再将 $E_3$ 的误差控制到所需精度。用与 §3 相同的例外集处理即可。系数平方和与单独相位时相同，因前缀共轭份的坐标和三次项的坐标可按张量位置有序保留。

若要求相位逐个精确，可改用五枚短单位，因
$\sum_{\psi\ne1}|\widehat w(\psi)|^5\ll q^{-1/4}\log^{10}q=o(1)$。
由反演每个 r 的五重卷积都正，故字典序规则给一个全覆盖的五次式。素数导子还有精确二次式，对任一非零 r 用抽屉原理取 $0<|a|\le\lceil\sqrt q\rceil$、$1\le b\le\lceil\sqrt q\rceil$，$a\equiv rb\bmod q$，则 $\xi(r)=\operatorname{sgn}(a)\xi(|a|)\bar\xi(b)$。
