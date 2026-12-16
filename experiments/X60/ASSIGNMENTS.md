# 可给标记素数逐个赋值时，保留哪种主项

[B] 2026-12-16。状态为推过。长长项需要 R-AUDIT.md §2 所述的**比较核层**输入，即接受 Aquila (I) 推到对角矩 (8)、去投影与比较核的论证，并保留其零自由半平面。单独把引理 2.1 (3) 当黑箱时，此加强没有得到。本文给出加权比较核所需的端点修改、独立大弧估计和短长 CRT。固定移位前例和原文位置在 R-AUDIT.md。

## 1　声明和必须保留的局部模型

记 $\mathcal P_z=\prod_{p\le z}(1-1/p)$，$\mathcal L_z(t)=1_{P^-(t)>z}/\mathcal P_z$，$\Lambda_{\rm pr}(t)=1_{t\ \rm prime}\log t$。沿用 FULL-QUOTIENT.md 的记号，取 (I) 带，$Z=\exp((\log x)^{.24})$。任取闭单位盘值 $\xi(p)$，在一带一枚的标记积上置 $\xi(a)=\prod_{p\mid a}\xi(p)$。给定任意 $|G(v)|\le1$。对每个固定 $B>0$，先选择所需的比较精度、$K$ 和达到该精度的带元组，则同时有
\[
 \sum_{a\in\mathcal A,v\ge1}
    \eta(a/Y)\,w(1-av/N)\,\xi(a)G(v)
       \bigl(\Lambda_{\rm pr}(N-av)-\mathcal L_Z(N-av)\bigr)
        \ll_B NL^{-B}.\tag{A}
\]
$Z$ 可降到 $L^{B_1}\le z\le Z$，$B_1$ 充分大并依赖 $B$。固定指数向量下达到的比较精度可用 R-AUDIT.md 的网格办法选取，坏事件在此按**端点范数的统一上界**选择，未向原 (3) 的未加权声明加入任意 $\xi$ 的量词。

不能将右边比较对象无条件改为 $\sigma_N(av)$。例如 $3\nmid N$，把 $\xi(a)G(v)$ 取为模 3 非主实角色 $\chi_3(av)$。$av$ 是单位时，若 $av\equiv N\bmod3$，则 $N-av$ 除有限点外不为素；另一个单位类才可用。两个类在 $\sigma_N(av)$ 下赋予相同的 3-局部因子。举例看模 3 的均匀平均，$1_{3\nmid N-av}(3/2)\chi_3(av)$ 的均值为 $-\chi_3(N)/2$，但 $\chi_3(av)$ 乘任何只区分 $3\mid av$ 与否的权后均值为 0。保留 $\mathcal L_Z$ 正好保留这个低导子偏差。

## 2　短长项对任意标记赋值都适用

这里甚至允许 $|\xi(a)|\le1$ 任意，不要求按素数分离。先把源权 $\Lambda$ 用筛版 Vaughan 展开。与 FULL-QUOTIENT.md 一样，短长盒的粗外因子 $Q\le x^{2/5}$，$P^-(Q)>Z$，可删掉 $(Q,N)>1$，因每个 $t=N-av$ 在该项中含有 $r\mid N,r>Z$，用整数个数与固定除数矩。每个标记积 $a$ 都是模 $Q$ 单位。内层粗条件只按小素数模 $\ell\mid\prod_{p\le Z}p$ 展开，截在 $C\log L$ 个因子。$|c_{Q,\ell}|\ll L^{O(1)}$。只需证明在保留小模**原条件**的情况下，可按总和替换
\[
   1_{\ell\mid N-av}\,1_{Q\mid N-av}
      \longmapsto 1_{\ell\mid N-av}/Q .\tag{B}
\]
$\log t$ 项和源窗按 FULL-QUOTIENT.md §4 分离，标记侧出现的任意相位并入 $\xi(a)$。固定这些相位后，先对 $a,Q,\ell$ 合并，再在 $v$ 上平方。令 $e$ 是第二份小模，$Q'$ 是第二份粗模，$g=(Q,Q')$。定义
\[
 D_{\ell,e}(a,b)=\operatorname{dens}\{v:\ell\mid N-av,\ e\mid N-bv\}.
\]
由于 $(a,N)=(b,N)=1$，若 $(a,\ell)>1$ 或 $(b,e)>1$ 则它为零；否则为 0 或 $1/[\ell,e]$。这一步对 $v$ 不作单位假定。小模联合与粗模联合互素。故对任何区间平均的中心化交叉精确主密度为
\[
 D_{\ell,e}(a,b)
       \frac g{QQ'}
       \left(1_{a\equiv b\bmod g}-\frac1g\right).\tag{C}
\]
若在长度 $X$ 的区间求和，结果为 $X$ 乘此密度再加绝对值至多 4 的地板误差。因为展开后四项都是单个剩余类或空集，$Q,Q'$ 和 $N$ 互素。这里减的是 **$1/g$**，与 FULL-QUOTIENT.md 中对随机单位平均后减 $1/\varphi(h)$ 是不同的中心。

$g=1$ 时 (C) 正好为零。$g>1$ 时 $g>Z>4Y$，只有 $a=b$ 才能使第一项为 1。对 $a,b$ 绝对计数总成本 $O(Y+Y^2/Z)$。两个模和
\[
  \sum_{Q,Q'}\frac{(Q,Q')}{QQ'}\ll L^3,\qquad
  \sum_{\ell,e}\frac1{[\ell,e]}\ll L^3
\]
均可按 gcd 分组。地板项至多 $Y^2N^{4/5+o(1)}$。因此 Cauchy 所需的平方和在 $X\asymp N/Y$ 下为 $O_A(XY^2 L^{-A})$，$A$ 任取。这次无需 (SW)。粗外因子逐类校准为 $\mathcal P_Z^{-1}$，小筛恢复 $1_{P^-(N-av)>Z}$，原截断余项用短长盒中的同一个绝对矩。即为 (A) 的模型。

**缩小预筛。** 对 $z<Z$ 再把素数 $(z,Z]$ 的筛条件作为粗模 $Q$，小模只用 $\le z$ 的素数。两者都截在 $C\log L$ 枚。若 $Q$ 与 $N$ 或 $a$ 有共同素数，原条件或无解或强迫 $v$ 含一个该大素数。按 $Q$ 求和前也可直接估计发生这种公因子且 $Q\mid N-av$ 的 $t$，它是 $r\mid N,r>z$ 的倍数；当 $r\mid a$ 则原条件无解。由固定除数矩及 $\sum_{r\mid N,r>z}1/r\ll L/z$ 省任意指定对数幂。为了使平方中每项统一满足条件，可保留 $1_{(Q,Na)=1}$，它只依赖于当前 $a,Q$。此时 $g>1$ 只保证 $g>z$，对 $a,b$ 的计数改成 $O(Y+Y^2/z)$。对新中心 $1/Q$ 放回互素限制需付 $O(L^{O(1)}(L/z+K/P_0))$ 相对代价。最后 $\sum_Q\mu(Q)/Q$ 恢复 $\mathcal P_Z/\mathcal P_z$。先固定全部精度，再取 $B_1$ 够大。

## 3　长长盒的微弧比较

先设每个 $\xi(p)$ 都在单位圆。沿用 R-AUDIT.md §2 的标记矩阵 $P=(D b m,s)$、$Q=(D a r,n)$；共享填充积为 $D$。带素数全小于 $Z$，$m,r$ 都是 $Z$-粗数。故两端第一坐标的带内部分分别是 $D b,D a$。在物理配对中把任一端点向量 $F(P)$ 改成
\[
                F_\xi(P)=\xi(G(P_1)) F(P),
\]
$G(P_1)$ 在此仅指第一坐标的带内部分。它仍然在该位置的所有列表排列上常值，支撑、二范数、无穷范数完全不变。配对 $\overline{F_\xi(P)}F_\xi(Q)$ 比原值多出
\[
         \overline{\xi(Db)}\xi(Da)=\overline{\xi(b)}\xi(a).
\]
因此从 Aquila (I) 的对角矩 (8) 到配对的 Hölder 估计、去正则、共享素数的绝对误差全部不变。这个修改只放在实际配对两端，**不**要求在内部边的取样中引入独立赋值。由此得到加权平方与加权比较核之差为任意指定的 $O_D(XY L^{-D})$，$X$ 是两长变量区间长度之积，$X\asymp N$。

若只知未加权的 (3)，则不能从 (3) 单独推出这一段。这里需要的精确信息是第 11 页 (8)、第 12 页的端点范数估计及其后按绝对值恢复物理核的结论。下节对比较核重新估计，因为原文直接对一条标记素数带用 GRH 或零自由区的方法会被任意 $\xi(p)$ 抵消。

## 4　大弧用标记多项式的高矩

本节对固定 dyadic $m,r\asymp M$、$n,s\asymp P$，$X=MP\asymp N$，$M,P\ge N^{1/6}$。保留带的下界 $P_0$。对固定 $D_*$ 希望比较核的总贡献为 $O(XY L^{-D_*})$。本节对标记系数本身只要求有界。

### 4.1　角色和频率的精确拆分

置 $u=bmn,\ u'=ars$。比较核为
\[
 1_{N\mid u-u'}\psi_1((u-u')/(NY))
     \int_{\mathfrak M_1}
           e\!\left(\theta((u-u')/N-b+a)\right)d\theta.
\]
每条弧 $\theta=c/q+\lambda/Y$，$q\le L^{A_0}$，$|\lambda|\le2 L^{A_0}$。因标记素数和所有粗素数都大于 $L^{A_0}$，且原系数限制为与 $N$ 互素，$u,u'$ 在模 $Q=Nq$ 上均为单位。无需假定 $(N,q)=1$。

令 $J$ 为模 $Q$ 单位群投影到模 $N$ 单位群的核，$|J|\le q$。条件 $u\equiv u'\bmod N$ 等价于恰有一个 $j\in[0,q)$ 满足 $1+Nj\in J$ 且 $u\equiv(1+Nj)u'\bmod Q$。固定它后，主周期因子成为
\[
 e(cju'/q)e(-cb/q)e(ca/q).
\]
分别在 $u',b,a$ 的模 $q$ 单位群上展开，项数和绝对系数和均至多 $q^{O(1)}$。再用模 $Q$ 的角色正交展开 $u\equiv(1+Nj)u'\bmod Q$，得到
$\phi(Q)^{-1}\sum_{\chi\bmod Q}\chi(u)\overline{\chi(u')}\overline{\chi(1+Nj)}$。保留这个平均归一化。每个长乘积 $mn$ 或 $rs$ 上是同一个 $\chi$（或其共轭）乘固定小模角色，标记 $b$ 或 $a$ 上可再乘一个小模角色。

对 $\psi_1$ 作 Fourier 反演，频率 $t$ 取到固定充分大的对数幂，现有光滑权
$e((\lambda+t)u/(NY))$ 和共轭侧，以及标记的 $e(\pm\lambda a/Y)$。前两个因子分别以 $u/(NY),u'/(NY)$ 为变量作 Mellin 反演，先以固定紧支撑函数在原区间上取 1。所需高度和范数均为固定对数幂。尾的处理可先保留 $u\equiv u'\bmod N$。每对 $a,b$，给定 $mn\asymp X$，满足此同余的 $rs\asymp X$ 有 $O(1)$ 个，反过来也一样，除数二次矩给绝对权和 $O(XL^{O(1)})$。故把光滑因子一致逼近到任意固定对数精度即可，弧测度 $L^{O(1)}/Y$ 吸收 $O(Y^2)$ 对标记。这避免在已拆成角色后的长和上直接付 $X^2$ 的尾部。

将三个多项式分别按 $Y,M,P$ 归一化。两个共轭侧可能有不同附属频率或小模角色，按 $\chi$ 做 Cauchy 后，只需逐侧有
\[
 \frac1{\varphi(Q)}\sum_{\chi\bmod Q}
       |A_\chi B_\chi C_\chi|^2
       \ll_E N^{-1}L^{-E}\quad(E\text{ 任意固定}).\tag{9}
\]
因为原权前置 $YX^2L^{O(1)}$。这里
\[
 A_\chi=Y^{-1}\sum_{a\in\mathcal A,\ a\asymp Y}\lambda_a\chi(a),
 \quad |\lambda_a|\ll1,
\]
\[
 B_\chi=M^{-1}\sum_{m\asymp M}
      \mu(m)R_Z(m)\chi_1(m)m^{i\tau},\qquad
 C_\chi=P^{-1}\sum_{n\asymp P}
      c_V(n)R_Z(n)\chi_1(n)n^{i\tau},
\]
$\chi_1=\chi\psi$，$\psi$ 为固定模 $q$ 角色提升至模 $Q$，$|\tau|$ 至多固定对数幂。$\chi$ 本身已剔除非单位。对共轭一侧重编号即可。$\lambda_a$ 可包括其他小模角色、二倍权、任意单位圆赋值和相位。两条长区间各自允许取与原截断相交所得的子区间。

### 4.2　坏角色数为 $N^{o(1)}$

令 $k=\lfloor\log(N/2)/\log(4Y)\rfloor$，$\eta$ 支撑取 $[1,4]$。因 $Y=N^{o(1)}$ 且 $\log Y\gg L^{c_0}$，$k\to\infty,\ k\ll L^{1-c_0}$。展开 $A_\chi^k$，所有乘积为正且不超过 $N/2$。按模 $Q=Nq$ 的正交，同余即相等。一个乘积来自至多 $(k!)^K$ 个有序标记串，因为每带有一个固定的 $k$ 元多重集，只需分别排列。因此
\[
 \frac1{\varphi(Q)}\sum_\chi |A_\chi|^{2k}
        \le (C/Y)^k(k!)^K.
\]
这里可用归一化后的 $k$ 次乘积系数的最大模乘一范数，$C$ 固定。由于
$k\log Y\ge L-O(\log Y+k+1)$，每个固定 $D$ 有
\[
 \#\{\chi:|A_\chi|>L^{-D}\}
 \le \varphi(Q)L^{2Dk}(C/Y)^k(k!)^K
    \le \exp(O_{D,K}(\log Y+k\log L+\log L))=N^{o(1)}.\tag{10}
\]
这一步不要求一条带的有权素数和有消去。

在其余角色上，按长乘积的系数二次矩
\[
 \frac1{\varphi(Q)}\sum_\chi |B_\chi C_\chi|^2
  \ll L^5/X .
\]
理由是系数按 $mn=j$ 合并时至多 $L\tau(j)/X$，$j\asymp X$ 的每个模 $Q$ 类只有 $O(1)$ 个整数。取 $D$ 足够大即可。

### 4.3　例外角色上的粗 Möbius 幂省

若 $\chi_1$ 为主角色，固定 $\psi$ 下至多一枚 $\chi$。粗 Möbius 系数和按 SPARSE.md §3.3 的卷积与部分求和给 $B_\chi\ll_{A} L^{-A}$，$A$ 任意。删除 $m$ 中整除 $N$ 的大素数代价 $O(L/Z)$，$q$ 的小素数自动避开。角色平均本身有 $1/\varphi(Q)\ll L^{O(1)}/N$，足够。

若 $\chi_1$ 非主，以下仅需固定的 Dirichlet 零自由半平面 $\Re s>\beta$，$\beta<1$。选择固定
$1>\sigma_2>\sigma_1>\max(\beta,1/2)$。对 $|t|\le N^4$ 和 $T\ge Z$，有
\[
 \left|\sum_{p\le T}\chi_1(p)p^{-it}\right|
    \ll T^{\sigma_1}\log^{O(1)}(TN).\tag{11}
\]
证明可用 HISTOGRAM.md §2 的单特征 Perron 论证，中心平移 $-it$。取半整数端点，初始实部 $1+1/\log T$，高度 $(TN)^6$，对 $-L'/L(s+it,\chi_1)$ 移到固定 $\sigma_1$，零自由余量为常数。用非主角色周期部分和与 Borel–Carathéodory、Cauchy 在这条带内得对数导数为 $O(\log^{O(1)}(TN))$，素数幂误差也由 $\sigma_1>1/2$ 吸收。非本原角色直接用自己的 $L$ 函数，额外局部零点实部为 0。

因此在 $\Re s\ge\sigma_2,\ |\Im s|\le N^4$，
\[
 F_{\chi_1}(s)=\prod_{p>Z}(1-\chi_1(p)p^{-s})=1+o(1)
\]
一致成立。严格地说，先在 $\Re s>1$ 展开对数。其中一次项按二倍片 $(T,2T]$ 分部求和，模至多 $O(T^{\sigma_1-\sigma_2}\log^{O(1)}(TN))$；这些片的界可绝对求和，首片 $Z$ 远大于全部对数幂。二次以上项绝对和 $O(Z^{1-2\sigma_2})$。由局部一致收敛延拓到所需带。没有宣称逐素数的一次项绝对收敛。

用 $F_{\chi_1}$ 的 Dirichlet 级数即 $\mu R_Z$ 的扭曲级数，对 $m\asymp M$ 前缀作截断 Perron，高度 $N^3$，半整数端点，水平边及截断尾均为 $O(N^{-1})$。$m^{i\tau}$ 把虚部平移固定对数幂，不超上面的范围。移至 $\sigma_2$，得到
\[
       B_\chi\ll M^{\sigma_2-1} L^{O(1)}.
\]
$M\ge N^{1/6}$ 给固定幂省。由 (10) 及 $C_\chi\ll L$，所有非主例外角色合在 (9) 内的贡献至多 $N^{-1-\delta+o(1)}$，某个固定 $\delta>0$。这完成 (9)。

## 5　复圆盘值和可用结论

若 $|\xi(p)|\le1$，独立选单位圆变量 $U_p$ 使其均值为 $\xi(p)$。每个标记积平方自由，故 $\mathbb E\prod_{p\mid a} U_p=\xi(a)$。在原长长平方**每个共同商的内和**上用 Jensen，再对共同商求和。由单位圆版本的统一界即得圆盘版本。无需对 $\xi(a)\overline{\xi(b)}$ 在共有素数时强行分离均值。

结合 §§2–4 得 (A)。例如可在 $N-p$ 上放任何一有界乘性函数 $f$，好模式处 $\xi(a)=f(a)$，$G(v)$ 放 $f(v)$ 以及模式校正，网格平方项按 SPARSE.md §3.1 删除。若另有 $|f(n)|\le r^{\Omega(n)}$，HISTOGRAM.md §3 的真实素端上筛同样可给 $\mathcal L_z$：在 $p\le z$ 上删源根，不删更大的源根，预筛常数恰抵消源根局部积。$p>z$ 的其余局部比值受 $\sum_{p>z}p^{-2}$ 与 $\sum_{p\mid N,p>z}1/p$ 控制。故在 (I) 的给定带内有相对 $e^{-crH}$ 的比较预算，$c<1/10$。这一个结论与 $\sigma_N$ 版的可读标签不同，应随模型一起使用。
