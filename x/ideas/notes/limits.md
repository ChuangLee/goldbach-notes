# 固定和迁移的容量障碍，以及更有希望的换边法

[回到灵感树](../README.md) · [原 G03 判据](goldbach.md) · [新变换](farey.md)

沿用 G03 的 $K=\Omega(a)+\Omega(b)-2$，$F(s)=\sum_{a+b=N,a,b\ge2}(hs)^K$，$h=1/(2\log\log N)$，$c_k=[s^k]F$。这是一次独立的纸面推导。末节检查新加入的 Farey 变换。

## 局部陷阱

一步允许 $(mu,v)\to(u,N-u)$ 或左右交换，$m\ge2$，两项均至少 2。允许原地吸收、拆分权重、任意中转，不限制中间节点容量。每个源发出 $K h^K$，每个终点至多接收 $4h^K/3$。若运完所有质量，便有 $4F(1)\ge3F'(1)$。

取互素源 $(21q,r)$ 和镜像，$q,r$ 为大素数，$21q<r<22q$。对 $d(X)\in\{3,7,21,X,3X,7X\}$ 各选不同素数 $\ell_d>43$。令 $q\equiv2\pmod{\prod\ell_d^6}$，$r\equiv d(2)-42\pmod{\ell_d^6}$，均是可逆剩余类，故由[固定模数素数定理](https://terrytao.wordpress.com/wp-content/uploads/2012/12/mbk-77-tao4-epsilon2.pdf#page=114) 可做到。$N=21q+r$，任何一步的余项 $N-d(q)$ 均被 $\ell_d^6$ 整除。对**每步只删一枚素因子**的规则，两步仍被困。连续拆原侧仍在此表，若改拆含 $D\ge6$ 个因子的余项，可选至多 $D$ 种，每项权至多 $h^{D-2}$，合计至多 $6h^4$。原位和镜像合容量 $8h^2/3$，全部其他两步内终点再加 $O(h^4)$，装不下两个源共 $4h^2$。改用超过预筛界的两个固定奇素数替换 $3,7$，同样有效。

## 整体障碍比孤立陷阱更强

**即使允许一次删去任意真因子，靠固定步数的迁移证明 G03 第一关，也会在整个偶数区间的平均上失败。** 写 $X\le N\le2X$ 为偶数，$C_X=3X^2/(2\log^2 X)$。设 $I_N$ 是到达全部双素数终点的流量，$D_N$ 是未能运走的源质量。只要终点守容量，就有
$$
3(I_N+D_N)\ge3F'(1)-4(F(1)-A_0)\ge-c_1+2c_2+5c_3.
$$

[Landau 固定素因子数定理，定理 21](https://uwaterloo.ca/pure-mathematics/sites/default/files/uploads/documents/pmath440notes_0.pdf#page=28) 给每个固定 $k$ 以 $\sum_N c_k\sim C_X/k!$。理由是 $\Omega(a)=i+1$ 的数在放缩 $a/X$ 后有主密度 $X(\log\log X)^i/(i!\log X)$，固定区间由端点相减，全体偶数成员除以 2 后少一个因子，故只占低阶。对 $a,b$ 的乘积测度在 $1\le(a+b)/X\le2$ 积分，面积 $3/2$，按 $i+j=k$ 相加并乘 $h^k$ 即得。故右侧总和至少 $(5/6+o(1))C_X$。此处没有预设逐偶数的正性。

**反向看入边。** 双素数终点 $(p,q)$ 写 $x=p/(p+q)$。往回一步只能取 $x\mapsto mx$ 或 $1-m(1-x)$，且须仍在 $(0,1)$。交换坐标可移到最后，只额外产生镜像。令 $B=\lceil2\log\log X\rceil$。长度 $j$ 的固定逆向词、所有 $m_i\le B$，合法区间长至多 $1/\prod m_i$，每个合法起点对应至多两个镜像源，各发出 $K h^K\le h$。若再遇首次 $m>B$，前缀输出必距 0 或 1 不超过 $1/B$，对应总区间长至多 $2/(B\prod m_i)$，直接用每个目标 $4/3$ 的容量付费。

对任一区间 $J$，落在其中的双素数目标总数 $\ll (|J|+X^{-1/4}) C_X$。把 $J$ 在 $1/2$ 处分开，对左半固定 $q$，$p$ 落在长度至多 $8X|J|$ 的区间，先扩至至少 $X^{3/4}$，用[Brun–Titchmarsh 界](https://arxiv.org/pdf/1708.04122#page=24)，再乘 $O(X/\log X)$ 个 $q$，右半交换两侧。对所有词相加，若步数上限 $R\le(1-\delta)\log B/\log\log B$，$0<\delta<1$ 固定，则
$$
\frac{\sum_N I_N}{C_X}
\ll \frac1B\sum_{j=0}^R(2\log B)^j + X^{-1/4} O((2B)^{R+1})=o(1).
$$
这利用 $\sum_{m=2}^B1/m\le\log B$。于是 $\sum D_N\ge (5/18-o(1)) C_X$。弱化成只要求 $3D_N<2F''(2/3)-F'(1)$ 也不行。按系数相减必有 $3I_N>4\sum_{k\ge4}(k-1)(1-k(2/3)^{k-2}/2)c_k\ge4c_4/3$，与平均上界冲突。

## 正向改造

旧变换只有整倍数逆分支。建议加入保持和的有理仿射对应 $(mu,v)\leftrightarrow(nu,N-nu)$，再加上与整除条件独立的平移 $(a,b)\leftrightarrow(a+t,b-t)$。**仅有理重标度仍有陷阱**，若目标是双素数，保留的公因子 $u$ 只能是 1 或目标素数本身，后者又退回整数倍。可再考虑自由平移，或来自多份分拆联动的新余量。先检查典型目标有没有至少 $\asymp 1/h$ 个能提供质量的不同来路，再为高权来源做局部筛。来路数量达标也还需证明彼此不会争抢相同源。这是对证明方法的排除，未否定 G03 两个不等式或哥德巴赫猜想。

## 补记　自由平移也有最小尺度

直接允许双素数 $(p,q)$ 接收全部 $(p+t,q-t)$，$|t|\le H=(\log X)^{2-\varepsilon}$，$0<\varepsilon<2$ 固定。这是只限制源与终点位移的另一种规则。结论仍是 $\sum_N I_N=o(C_X)$。$t=0$ 时源没有标记。其余 $t$ 令 $\eta=1/\log\log X$，则 $K h^K\le\eta^K$。两侧分开后，每个 $t$ 的总入量至多 $\eta^{-2}T_t T_{-t}$，其中
$$
T_t=\sum_{p\le2X\text{ 为素数},\ p+t\ge2}\eta^{\Omega(p+t)}
\ll X/(\log X)^{2-o(1)}.
$$
于是所有位移的总入量至多 $X^2/(\log X)^{2+\varepsilon-o(1)}$。

这里给出一维筛的直接核查。取偶数 $J=2\lceil50\log\log X\rceil$，$z=X^{1/(10J)}$。舍去 $p\le z$ 至多付出 $z$。大素数上的权可由全体整数 $n\le2X$ 的非负乘积上界
$$
\prod_{\ell\le z,\ \ell\nmid t}
(1-\mathbf1_{\ell\mid n}-(1-\eta)\mathbf1_{\ell\mid n+t}),
$$
其中 $\ell$ 均为素数。对每个 $n$ 用偶阶 Bonferroni 截到 $J$，对每个子集由 CRT 求和，取整总误差 $O(J(2z)^J)$。主项为 $2X$ 乘以 $\prod(1-(2-\eta)/\ell)$ 的截断。补回全乘积时误差不超过 $2X\sum_{j>J}(2\sum_{\ell\le z}1/\ell)^j/j!=O(X/\log^{10}X)$，因为 $\sum 1/\ell\le e\log\zeta(1+1/\log z)\le e\log(1+\log z)$，且 $j!\ge(j/e)^j$。最后
$$
\prod_{\ell\le z,\ell\nmid t}(1-(2-\eta)/\ell)
\le \left(\frac{1}{\log z}\prod_{\ell\mid t}(1-1/\ell)^{-1}\right)^{2-\eta}
\ll(\log X)^{-2+o(1)}.
$$
第一步用 Bernoulli 不等式及有限 Euler 乘积支配调和和，第二步用 $\prod_{\ell\mid t}(1-1/\ell)^{-1}\le\zeta(2)\sum_{d\mid |t|}1/d\ll 1+\log |t|$。这只排除了纯小位移运流，未排除宏观重排与局部位移混合的路径，更没有证明跨过此尺度就足够。

## 新的 Farey 变换也要过同样的检查

**结论。** 在上述全样本和权重下，允许每个源挑任意左右各一枚可删素因子 $p\ne q$，直接沿[行列式为 1 的变换](farey.md)到达终点。只走一次，即便可以自由拆分源权、交换两侧，所有双素数终点收到的总量在 $X\le N\le2X$ 上仍是 $o(C_X)$。所以它适合变换计数坐标，单靠这一种新边还不能证明旧 G03 第一关。下面是纸面论证。

设 $\eta=1/\log\log X$。先记一个简单上界，在 $\sqrt X/3\le Y\le 2X$ 内一致有
$$
\sum_{2\le n\le Y}\eta^{\Omega(n)-1}\ll Y/\log X.
$$
确实，将 $\log n=\sum_{\ell^j\mid n}\log\ell$ 插入 $\sum_{n\le Y}\eta^{\Omega(n)}\log n$，其中 $\ell$ 遍历素数。用 Chebyshev 上界，内层 $\sum_{\ell^j\le Y/m}\eta^j\log\ell\ll\eta Y/m$。外层 $\sum_{m\le Y}\eta^{\Omega(m)}/m\le\prod_{\ell\le Y}(1-\eta/\ell)^{-1}\ll1$，最后一步来自 [Mertens 第二定理](../SOURCES.md#m3)。舍去 $n\le\sqrt Y$ 后除以 $\eta\log Y$ 即可。

由左右对称，设 $p<q$。由于两个标记都可删，$p,q\le\sqrt{2X}$，源为 $(pu,qv)$，$u,v\ge2$。它的总标记需求满足
$$
K h^K\le\eta^K=\eta^2\eta^{\Omega(u)-1}\eta^{\Omega(v)-1}.
$$
所以固定 $p,q$ 时，即使把所有源都算给双素数，合计也至多 $O(\eta^2 C_X/(pq))$。取 $\delta=1/20$，分三类。

1. **$q>X^\delta$。** 这段 $q$ 的倒数和有界，$p$ 的倒数和为 $O(\log\log X)$。合计 $O(\eta C_X)$。
2. **$q\le X^\delta$ 且 $q\le p^2$。** 固定 $p$，$p<q\le p^2$ 的素数倒数和有界，同样得到 $O(\eta C_X)$。至此尚未用到目标算术性质。
3. **$p^2<q\le X^\delta$。** 控制终点容量。每个目标比例 $x/N$ 都在某个 $k/p$ 左边距离 $1/(pq)<1/p^3$ 内。固定大数 $A$，先看 $p>A$。每个 $p$ 至多有 $p$ 个区间，总长度至多 $\sum_{p>A}p^{-2}=O(1/A)$。区间个数至多 $O(X^\delta)$，因为 $p<X^{\delta/2}$。用本页前面的短区间素数对上界，总接收量至多 $O((A^{-1}+X^{\delta-1/4})C_X)$。再看 $p\le A$，直接用源上界得 $O_A(\eta C_X)$。

先令 $X$ 趋于无穷，再令 $A$ 趋于无穷，即得所需。第一、二类的稀少在源，第三类的拥挤在终点。这也解释了为什么一两个漂亮的下降例子不足以承担整体推论。

**适用范围。** 若若干类直达边各自的双素数总接收量都是 $o(C_X)$，有限种这样的直达规则取并集仍不够。混合规则串接、允许深度增长、改用不同权重或直接比较整条直线属于另外的命题。不得用本页排除它们。
