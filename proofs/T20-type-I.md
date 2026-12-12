# T20 · 幂模纤维上的 I 型与局部主项

[猜想]（待独立审稿）　[依赖预印本: 逐点二元 CK] [依赖预印本: K3 复权混合 CK]。使用 Dirichlet GRH、[T19 的非主特征引理](T19-character-sums.md)与[混合分拆](T19-mixed-typical.md)。

**引理。** 记 $L=\log N,\ W=\lfloor N^{1/40}\rfloor,\ Z=\lfloor\exp(L^{63/128})\rfloor$。给定整数 $r\ge1$ 和实数 $A\ge1$，存在 $N_0(r,A)$，使以下估计同时适用于偶数 $N\ge N_0$、奇素数 $\ell\nmid N$、$q=\ell^e\le\sqrt N$（$e\ge0$）、$x=N/q$ 和 $|z|=1$。在 T19 的前 $3r+1$ 个带里取 $3r$ 个不含 $\ell$ 的带，每个带照原定义去掉 $p\mid N$。记 $I(m)$ 为全部命中。置

$$
F(v)=1_{q\mid v}I(v/q)z^{\Omega(v/q)}\quad(v\ge1),\qquad F(0)=0.
$$

这里及以下不可整除时直接取零。在带 $(n,N)=1,\ P^-(n)>Z,\ W<n<N$ 的粗 Vaughan 恒等式 $V=T_1-T_2+T_3$ 中，

$$
 T_1=M_z+O_{A,r}(xL^{-A}),\qquad T_2=O_{A,r}(xL^{-A}),\qquad
 M_z=\sum_{\substack{1\le m<(N-W)/q\\(m,N)=1}}
      \mathfrak S(Nqm) I(m)z^{\Omega(m)}. \tag{1}
$$

每个原分拆的底边盒 $W<d\le U\le2W,\ b_1<c\le b_2,\ W\le b_1\le b_2,\ Ub_2<N$ 的 $T_3$ 也为 $O_{A,r}(xL^{-A})$。本引理覆盖的是指定的三个输入。[原恒等式](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeIIZ.lean#L140-L175)

**证明。** 先核算普通素数分布的预算。对 $d\mid m$ 要求 $n=N-qm\equiv N\bmod qd$。即使 $\ell\mid d$ 也是乘积。$(d,N)=1$ 时，在任一前缀内，GRH 给冯·曼戈尔特和的主项为区间长度除以 $\varphi(qd)$，误差 $O(\sqrt N L^2)$（下文只需 $qd\le N$）。以总质量 $N/\varphi(q)\asymp x$ 归一，整除密度是 $g(d)=\varphi(q)/\varphi(qd)$。若 $(d,N)>1$，真素数端只能是 $N$ 的素因子，互素分拆已将这些位置去掉。因此对 $d\le D$ 逐模取绝对值的误差预算为 $O(D\sqrt N L^2)$。写 $t=\log q/L$，任一严格小于

$$
\frac{1/2-t}{1-t}
$$

的固定相对水平都留有幂次余量（若 $q\le N^\theta$ 取最坏的 $t=\theta<1/2$）。明确地，对每个 $\varepsilon>0$，$D\le N^{1/2-\varepsilon}/q$ 时这一总误差至多 $O(xN^{-\varepsilon}L^2)$。端点的对数须另扣。这是普通 I 型预算。复权 Vaughan 行还需下面的一维比较。[Ernvall-Hytönen–Palojärvi，GRH 下的进展和](https://www.ams.org/mcom/2022-91-335/S0025-5718-2022-03691-7/S0025-5718-2022-03691-7.pdf)

在 $T_1$ 写 $n=h c,\ h=d\le W$，系数为 $\mu(d)$，长变量另带 $\log c$。在 $T_2$ 写 $h=d b,\ d,b\le W$，系数为 $\mu(d)\Lambda(b)$。短变量均与 $N$ 互素且为 $Z$-粗数。长变量 $c$ 为粗数。令 $v=N-hc$。在 $(N,v)=1$ 的支撑上 $(N,c)=1$ 自动成立。若需一个长变量区间，就取其在 $v$ 轴上的**实端点**与 $W<N-v<N$ 的交，保留原来的开闭端。这在整除条件下与先取整完全相同。

对 $c$ 避开的小素数作有限容斥，除数记 $d_0$。只需取 $p\le Z,\ p\nmid N$。再把全部命中写成至多 $2^{3r}$ 个避开带并集的条件，对 $m$ 作第二次容斥，除数记 $f$。每次截在 $R=\lceil C\log L\rceil$ 个不同素数，边界用含 $R+1$ 个的除数指标和控制。两次依次展开，第一步的边界直接用另一原权模长至多一估计。写 $m=f u$ 后得到

$$
 D=h d_0,\qquad D\mid N-q f u,\qquad (u,N)=1,\qquad u\le x/f . \tag{2}
$$

若 $(D,q f)>1$ 则无解，因为 $(D,N)=1$。其余情形的解在一条单位类 $u\equiv N(q f)^{-1}\pmod D$，任一区间内的个数至多 $x/(D f)+1$。有 $\sum_{p\le Z}1/p=O(\log L)$，全部保留除数的倒数和为 $L^{O(1)}$，单个边界的倒数和至多 $(\sum 1/p)^{R+1}/(R+1)!$。选大 $C=C(A,r)$ 可令后者小于任意预定的 $L^{-B}$。各次容斥的除数都不超过 $Z^{R+1}=N^{o(1)}$。所有短变量组合至多 $2W^2$ 个，系数与长变量对数共花 $O(L^2)$，按 $1/h$ 加权的短变量和为 $L^{O(1)}$。所以两层截去的总误差为 $O_{A,r}(xL^{-A-2})+N^{1/20+o(1)}$。底边盒的短变量组合也满足这些界。

对 (2) 作特征正交。权分解为 $z^{\Omega(f)}z^{\Omega(u)}$。非主特征的归一化系数的绝对值之和至多 1。T19 的扭转和界对所有 $|z|=1$ 一致，分部求和允许 $1$ 或单调的 $\log((N-qfu)/h)$，再花 $O(L)$。对任意预先给的小 $\eta>0$，所有非主特征的总误差为

$$
\ll_{r,A,\eta} N^{1/20+O(\eta)+o(1)} x^{3/4}.
$$

这里模数、互素限制均为 $N^{O(1)}$，超短区间用两个前缀，前缀端点至多 $x/f$。$x\ge N^{1/2}$ 时，$1/20-(1/2)/4=-3/40$，故上式为 $o(xL^{-A})$。主特征给 $1_{(u,D)=1}/\varphi(D)$。把商侧的有限容斥还原，得到对每个 $v=qm$ 的 $1_{(v,D)=1}/\varphi(D)$ 乘原权。还原时 $(qf,D)>1$ 的项在主投影上也为零。还原的边界仍由上一段的倒数和控制，$D/\varphi(D)\ll L^{O(1)}$ 足以吸收。[T19 扭转估计 (1)](T19-character-sums.md)

下面逐个 $v$ 归并主特征。记 $M=Nv$，$E_Z(M)=\prod_{2<p\le Z,\,p\nmid M}(1-1/(p-1))$。由于 $h$ 粗，$(h,d_0)=1$，故 $1/\varphi(hd_0)=1/(\varphi(h)\varphi(d_0))$。长变量的容斥在主投影上给出 $E_Z(M)$，尾部用 $\sum_{p\le Z,\,p>2}1/(p-1)=O(\log L)$ 按同一阶乘界控制。乘上短变量的绝对和 $\sum |\mu(d)\Lambda(b)|/\varphi(db)\ll L^{O(1)}$ 后，误差每个 $v$ 为 $O(L^{-A-2})$。此处用 $db/\varphi(db)\ll L^{O(1)}$ 及调和和即可。

令 $S(X;M),H(X;M)$ 分别为 $d\le X,\ (d,M)=1,\ P^-(d)>Z$ 上 $\mu(d)/\varphi(d)$ 和 $-\mu(d)\log d/\varphi(d)$ 的和。K3 的粗 Möbius–totient 引理给出，对任意固定 $B$、$W\le X\le2W$、偶数 $2\le M\le N^3$ 一致有

$$
 S(X;M)\ll_B L^{-B},\qquad
 H(X;M)=\mathfrak S(M)/E_Z(M)+O_B((1+\mathfrak S(M))L^{-B}).
$$

其第一项误差含 $ZM^{1/10000}X^{-1/12}L^3$，第二项至多 $\exp(8L^{63/128}-cL^{65/128}+O(\log L))$，均有上述余量。$\mathfrak S(M)$ 与 $E_Z(M)^{-1}$ 至多为固定对数幂。于是 $T_1$ 的系数 $E_Z(M)(\log(N-v)S(W;M)+H(W;M))$ 为 $\mathfrak S(M)+O_A(L^{-A})$。[K3 粗和及误差](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/PrincipalRoughBounds.lean#L1022-L1034) · [逐点归并](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeIPrincipalZ.lean#L659-L687)

对 $T_2$，只有 $b=s^a,\ s>Z$ 为素数且 $(b,M)=1$ 有贡献。$\sum_d\mu(d)/\varphi(db)$ 的 $s\nmid d$ 部分是 $S(W;Ms)/\varphi(b)$。在 $s\mid d$ 部分写 $d=s d'$，平方自由性给 $(s,d')=1$ 和 $\varphi(db)=s\varphi(b)\varphi(d')$。该部分绝对值 $\ll L^{O(1)}/(Z\varphi(b))$。乘 $\Lambda(b)$ 对 $b$ 求和只花 $L^{O(1)}$。底边盒把 $\sum_{b\mid c,\,b>W}\Lambda(b)$ 写成 $\log c-\sum_{b\mid c,\,b\le W}\Lambda(b)$。固定 $v$ 后，$d$ 限于 $W<d\le U,\ b_1<(N-v)/d\le b_2$，是 $[W,2W]$ 中两个前缀的差（空区间贡献零）。对数项的两个 $H$ 主项相消。除数项同样对两个端点用刚才的 $s\nmid d$ 估计，$s\mid d$ 部分用绝对值。于是两者的系数都是 $O_A(L^{-A})$。改写底边时 $b\mid c$ 对应 $db\mid N-v$，长变量粗性在 $c/b$ 上筛，$b$ 本身已粗。全段或底边上支撑 $q\mid v$ 的正整数至多 $x$ 个，乘回 $F(v)$ 后得到 (1) 及底边界。所有误差的常数可在选择 $r,A$ 后固定。∎

在 (1) 中 $\mathfrak S(M)=2C_2\prod_{s\mid M,\,s>2}(s-1)/(s-2)$，$C_2=\prod_{s>2}(1-1/(s-1)^2)$，乘积下标均为素数。对 $e\ge1$，$\ell$ 的完整局部因子是 $(1-1/(\ell-1)^2)(\ell-1)/(\ell-2)=\ell/(\ell-1)$。若原来的 $\ell\mid m$，该因子已经在 $\mathfrak S(Nm)$ 里。若 $\ell\nmid m$，由 $\mathfrak S(Nm)$ 转过来只乘 $(\ell-1)/(\ell-2)$。普通进展的同一检验是 $g(\ell^a)=\ell^{-a}$。这里 $m$ 可以被 $\ell$ 整除，取整除幂 $q$ 时不附加精确赋值条件。
