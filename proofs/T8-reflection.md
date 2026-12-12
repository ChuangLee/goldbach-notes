# T8 的三个可检验命题

2026-12-08。以下证明只确认条件蕴含和无条件的初等限制。实现第二节的迹展开仍是[猜想]。符号和原文索引见 [T8 主文](../notes/11-missing-definition.md)。

## 1　同一个状态若能精确反射，必须区分所有正整数

**[本工程已证，证明在 proofs/]** 设 $D:\mathbb Z_{>0}\to S$ 和固定读出 $s$ 满足 $sD=\mu$ 或 $sD=\lambda$。对每个充分大的偶数 $H$ 有映射 $R_H$，对所有 $0<n<H$ 满足 $R_H D(n)=D(H-n)$。则 $D$ 单射。只要求 $R_H$ 在实际用到的像上有定义也足够。

设 $D(a)=D(a+d)$，$d>0$。选一个大偶数 $H>a+d$，先施 $R_H$ 再施 $R_{H+2k}$，任意 $k\ge0$ 都得 $D(a+2k)=D(a+d+2k)$。另对原等式施 $R_{2(a+d)+2k}$，在所有充分大的 $k$ 上得 $D(a+2d+2k)=D(a+d+2k)$。于是 $sD$ 在与 $a$ 同奇偶的尾部有周期 $2d$。令 $c=1$ 或 $2$ 与 $a$ 同奇偶，取不同的充分大奇素数 $u,v\equiv1\pmod{2d}$。Dirichlet 等差素数定理保证可取。$cu,cuv$ 在该尾部同余，均平方自由，$\mu$ 与 $\lambda$ 在两数上都反号，矛盾。故 $[1,X]$ 至少需要 $\lfloor X\rfloor$ 个不同状态。此结论约束的是状态识别数，程序、群律或公式的描述长度仍可能很短。

## 2　把一份迹展开送进 notes/08 式 (8)

**[本工程已证，证明在 proofs/]** 固定 $1/2<\beta<1$，$Q=N^\beta,L=\log N$，$q\le Q$ 只取与偶数 $N$ 互素的平方自由数。写 $B(v)=\Lambda(N-v)\mu(v)$，$1\le v<N$。设 $J_q=\lceil(N-1)/q\rceil$，$I_j=((j-1)q,jq]\cap[1,N-1]\cap\mathbb Z$。定义

$$
H_q(j)=\mathbf1_{jq<N} B(jq)-\frac1{\varphi(q)}\sum_{v\in I_j}B(v),\qquad 1\le j\le J_q.
$$

约定 $B(v)$ 在区间外为零。若有逐项恒等式 $H_q(j)=\sum_i a_{qi}t_{qi}(j)+e_q(j)$，其中每个已识别的 $t_{qi}$ 在 $[1,J_q]$ 内任一区间的和有已证上界 $M_{qi}$，则

$$
\sum_{q\le Q}^{*} E_q\le
\sum_q^{*}\left(\sum_i |a_{qi}| M_{qi}+\sum_{j=1}^{J_q}|e_q(j)|\right)
+O\!\left(L\sum_{q\le Q}(1+q/\varphi(q))\right). \tag{P}
$$

这里 $E_q$ 是原混合列的中心化最大前缀绝对值，星号含上述两个限制。事实上 $n\le y$ 等价于 $N-y\le v<N$。完整块给一段连续的 $j$，剩下至多一个部分块。其命中项质量至多 $L$，中心项质量至多 $Lq/\varphi(q)$。对任意前缀用三角不等式再合并各模即得 (P)。由 $q/\varphi(q)=\sum_{d\mid q}\mu^2(d)/\varphi(d)$ 及 $\sum_d\mu^2(d)/(d\varphi(d))<\infty$，末项为 $O(QL)=o(N/L)$。$q=1$ 的列恒为零。

例如 $M_{qi}=K_{qi}\sqrt{J_q}$。若 $\sum_i |a_{qi}|K_{qi}\ll N^\epsilon$ 对每列一致，$0\le\epsilon<(1-\beta)/2$，且 $\sum_q^*\|e_q\|_1=o(N/L)$，则第一部分 $\ll N^\epsilon(\sqrt{NQ}+Q)=o(N/L)$。一般只需 (P) 的总预算，个别坏模数可以更大。这样已得 (8)，与反射公式是否自治无关。

**[已知定理+出处]** 对接 Goldbach 时选 $1-\beta<\theta<1/2$，$D_0=\lfloor N^\theta\rfloor$。BV 管普通素数一侧，另一侧需要无模数终点 $F_N=\sum_{v<N} B(v)=o(N)$（或另作前件）。在 Huang–Li 大除数项令 $q=v/d$，必须保留 $q<v/D_0$。平方自由 $v$ 上 $\mu(d)=\mu(v)\mu(q)$，于是每列权是 $\log(q/v)$，端值及总变差各至多 $L$。Abel 求和给总余项 $\le 2L\sum^* E_q$。其余主项为 $\mathfrak S(N)(N-F_N)+o(N)$。因此 (P) 的预算推出 $\sum_{n<N}\Lambda(n)\Lambda(N-n)\sim\mathfrak S(N)N$。因偶数的 $\mathfrak S(N)$ 有正的绝对下界，且至少一项为真素数幂（指数 $\ge2$）的贡献 $O(\sqrt N L^2)$，每个充分大偶数有素数表示。这里引用工程已复核的三角截断修正。[Huang–Li §3](https://arxiv.org/pdf/2005.03811#page=11) · [本地式 (7)–(8)](../notes/08-mixed-level.md) · [R2 审稿及截断核算](../codex-tasks/R2-report.md)

**[本工程已证，证明在 proofs/] 直接推出 Goldbach 的较短模数区间。** 取实数 $D_0=\sqrt N/L^{11}$、$Q=N/D_0$、$H_1=L^7$。假定只到 $Q$ 的 $\sum^* E_q=o(N/L)$，仍给上述渐近式（保留 GRH 和 $F_N=o(N)$）。核算如下。

1. Huang–Li §3.1 式 (14)–(16) 的短除数项让 $h^2\mid v$，截去 $h>H_1$ 的成本 $O(NL^4/H_1)=o(N)$，这里用的是 $d\le D_0\le N$ 的上界。非单位项只涉及 $n=p^j,p\mid N$，即便逐对 $(h,d)$ 合计也至多 $O(D_0H_1L^3)=o(N)$。保留项有 $h\le H_1,d\le D_0$、权 $|\mu(h)\mu(d)\log d|\le L$，进展模 $[h^2,d]\le H_1^2 D_0<N$。Dirichlet GRH 逐对给 $O(\sqrt N L^2)$，端点改为 $N-1$ 同样适用。所以普通侧总误差 $O(H_1D_0\sqrt N L^3)=O(N/L)$。
2. 普通主项用原文引理 3 的证明，取其中 $A=3$。延长 $h$ 和的尾界可用 $d\le N$，保留的 $d$ 和由引理 2 控制。这里只需 $\log D_0\asymp L$，因为最终 $N^{1/3}\le D_0\le\sqrt N$，故得 $\mathfrak S(N)N+o(N)$，没有让固定 $\theta$ 的未知常数随 $N$ 漂移。
3. 大除数仍严格取 $q<v/D_0$。在 $v\ge N^{3/4}$ 有 $v/D_0\ge N^{1/4}$，所以引理 1 的对数误差一致，乘 $\log D_0$ 也可吸收。其余 $v$ 与拟减主项合计 $O(N^{3/4}L^3)$。混合列余项由式 (7) 界为 $2L\sum_{q<Q}^*E_q=o(N)$。据此得 $\mathfrak S(N)(N-F_N)+o(N)$。这个充分条件针对直接的 Goldbach 蕴含，不断言 $Q$ 达到任何固定的 $N^{1/2+\eta}$。[Huang–Li，引理 1–3 及式 (14)–(18)](https://arxiv.org/pdf/2005.03811#page=9) · [严格截断核算](../codex-tasks/R2-report.md)

**沿同一恒等式可再弱化。** 记 $b_N(n)=\Lambda(n)\mu(N-n)$，定义实数

$$
W_N=\sum_{\substack{q<N/D_0\\(q,N)=1}}\mu(q)
\sum_{1\le n<N-D_0q} b_N(n)\log\frac{q}{N-n}
\left(\mathbf1_{q\mid N-n}-\frac1{\varphi(q)}\right).
$$

这就是上述 Abel 估计取绝对值之前的带符号余项。因此卷积为 $\mathfrak S(N)(N-F_N)+W_N+o(N)$。若只求存在性，某个固定 $\eta>0$ 下的 $W_N\ge -(1-\eta)\mathfrak S(N)(N-F_N)$ 已够。它保留了真实除数系数和每列的截断。此陈述刻画该证明用掉的单侧精度，未证明这条不等式，也没有给出对所有可能路线的必要条件。

## 3　移动反射中一块已能算出的联合分解律

**[本工程已证，证明在 proofs/]** 取 $n$ 在 $1,\ldots,N-1$ 均匀。各从 $n,N-n$ 选取 $k,l$ 个有序、同侧两两不同的素因子。令其坐标为 $t_i=\log p_i/\log N$。固定 $k,l$，对支撑在 $t_i\ge a>0$、$\sum_i t_i\le1-\delta$（$\delta>0$）的紧支连续 $f$，联合阶乘矩测度在 $f$ 上趋于 $\int f(t)\prod_i dt_i/t_i$。这是对每个 $N\to\infty$ 的普通平均。

共同大素数必须整除 $N$，这样的 $p\ge N^a$ 至多 $1/a$ 个。对每个 $p$ 随机 $n$ 被其整除的概率 $O(N^{-a})$。每个整数能提供的合格标记数 $\le 1/a$，故删去跨侧重复标记总成本 $O_{a,k,l,f}(N^{-a})$。全部标记不同后，记左右乘积 $P,Q'$。CRT 给 $P\mid n,\ Q'\mid N-n$ 的概率 $1/(PQ')+O(1/N)$。每个总积 $m\le N^{1-\delta}$ 对应至多 $(k+l)!$ 个有序标记元组，故累计舍入误差 $O_{k,l,f}(N^{-\delta})$。在倒数乘积和中补回对角至多 $O((\sum_{p\ge N^a}p^{-2})(\sum_{N^a\le p\le N}p^{-1})^{k+l-2})=o(1)$（有两标记时才需此步）。对 $0<u<v\le1$，$\sum_{N^u<p\le N^v}p^{-1}\to\log(v/u)$。用矩形逼近 $f$ 得结论。宏观重数若要计入，任一侧存在 $p^2\mid n$ 或 $p^2\mid N-n$、$p\ge N^a$ 的概率 $O(\sum_{m\ge N^a}m^{-2})=o(1)$。极限密度与两个独立 $\mathrm{PD}(1)$ 过程在该区域的阶乘矩密度一致。[PD 的相关函数与支撑，Bharadwaj–Rodgers 引理 8](https://arxiv.org/abs/2402.11884)

**弱极限的精度。** 若给每个 $n$ 加上任意标记，再对 $n$ 非素的条件重新归一化，原经验测度与新经验测度的总变差至多 $\pi(N)/(N-1)=o(1)$。删除后的样本没有第一加数为素数的表示。这是两列测度的反例，证明有界观测的定性弱极限即便带精确符号也不能单独传递素数对事件的逐点正性。它没有篡改真实整数的素性。

## 附记　固定移位的函数域两点和

**[已知定理+出处] [依赖预印本: Gou–Wang–Xu 命题 7.3]** 对两个仿射多项式 $f_i=a_iw+b_i$，$\deg w<L$，原文 (7.10)–(7.11) 要求 $n_i=\deg b_i\ge\deg a_i+L$、$(a_1,a_2)=1$、$D=a_1b_2-a_2b_1\ne0$、$(a_1a_2,D)=1$。其 (7.19) 对 $(f_1f_2,D)=1$ 的和给 $10^{L+2(n_1+n_2)+\deg D+1}q^{3L/4+3}$。这里仅需奇 $q$。[命题 7.2–7.3](https://arxiv.org/html/2611.18825v1#S7.SS6)

对固定非零 $h$，$f$ 首一次数 $d>\deg h$。按首一 $g=(f,h)$ 分组。有平方因子的 $g$ 贡献为零，余下写 $f=gA$、$f+h=gB$、$B-A=H=h/g$。在 $(AB,H)=1$ 上还须强制 $A,B$ 与 $g$ 互素，然后 $\mu(f)\mu(f+h)=\mu(A)\mu(B)$。令 $S$ 为整除 $g$ 而不整除 $H$ 的有限素数集，$\mathbf1_S$ 表示全部因子均在 $S$ 的首一多项式的指示（包括 1）。由逐素 Euler 因子，$\mu(A)\mathbf1_{P\nmid A\ (P\in S)}=(\mu*\mathbf1_S)(A)$。两侧应用此式，写 $A=uC,B=vZ$，其中 $u,v$ 的全部因子在 $S$。非空项自动有 $(u,v)=1$，且 $vZ-uC=H$、$(CZ,H)=1$。

固定 $u,v$ 后，若有一组所需首一次数的解 $(b_1,b_2)$，全体解即 $C=vw+b_1,Z=uw+b_2$，并再取 $(CZ,H)=1$。这里 $L=d-\deg g-\deg(uv)$，因首项固定有 $\deg w<L$。若 $L\le0$ 至多一解，若 $L>0$，上述命题的行列式正是 $H$，且 $n_1+n_2\le2d$。于是每组均由 $10^{5d+O_h(1)}q^{3d/4+3}$ 控制。$g$ 的取法数依 $h$ 固定，$u,v$ 至多有 $d^{O_h(1)}$ 种。对 $q>10^{20}$，$10^5 q^{3/4}<q$，多项式因子可吸收到幂节省中。此推导的移位预先固定，未给随 $d$ 任意变动的 $h$ 一致常数。
