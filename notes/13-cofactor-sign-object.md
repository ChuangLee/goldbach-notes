# 13 · 模 3 余因子的符号对象

**单列验收仍开放。** 找到了两种逐项正确、能沿 $n\mapsto n+9$ 运算的对象。一种数循环置换的不动点，把问题化为普通素数在等差数列上的和。短除数 $d\le N^{2/5}$ 的全部前缀可独立估到 $O_\epsilon(N^{9/10+\epsilon})$，剩下一个写得出系数的长除数和。另一种数二次型约化域边界上的歧义类，它的个数模 3 正好留下因子奇偶。后者有加法更新，但对这个模 3 读出加素数权的估计仍缺。B7 给恒定线性推进的维数下界。以下依工程章程使用 RH 与 Dirichlet GRH，新推导附证明草稿，待独立审稿。[推导与量词](../proofs/T10-cofactor.md) · [可复算实验](../experiments/T10-cofactor/RESULTS.md)

经典输入按 [已知定理+出处] 引用。(2)–(5)、除数链置换、B7 与命题 H 均给了推导，项目分级暂列 [猜想]（证明草稿）。其中 (2)、(3)、(5) 是可逐项核对的恒等式。(4) 是仅覆盖短除数的估计。长除数的小 $o$ 界另标 [猜想]，目前缺证明。

## 1　基线已包括最大前缀

设 $N$ 为偶数，$3\nmid N$，$L=\log N$，$0\le y<N$。写 $v=N-n$，$j=v_3(v)$，$\kappa=v/3^j$，$\Lambda$ 包括真素数幂。下文在 $j\ge2$ 时整项取零。在其余两个分支上 $n\mapsto n+9$ 把 $\kappa$ 分别送到 $\kappa-9,\kappa-3$。步长 9 会改变奇偶性，若只看奇数输入，可隔一步取 $+18$。端点 $n=N$ 始终排除。由 $3\parallel v$ 时 $\mu(v)=-\mu(\kappa)$ 得到逐项式
$$
\Delta_3(y)=\sum_{n\le y}\Lambda(n)\mu(v)({\bf1}_{3\mid v}-1/2)
=-\tfrac12\sum_{n\le y}\Lambda(n){\bf1}_{9\nmid v}\mu(\kappa). \tag{1}
$$
只用 $v\bmod9$，把活跃余因子的符号都填 $+1$，端点主项为 $-5N/12$。这是六个素数单位类中五个活跃类的质量。[T8 §6](11-missing-definition.md)

| 分级与输入 | 对每个大目标、固定 $q=3$ 的结论 |
|---|---|
| [已知定理+出处] 工程所采 CK 的无模终定理及 dyadic 引理 | 给无模终点及 $\max_y\lvert F_N(y)\rvert=o(N)$。$E_1=0$ 恒等成立。处理 $S_3$ 要把 $3\mid v$ 放进证明。 |
| [猜想]（已有工程组装草稿）T5 §2 只用 CK 的原有能量、GRH 与上界筛 | 固定模数的 $E_3=\max_y\lvert S_3(y)-F_N(y)/2\rvert=o(N)$。先固定两端截去的比例，再放开。 |
| [依赖预印本: Lin《Quantitative Reflected Binary Chowla》、Karalis–Cleveland K2] 按 T5 式 (1) 的带模数组装 | 取 $\mathcal D=\{3\}$，对每个固定 $\eta>0$ 有 $E_3\ll_\eta (N/2)L^{-1/2+\eta}+O_A(NL^{-A})$。定量平方和用 Lin 命题 2.5，少标记商用上界筛，中心项用 Lin 定理 1.2。单模数结论出自这次组装。 |

可直接把单列缺口记为**临界额外指数 $1/2$**。从所列上界出发，对固定 $\eta$ 要再除以 $L^{1/2+\eta}g(N)$，其中 $g(N)\to\infty$。例如新界 $O(NL^{-1-\delta})$、任意固定 $\delta>0$ 即过关。恰好 $O(N/L)$ 还须一个趋零因子。现有界已经在 $y$ 上取了最大值。若单独改进 T5 的中心区间论证，两端原来各长 $N/L$，用 Brun–Titchmarsh 只付到 $O(N/L)$，仍须缩短截尾或控制端段的有符号贡献。T5 式 (8) 要把许多 $q$ 的 $E_q$ 累加，式 (10) 又把 $\mu(\kappa)\log\kappa$ 与中心项放在同一带符号和里，二者的预算不应摊给这一列。即使本列过关，仍需处理增长的模数族。[T5 §2、式 (8)(10)](08-mixed-level.md) · [原有输入的审稿](../codex-tasks/R2-report.md) · [Lin 原稿](https://doi.org/10.5281/zenodo.24635813) · [CK 的固定版本](https://github.com/Goldbach-Proofs/binary-goldbach-chowla/tree/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3)

## 2　把余因子放进同一族循环置换

**定义。** $C_m$ 是 $\mathbb C[\mathbb Z/m]$ 上的平移 $x\mapsto x+1$，置 $P_m(v)=m^{-1}\operatorname{Tr}(C_m^v)={\bf1}_{m\mid v}$。取 $b=\mu*\mu$（Dirichlet 卷积），各素数处的局部生成多项式是 $(1-z)^2$。换言之，$b(1)=1$，$b(p)=-2$，$b(p^2)=1$，高次幂取零，互素时相乘。系数可在知道上界 $X$ 后一次按素数生成，与目标、前缀和素数样本无关。截断为 $d\le X$ 是因为只需处理 $v\le X$。

**运算律。** 每个 $C_m^v$ 同时乘 $C_m^{-9}$ 即推进一格。状态可以只存各 $v\bmod m$。这里 $m=d$ 或 $9d$，$3\nmid d$，整条轨道共用同一批算子。CRT 使 $P_{9d}=P_9 P_d$。直接取全部正则表示的直和需要 $\sum_{3\nmid d,\,b(d)\ne0,\,d\le X}10d\asymp X^2$ 维，下界只须计入与 3 互素的平方自由 $d$。各步都不必逐个分解新的 $N-n$。

**迹恒等式。** $1*b=\mu$，而 $3\nmid d$ 时 $d\mid v$ 等价于 $d\mid\kappa$。由此得到
$$
{\bf1}_{9\nmid v}\mu(\kappa)
=\sum_{\substack{d\le X\\3\nmid d}}b(d)\big(P_d(v)-P_{9d}(v)\big). \tag{2}
$$
定义 $\psi(y;m,N)=\sum_{n\le y,\ n\equiv N\bmod m}\Lambda(n)$。把 (2) 代入 (1)，得
$$
-2\Delta_3(y)=\sum_{\substack{d<N\\3\nmid d}}b(d)
\big(\psi(y;d,N)-\psi(y;9d,N)\big). \tag{3}
$$
原子的独立来源是有限循环群的正则表示，素数抽样后各原子是已有显式公式的普通进展。直接套逐模误差并累加到 $N$ 会超支。与经典有限 Ramanujan 展开相同，有限区间的逐项完备性本身很便宜。[有限 Ramanujan 展开的文献](https://arxiv.org/abs/1612.03136) · [符号及截断的直接验证](../proofs/T10-cofactor.md)

**[猜想]（命题 P 的证明草稿）短除数的独立估计。** $D=\lfloor N^{2/5}\rfloor$，按 (3) 右侧定义 $T_{\le D},T_{>D}$，保留 $-2$ 的归一化。则
$$
\max_y |T_{\le D}(y)|\ll_\epsilon N^{9/10+\epsilon}. \tag{4}
$$
互素模数对的主项为 $5y/(6\varphi(d))$，逐模 GRH 误差总共 $O(D\sqrt N L^3)$。主项系数 $\sum_{d\le D,(d,3N)=1}b(d)/\varphi(d)\ll_\eta N^\eta D^{-1/4+\eta}$。这用 RH 的 Mertens 界、一次双曲线分拆，以及 $\zeta(s)^{-2}$ 在 $s=1$ 的零点处理，各 $p\mid3N$ 的代价已计入 $N^\eta$。(4) 是对其中一部分的幂节省，依赖普通素数进展，独立于 CK。[命题 P 证明](../proofs/T10-cofactor.md) · [GRH 进展显式公式](https://arxiv.org/abs/2003.01925)

**[猜想] 需要的新估计**是 $\max_{y<N}|T_{>D}(y)|=o(N/L)$。据 (3)(4)，这与本题验收等价。$d>N/2$ 的项只能在 $v=d$ 命中，其中所有素数 $d$ 的部分已经是 $-2\sum_{d>N/2,\ d<N,\ d\ {
m prime},\ N-d\le y}\Lambda(N-d)$（$N$ 充分大）。它含真实的素数补数，预期量级为 $N/L$，必须保留与其他项的抵消。把所有长项取绝对值或引用 $q=1$ CK 的终点都未给这个估计。此处取得的进展是短除数的解析界及长项的精确位置。

## 3　二次型的歧义类给出另一个全列迹

**[已知定理+出处] 读出。** 在 $9\nmid v$ 的分支，若 $4\mid\kappa$ 则符号为零。否则写 $\kappa=2^t u$，$t=0,1$，$u$ 奇。先令 $u$ 平方自由，取 $m=\gamma u$，$u\equiv3\pmod4$ 时 $\gamma=1$，$u\equiv1\pmod4$ 时 $\gamma=4$。令 $C=\operatorname{Cl}(-m)$ 为基本判别式 $-m$ 的类群，$\iota$ 是取逆。其置换表示的固定点迹是
$$
A(m)=\operatorname{Tr}(\iota\mid\mathbb C[C])=|C[2]|=2^{\omega(u)-{\bf1}_{u\equiv3\ (4)}}.
$$
属理论给最后一式，$u=1$ 取 $A(4)=1$。设 $\rho(z)$ 为模 3 的居中代表 $0,1,-1$。因为 $2\equiv-1\pmod3$，$\mu(\kappa)=(-1)^{t+{\bf1}_{u\equiv3\ (4)}}\rho(A(m))$。这里用到了歧义类的**个数**，无需求离散对数或完整类群的阶。[Stevenhagen 定理 2.1](https://arxiv.org/pdf/1806.06250#page=3)

**运算律。** 固定 $X\ge N-1$，一次生成所有满足 $3a^2\le4X$、$0\le b\le a\le c$、$0<4ac-b^2\le4X$，且 $b=0$、$b=a$、$a=c$ 至少一条成立的三元组，每个三元组仅留一次。记这族为 $\mathcal B_X$。约化正定型的逆把中项 $b$ 换成 $-b$。在标准约化域内部两者相等只可能 $b=0$，两条边界 $|b|=a$、$a=c$ 则按 $b\ge0$ 取唯一代表。基本判别式上的型自动本原。因此 $A_X(m)=\#\{(a,b,c)\in\mathcal B_X:4ac-b^2=m\}$ 在需要的基本判别式上正好是 $A(m)$。在其余 $m$ 上也用同一定义给一个整数，随后乘平方自由指示。[二次型约化与类数](https://fsw01.bcc.cuny.edu/cormac.osullivan/Research/topographs-revised.pdf) · [属理论与歧义理想类](https://arxiv.org/pdf/1806.06250#page=4)

在这族上取对角算子 $U_{abc,abc}=e((4ac-b^2)/M)$，$e(x)=\exp(2\pi i x)$，$M=4X+1$（整数 $X$）。Fourier 反演给出真正来自型的迹
$$
 A_X(m)=M^{-1}\sum_{l=0}^{M-1}e(-lm/M)\operatorname{Tr}(U^l).
$$
为各固定 $j,t\in\{0,1\}$、$\gamma\in\{1,4\}$ 存相位 $e(-l\gamma v/(M3^j2^t))$。每次 $n\gets n+9$ 乘以已知常数 $e(9l\gamma/(M3^j2^t))$，在 $v\bmod72$ 选择活跃分支。也可在模 72 的八条交错子列各次推进 72。平方自由位用 $\sum_{d^2\mid u}\mu(d)$，各整除位也随剩余类更新。这是对整个有限范围通用的构造，$U$ 的生成只用格点和判别式。

**全列迹与所需估计。** $B$ 为 $9\nmid v$ 且 $4\nmid v$ 的位置，$\sigma=(-1)^{t+{\bf1}_{u\equiv3\ (4)}}$。有
$$
-2\Delta_3(y)=\sum_{\substack{n\le y\\n\in B}}\Lambda(n)\sigma\,\mu^2(u)\,
\frac{e(A_X(\gamma u)/3)-e(-A_X(\gamma u)/3)}{i\sqrt3}. \tag{5}
$$
外层是循环群 $C_3$ 的两个一维特征之差。平方自由筛可截在 $d\le L^3$，统一绝对代价至多 $O(L\sum_{L^3<d\le\sqrt N}(N/d^2+1))=O(N/L^2+\sqrt N L)$，因为 $d^2\mid u$ 必有 $d^2\mid v$、$|\rho|\le1$。边界型族本身有 $O(X\log(2X))$ 个元素，前两条边对每个 $a$ 有 $O(X/a+1)$ 个 $c$，第三条边合计 $O(X)$。这把预算集中到计数后的模 3 操作。

**[猜想]** 若对有限个活跃剩余类各自有 $\max_y|\sum_{n\le y}\Lambda(n)\mu^2(u)\operatorname{Im}e(A_X(\gamma u)/3)|=o(N/L)$（和只取该类），则 (5) 过关。必要且充分的是这些类带 $\sigma$ 的合计满足同阶界。平方自由时复特征实部恒为 $-1/2$，直接要求未中心化复和的模很小会误估主项。内层 Fourier 迹已给出运算律，外层指数的谱权重及它对素数的相关仍未知。展开 $e(A_X/3)=\prod_{(a,b,c)\in\mathcal B_X}e({\bf1}_{4ac-b^2=m}/3)$ 虽逐项正确，却须支付相交模式的成本。直接以 $A_X$ 的秩或导子作界也没有 (5) 的精度。

## 4　其他读出及逐个断点

### 4.1　Leibniz 与 Buium

**[已知定理+出处]** $D(p)=1$、$D(xy)=xD(y)+yD(x)$ 给 $D(u)=\sum_{p\mid u}v_p(u)u/p$。奇 $u$ 时 $D(u)\equiv\Omega(u)\pmod2$。对一般 $k=2^t u$，$\lambda(k)=(-1)^{t+D(u)}$，$\mu(k)={\bf1}_{(k,D(k))=1}\lambda(k)$，包括 $k=1$。Buium 的整数喷射 $\delta_p(x)=(x-x^p)/p$ 有逐步公式
$$
\delta_p(x-h)=\delta_p(x)+\delta_p(-h)+(x^p+(-h)^p-(x-h)^p)/p .
$$
$h=9$ 或 $3$ 均可代入。有限阶与定精度的喷射只依赖固定模数。对这个模数加上 72 取公倍数 $M$，取互异素数 $r,s\equiv1\pmod M$，$r,rs$ 的喷射完全相同而符号相反。若把真实 $D$ 也存入，当前导数相等仍会分叉。例如 $37,73\equiv1\pmod{36}$，均有 $D=1$，连 $\delta_2\bmod2,\delta_3\bmod3$ 都相同。减 18 后 $19$ 与 $55=5\cdot11$ 的符号相反。这里只反驳这组输入。对任意精度、任意非线性状态的计算时间没有这种结论。[算术导数](https://cs.uwaterloo.ca/journals/JIS/VOL6/Ufnarovski/ufnarovski.pdf) · [Buium 的整数微分](https://arxiv.org/abs/1308.5194) · [T8 §3](11-missing-definition.md)

### 4.2　类数、Jacobi 和及更深的 2 进位

**[已知定理+出处]** 对基本 $D=-m<-4$，$h(D)=-m^{-1}\sum_{a=1}^m a\chi_D(a)$，$\chi_D=(D/\cdot)$。当 $m=u\equiv3\pmod4$ 时可直接用 Jacobi 符号 $(a/u)$。这也可由 $L(0,\chi_D)=2h(D)/w_D$ 与一阶广义 Bernoulli 数公式推出，此处单位数 $w_D=2$。另一条加法来源是 $r_3(u)=[q^u]\theta^3=12(H(4u)-2H(u))$，$H$ 用 $H(3)=1/3,H(4)=1/2$ 的 Hurwitz 归一化。对奇平方自由 $u>3$，$u\equiv1,5\pmod8$ 时 $r_3=12h(-4u)$，余 3 时 $r_3=24h(-u)$，余 7 时 $r_3=0$。固定 $a$ 的 $(a/u)$ 可由互反律沿同余类更新，但分子及求和上限一直到 $u$。三平方给出同一格中的球壳计数，下一格的表示数可由新球壳计出。两种公式都给了 $h$ 的独立来源。[Dirichlet 类数公式的有限和](https://doi.org/10.3934/era.2021065) · [Duke–İmamoğlu–Tóth 的式 (2.2)–(2.5) 及 Gauss 公式](https://www.math.ucla.edu/~wdduke/preprints/real.pdf#page=3)

**[已知定理+出处]** 写 $D=\prod_{i=1}^{s}d_i$ 为素判别式积，$p_i$ 为相应分歧素数。$r_2=s-1$，$r_4=s-1-\operatorname{rank}_{\mathbb F_2}R$。取 $R_{ij}$（$i\ne j$）为 $(d_i/p_j)$ 的加性符号，$p_j=2$ 用 Kronecker，取对角使每**列**和为零。$r_{2^i}=\dim_{\mathbb F_2}(2^{i-1}C/2^iC)$，故 $v_2(h)=\sum_{i\ge1}r_{2^i}$。Rédei 三元符号在可容许分解上提供下一层 $r_8$ 的配对。已知整除判别的适用域很具体。[Stevenhagen §§2–5](https://arxiv.org/pdf/1806.06250#page=5)

| 判别族 | 可实际运算的判据 |
|---|---|
| 奇素数 $p$，$h=h(\mathbb Q(\sqrt{-p}))$ | $4\mid h\iff p\equiv1\pmod8$。$8\mid h\iff p=x^2+32y^2$。在 $p\equiv1\pmod8$ 上，取 $i_p^2=-1\pmod p$，Rédei 符号 $[-1,2,p]$ 的乘法写法为 $((1+i_p)/p)$，值 $+1$ 正对应 $8\mid h$。两根给同一值。 |
| $p=a^2+c^4$ 已知为素数，$c$ 偶 | Milović 定理 1 给真正的模 16 结果。$c\equiv0\ (4)$ 时，$a\equiv\pm1,\pm7\ (16)$ 两种情形分别给 $h\equiv0,8\ (16)$。$c\equiv2\ (4)$ 时，$a\equiv\pm3,\pm5\ (16)$ 分别给 $0,8$。只在所列支上使用。 |

这里的 $4,8$ 判据检验整除性，一般 $h\bmod16$ 的非零奇部还要另算。输入素判别式、求 Legendre 矩阵或选择可容许的 Rédei 分解，均使用随 $u$ 改变的分歧数据。固定域给素数的 Chebotarev 分裂规律也可用于上表的某些素数族，但该族已先假设 $p$ 是素数。[Rédei 符号的具体域及式 (29)](https://arxiv.org/pdf/1806.06250#page=12) · [Milović 定理 1，含早期的模 4、8 判据](https://arxiv.org/pdf/1502.00541#page=2)

**[已证伪] 只用 $h\bmod16$ 加 $u\bmod72$ 就能读出 $\mu(u)$。** $65=5\cdot13$ 和 $137$ 均余 65，其 $h(-260)=h(-548)=8$，连 $r_3$ 都同为 96，$\mu$ 却为 $+1,-1$。歧义类个数分别是 4 与 2。对任意固定 $k,M$，取足够多互异的 $1\bmod 24M$ 大素数之积，再乘同类的新素数，两个平方自由数的 $r_2$ 都至少 $k$，从而 $h\bmod 2^k$ 都为零。这也排除任意固定精度加固定剩余类的同类读出。[独立类群计算](../experiments/T10-cofactor/checks.json)

### 4.3　哪些半整权系数能检出素数

**[已知定理+出处]** 固定级、通常 theta 乘子、在各尖点全纯的标量权 $1/2$ 形式由有限个一元 theta 级数张成，支撑在有限个 $t m^2$ 上。对直接以 $u$ 为下标的有限套这类形式，在这些平方类外的素数和合数处系数都为零。经典三平方的**权 $3/2$** 却给出一个精确的正例。在已知平方自由、$u>3$、$u\equiv3\pmod8$ 上，
$$
u\text{ 是素数}\quad\Longleftrightarrow\quad h(-u)\text{ 奇}
\quad\Longleftrightarrow\quad [q^u]\theta^3\equiv8\pmod{16}.
$$
第一步由 $r_2=\omega(u)-1$。在余 7 支，$H(u)$ 对基本判别式等于 $h(-u)$，同样以奇性检素，但 $\theta^3$ 在此支恒零。[Serre–Stark 定理 A](https://doi.org/10.1007/BFb0065296) · [Gauss 三平方公式](https://www.math.ucla.edu/~wdduke/preprints/real.pdf#page=3)

**[已知定理+出处]** Cohen–Eisenstein 的 $H(r,n)$ 在 $r\ge2$ 产生权 $r+1/2$ 的全纯形式，含基本判别式的 $L(1-r,\chi_D)$ 和平方除数校正。权 $3/2$ 的类数级数取 $r=1$，Zagier 的非全纯补全给调和 Maass 形式。其平方指标递推为 $H(\ell^2m)+(\frac{-m}{\ell})H(m)+\ell H(m/\ell^2)=(1+\ell)H(m)$，$\ell$ 奇素数，非整下标取零。这说明哪些指标间有现成操作。[Cohen 的原文](https://geodesic.mathdoc.fr/item/MAN_1975__217_162779/) · [Zagier 的类数级数](https://doi.org/10.1007/BFb0065299) · [Chen–Garvan 引理 2.4](https://arxiv.org/pdf/2010.14315#page=7)

**[已知定理+出处]** Ramanujan 二阶 mock theta 函数 $A(q)$，记 $a_A(k)=[q^k]A$。Chen–Garvan 证明 $a_A(k)\equiv(-1)^{k+1}H(8k-1)\pmod4$。其奇系数恰对应 $8k-1=p^{4b+1}m^2$、$(p,m)=1$。因此在平方自由的余 7 支精确判素。若省去平方自由位，$175=7\cdot5^2$ 也通过。模 4 余 2 还检出两个指数为 $1\bmod4$ 的不同素因子、彼此 Legendre 符号 $-1$、再乘互素平方的情形。此处的平方因子可含其他任意偶次幂。[Chen–Garvan 引理 3.1、定理 3.2](https://arxiv.org/pdf/2010.14315#page=10)

**[猜想]（命题 H 的证明草稿）无平方自由掩码时还有一般反例。** 对固定有限的模 $2^k$ Hecke 模族，若奇好素数 $\ell$ 的 $T(\ell^2)$ 保持整格且末项系数为单位，$a(s\ell^{2j})$ 在有限模中会回到 $a(s)$。取 $s\ne\ell$ 为素数，并令回返指数同时保持给定的 $u\bmod M$，便有一个合数与素数的全部读数相同。比如 $H(19)=1,H(19\cdot17^2)=17$。这个反例针对直接下标及指定 Hecke 模，平方自由切片和一般 mock 形式仍须逐个研究。[命题 H 的可逆递推证明](../proofs/T10-cofactor.md)

**反射的断点。** 对合适的权 $k+1/2$ 尖形式 $f$，固定平方自由 $t$ 的 Shimura 提升把系数 $a_f(t m^2)$ 通过除数卷积送到整权 Fourier 系数，$T(\ell^2)$ 对应整权 $T(\ell)$。反射 $u=N-p$ 在不同平方类间走动，$t$ 经常就是 $u$ 本身。模 $2^k$ 的剩余类指示还须对 $e(j a_f(u)/2^k)$ 求和。线性系数均值或 Hecke 算子的迹并不提供这一非线性素数权估计。即便在余 3 支，把上述系数同余插入 $\sum_p\log p$ 已经是在数该支上的真素数补数。也仍需覆盖带三个以上素因子的 $\mu$ 符号。[Shimura 原文](https://doi.org/10.2307/1970831)

### 4.4　自然置换确实能读出 Liouville 符号

**[已知定理+出处]** 对奇 $k$ 和 $(g,k)=1$，Zolotarev–Frobenius 定理给 $x\mapsto gx$ 在**全部** $\mathbb Z/k$ 上的符号 $(g/k)$。限制到单位群时所有轮换长都是 $o=\operatorname{ord}_k(g)$，符号变成 $(-1)^{\varphi(k)-\varphi(k)/o}$。例如 $k=9,g=2$，两者分别为 $+1,-1$。固定有限组非零底数，取素数 $p\equiv1$ 模所有相应二次特征的导子的公倍数，各 Jacobi 读数全正，$\lambda(p)=-1$。固定整扩张的 Frobenius 置换也在完全分裂素数处全为恒等。正整数 $k>1$ 的固定幂映射 $x\mapsto x^k$ 在 $p\equiv1\pmod k$ 的单位群上有非平凡核。平方函数图在奇模单位群上的核大小为 $2^{\omega(u)}$，这里可再次模 3 并加平方自由位，但取核仍需处理变模数。[Zolotarev–Frobenius 的置换定理](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/6FD466B76FB0EF21D17CC5BF9AD00681/S000497271900073Xa.pdf/applications-of-lerchs-theorem-to-permutations-of-quadratic-residues.pdf) · [固定数域的适用边界](11-missing-definition.md)

**构造。** 在 $u$ 的正除数格内，非底且不能写成两个严格较小元之并的元素是 $p,p^2,\ldots,p^e$。给每条这样的极大链添一份底点 $1_p$，在
$$
1_p\longmapsto p\longmapsto p^2\longmapsto\cdots\longmapsto p^e\longmapsto1_p
$$
上旋转，取所有链的不交并为 $\pi_u$。这是内蕴于无标号格的有限置换，等长链互换不影响其共轭类。$u=1$ 用空置换。其轮换型为各 $e+1$，所以 $\operatorname{sgn}(\pi_u)=\prod_{p^e\parallel u}(-1)^e=\lambda(u)$。所有轮换长度至多 2 时取此符号，否则取零，恰为 $\mu(u)$。例如 $175$ 的轮换长度为 $3,2$，给 $\lambda=-1,\mu=0$。这是对置换存在性问题的肯定答案。[除数格结构及原子链](11-missing-definition.md)

**变化及成本。** 在有限范围内可为每个 $p^i\le X$ 存 $\kappa\bmod p^i$，每步减 $9/3^j$，数零余数就给各链长度，整个过程可流式推进。若只保留轮换型，$37,73$ 原来都只是一个 2-轮换，减 18 后变为一个与两个 2-轮换。另一条现成的线性迹是本原 $u$ 次单位根的和 $\operatorname{Tr}_{\mathbb Q(\zeta_u)/\mathbb Q}\zeta_u=c_u(1)=\mu(u)$（$u=1$ 单列取 1）。直接使用时导子随 $u$ 改变。§2 把随输入改群的困难转为在固定循环群族上支付长除数的费用。[Ramanujan 和的本原根及除数公式](https://arxiv.org/abs/1002.3221)

## 5　障碍 B7 的精确范围

**[猜想]（B7，附证明草稿）** 取 $s_j=\mu(a+18j)$ 或 $\lambda(a+18j)$，$(a,18)=1$ 且 $1\le a\le18$。容许对每个目标和长度 $m$ 重选初态、$r$ 维复矩阵 $T$、线性读出 $\ell$。若在 $0\le j\le2m-2$ 上以 $g_j=\ell(T^jx)$ 逐项读出，甚至只要求 $\sum_j|s_j-g_j|^2=o(m)$，则
$$
r\gg_{A}(\log m)^A\quad(\text{每个固定 }A>0),\qquad
r\gg_\epsilon m^{1/2-\epsilon}\quad(\text{Dirichlet GRH}).
$$
同样适用于 $\operatorname{Tr}(B T^j)$ 与有限个这类迹的直和。实质是 Hankel 矩阵 $H_{ik}=s_{i+k}$ 的平方总能量 $\gg m^2$。其算子范数由 $\sup_\alpha|\sum s_j e(j\alpha)|$ 控制，Davenport 给任意对数幂节省，Baker–Harman 在 GRH 下给 $O_\eta(m^{3/4+\eta})$。小均方误差容许损失 $o(m^2)$ 能量，秩 $r$ 的模型至多捕获 $r\|H\|_{\rm op}^2$。若用纯频率积分 $g_j=\int e(j\theta)d\nu_m$，与 $s_j$ 内积还给 $\|\nu_m\|_{\rm TV}\gg_\epsilon m^{1/4-\epsilon}$。[B7 的证明及频率版本](../proofs/T10-cofactor.md) · [Davenport](https://doi.org/10.1093/qmath/os-8.1.313) · [Baker–Harman](https://doi.org/10.1112/jlms/s2-43.2.193)

$N\equiv1,2\pmod3$ 分别取 $a=5,1$，$m=\lfloor N/40\rfloor$，$n=N-a-18j$ 始终为与 6 互素的正整数。这就是本列中 $v_3(v)=0$ 的一条真实候选进展。只用一个 $N$，沿步长 9 的同一线性转移走两步即可应用 B7。T8 的反射单射命题要求同时处理许多目标，结论是状态要区分整数。这里即使逐目标改选矩阵、容许复数状态和小均方损失，也有定量的线性维数下界。

B7 的假设覆盖整条候选进展。只在 $n$ 为素数或素数幂时正确、只控制 $\Lambda$ 加权的前缀、逐步更换矩阵、非线性解码，均留有空间。维数下界也没有推出时间下界或全体迹估计不可能。§2 和 §3 已给出两种免于逐个重新分解 $N-n$ 的精确算法，真正未付清的是求和成本。

## 6　逐项过孪生、假素数和稀释三问

这里孪生版取 $v=n+2$，按 (1) 的同一局部因子测一列。Liouville 假权指支撑在 $\lambda(n)=+1$ 的外权，若需冒充某组 I 型信息，还须逐项满足该组输入。Droll 的正式结论及其具体构造按工程引用。[障碍地图](01-landscape.md) · [T9 §4.1–4.2](12-wild-proofs-atlas.md)

| 对象 | 孪生 $v=n+2$ | Liouville 假素数 | Droll 稀释权 |
|---|---|---|---|
| Leibniz 读出与 Buium 喷射 | 同一加法公式处理 $+2$，末端的 $D(n+2)$ 奇偶仍要在真素数上估。 | 真实导数能揭示假支撑的偶 $\Omega$，有限喷射可给真假同值。只测补数不认证第一端。 | 删点不改变保留点的导数。如果导数只在补数侧进入混合和，仍只有单边控制。 |
| 歧义类迹 (5) | $u$ 改从 $n+2$ 取得，边界型普适。需重新证明沿该族的模 3 质量差。 | 偶 $\Omega$ 合数与素数可由精确两端分解区别。外权放在偶 $\Omega$ 上，(5) 仍逐项成立，解析前件需另验。 | 第一端改 $w$ 仍是同一个补数迹。歧义类固定点无从决定相伴真素数是否已被删除。 |
| $h\bmod2^k$、Rédei、$\theta^3,H,A$ | 在已知平方自由与指定余类上可精确检测 $n+2$ 为素数，这就给真正的孪生计数子问题。 | 在可判素的支上，偶 $\Omega$ 合数过不了判素条件。若漏掉平方自由位，mock 读数也会收进 $175$ 之类的合数。 | 在能判素的支上，换一端数的是 $w(n){\bf1}_{\mathbb P}(N-n)$。判素不能恢复第二端的稀释支撑。 |
| Zolotarev、幂映射、除数链置换及本原根迹 | 固定底数能沿同余类推进。正确的链置换或本原根仍须估变动 $n+2$ 的分解。 | 固定 Jacobi 可在真素数处取 $+1$。链置换的符号读全 $\lambda$，但 $\lambda=-1$ 也含三素因子数。 | 不论哪些第一端被删，所造置换仍描述原始整数。用第二端置换推不出 $w(N-n)>0$。 |
| 循环置换的除数迹 (2)(3) | $d\mid n+2$ 给普通进展 $n\equiv-2\bmod d$。最大除数仍可等于素数 $n+2$，反射长项的估计不能自动移来。 | 对任何外权 (2) 都逐项正确。能匹配短进展的假权可通过相应短项测试，长项新输入尚待建立。 | 普通短进展可通过一端稀释。即使整列精度过关，结果也转移给下述删端构造。 |

**[依赖预印本: Droll 稀释定理]** 对其实际构造，$g=w_N-\Lambda_1$ 只改变互为真素数伴侣的端点，$\Lambda_1(p)=\log p$，其余处为零。$\max_y|\sum_{n\le y}g(n)|\le7L$，$|g(n)|\le L$，两端同稀释的自卷积为零。在支撑上 $\mu(v)=-1$，$3\mid v$ 当且仅当 $v=3$，从而对每个前缀有
$$
\Delta_3^{w}(y)-\Delta_3^{\Lambda_1}(y)
=\tfrac12\sum_{n\le y}g(n)-{\bf1}_{1\le N-3\le y}g(N-3).
$$
变化至多 $9L/2$。从 $\Lambda_1$ 换回 $\Lambda$ 另花 $O(\sqrt N L^2)$，仍为 $o(N/L)$。所以单列的目标本身也通过此稀释，不能单独推出素数对。T5 的 Goldbach 接口还用第二端真实的 $\Lambda(v)=-\sum_{d\mid v}\mu(d)\log d$，该式只会重建真实权。[Droll 原文 §10](https://doi.org/10.5281/zenodo.24664004) · [T5 对具体支撑的核对](08-mixed-level.md)

## 7　数值裁决

**[数值证据]** 对全部 $1\le v\le10^7$，逐项比较了 (1) 的原始中心化系数、(2) 的循环迹和、(5) 的歧义类读出，整数失配均为零。另在同一范围的每个整数核对了算术导数和链置换的 $\lambda,\mu$。前缀单独取 11 个 $N$，遍历所有 $0\le y<N$，含两种非零模 3 类和多小素因子目标。以下短项、长项均已乘回 $-1/2$。

| $N$ | $E_3$ | 首个取最大值的 $y$ | $L E_3/N$ | 短项端点 | 长项端点 |
|---:|---:|---:|---:|---:|---:|
| 1,000,000 | 1,078.83 | 448,859 | 0.01490 | 242,558.51 | −242,148.44 |
| 3,233,230 | 44,143.86 | 3,233,201 | 0.20465 | 309,799.72 | −265,663.36 |
| 9,999,998 | 5,343.88 | 6,496,517 | 0.00861 | 834,821.99 | −837,738.89 |
| 10,000,000 | 7,083.86 | 9,957,379 | 0.01142 | 1,974,175.03 | −1,967,381.18 |

最后一行的 $\Delta_3(N-1)=6793.847559$，与 T8 端点相符。此时长项中 $d>N/2$ 的素数切片单独贡献 $0.897879\,N/L$（已乘回 $-1/2$）。$N=3\,233\,230=2\cdot5\cdot7\cdot11\cdot13\cdot17\cdot19$ 的归一化最大值远大于两个邻近千万级的样本，不宜据此拟合衰减率。千万样本中，三平方检素支 $u>3,\ u\equiv3\pmod8$ 上有 1,013,214 个平方自由数，系数模 16 恰好选中其中 166,160 个素数。去掉平方自由位会多选 53,459 个合数。独立的 GP 类群计算检了 5,697 个基本判别式，逐系数检了 400 个 mock 系数。B7 的两条支上，阶 $16,32,64,128,256$ 的 Hankel 矩阵模 1009 均满秩。对 $N=30\,010$ 的有限删端样本，有序支撑对从 632 降到 0，而单列最大值仅从 426.50 变为 425.16。[全表、复算命令和各中间量样本范围](../experiments/T10-cofactor/RESULTS.md)

**投入判断。** 建议只在能对 (3) 的长除数或 (5) 的模 3 虚部提出独立联合估计时继续。主观估计一个月内沿这两条路线达到逐目标 $E_3=o(N/L)$ 约 **2%**。这个数字针对本列的验收，暂不列为主线。
