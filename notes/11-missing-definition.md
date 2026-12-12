# 11 · 整数的判别式应当保留什么

2026-12-08。按题设，RH 与 Dirichlet GRH 均作定理。以下固定大偶数一律指**每一个**充分大的偶数。新公理的存在性标为 [猜想]，有证明的条件蕴含单列。2026 年结果注明是预印本、条件陈述还是工程已有输入。本次核读原文与局部证明，未重建外部形式化项目。

整数已有精确的奇偶读出。最简单的例子是**奇数 $n$ 上 $\lambda(n)=(-1)^{n'}$**，其中 $n'$ 为 Leibniz 算术导数。对平方自由 $n$ 还可从 $\mathbb Q(\sqrt{-n})$ 的类群 2-秩和 $n\bmod4$ 读出 $\mu(n)$。真正缺的一步是把这个随 $n$ 变化的符号，沿 $n\mapsto N-n$ 拉回、乘上素数权后，仍能分解为**已能估计且总成本足够小的迹**。函数域的判别式既给出了符号，也给出了能随参数一起变化的代数族。固定域、次数增长时，连这个族都还需要新的上同调消失定理。[算术导数][UA] · [Gauss 属理论的精确公式][genus] · [Gou–Wang–Xu §7][GWX7]

一个直接限制是，若同一个 $D(n)$ 可以无损自治地处理每个大偶数的反射，同时精确读出 $\mu$ 或 $\lambda$，则 $D$ 必须单射。于是可争取压缩的是**变化规律和估计成本**。如果目标是把两个不同整数存成同一状态，须允许依赖目标的状态、额外输入或误差。另一个限制来自联合分布。即使知道两个加数的大素因子与两个奇偶符号的全部定性弱极限，删去密度趋零的素数样本仍保持该极限，却能删光素数对。[三个命题及证明](../proofs/T8-reflection.md)

## 1　函数域同时提供了读出与变化律

**[已知定理+出处] 一个置换的两种读法。** 令 $f\in\mathbb F_q[T]$ 首一、次数 $d$，先设平方自由，$q$ 为奇数。$x\mapsto x^q$ 在 $d$ 个几何根上的置换 $\sigma_f$，其轮换长度就是各不可约因子的次数。若有 $r$ 个因子，$\operatorname{sgn}\sigma_f=(-1)^{d-r}$。Vandermonde 乘积 $V=\prod_{i<j}(\alpha_i-\alpha_j)$ 满足 $V^q=(\operatorname{sgn}\sigma_f)V$，$V^2=\operatorname{disc}f$。因此

$$
\mu(f)=(-1)^d\chi_q(\operatorname{disc}f),\qquad
\operatorname{disc}f=(-1)^{d(d-1)/2}\operatorname{Res}(f,f').
$$

令 $\chi_q(0)=0$，重根时等式也成立。导数在结式中检出分歧，并且可以在变动 $f$ 时控制。素多项式对应一个 $d$-轮换，符号只看 $(-1)^{d-r}$，会把 $r=1,3,5,\ldots$ 混在一起。特征 2 中对平方自由纤维要用 Berlekamp 判别式，其公式为 $\mu(f)=(-1)^d(-1)^{\mathrm{Tr}_{\mathbb F_q/\mathbb F_2}(\mathrm{Berl}(f))}$。该读出也适用于次数 2。这个次数的例外出现在某些移位相关的抵消。[Pellet 公式及其应用][CR] · [Carmon，特征 2][Carmon2]

函数域也能直接检验对加法规则的要求。在 $\mathbb F_5[T]$ 取 $H=T^3$，$f_1=T^2+1$ 与 $f_2=T^2+2T+2$ 的判别式都等于 1，而 $H-f_1$ 与 $H-f_2$ 的判别式分别为 4 与 3，二次特征相反。真正随反射变化的坐标是多项式及其导数，$(H-f)'=H'-f'$，然后再取结式和符号。即使在类比成功的一侧，也不能只传播旧判别式。

**[已知定理+出处] 固定次数与大域的三种计算。** 以下三行取奇 $q$。乘积单值群给整个轮换型的极限独立，只观察一个符号或一个计数时，可以用较少的群信息。记 $\mathcal M_d$ 为 $d$ 次首一多项式。Chowla 行所估的是 $\sum_{f\in\mathcal M_d}\prod_i\mu(f+h_i)^{e_i}$。

| 参数与目标 | 需要证明的结构事实 | 随后怎样计数 |
|---|---|---|
| 固定 $d$，$q\to\infty$，Chowla | 固定非常数项，在常数项这一变量上，各移位的判别式乘积在有奇指数时一般非平方。Carmon–Rudnick 命题 2.1 控制坏切片。 | 每条好线用一元二次特征的 Weil 界，坏线用长度界。对 $k>1,d>1$、不同 $\deg h_i<d$、$e_i\in\{1,2\}$ 不全偶，和的绝对值 $\le 2kdq^{d-1/2}+3kd^2q^{d-1}$。这里只用符号。 [定理 1.1][CR] |
| 固定 $d$，$q\to\infty$，孪生或指定分解型 | 泛首一多项式的各移位分别有 $S_d$ 单值群，还须排掉各分裂域的共同商。Bary-Soroker 在其泛移位族证明判别式平方类独立，并用群论得到几何群 $S_d^k$。算术、几何群与常数域条件在等分布前核对。 | 在分歧轨迹外用有限域 Chebotarev／Lang–Weil。每个指定轮换类的密度为类大小除以群阶。全都不可约给 $q^d/d^k+O_{d,k}(q^{d-1/2})$。这是固定次数的渐近独立。 [命题 3.1、引理 3.4、定理 1.1][BS] |
| 固定 $d$，$q\to\infty$，反射 Goldbach | 首一目标 $H$ 次数 $d\ge2$，取首一 $F$ 次数 $d-1$，则 $H-F$ 首一且次数 $d$。Bender–Pollack 的好铅笔有几何群 $S_{d-1}\times S_d$。 | 两个全轮换的联合密度 $1/((d-1)d)$，得 $q^{d-1}/((d-1)d)+O_d(q^{d-3/2})$。除坏铅笔及曲线 Chebotarev 的常数随 $d$ 增长。Pollack 也研究一般的同时素值专化。 [Bender–Pollack 定理 1.1、引理 2.2–2.4][BP] · [Pollack][Pollack] |

**[已知定理+出处] 固定 $q=p^a$，$d\to\infty$。** 此处必须把上表常数中藏着的次数依赖拿出来。Sawin–Shusterman 对奇 $p$、固定点数 $k$、$q>e^2p^2 k^2$、固定互异移位，证明无权 $k$ 点 Möbius 相关有幂节省。写 $f=r+s^p$ 后，$(r+s^p)'=r'$。固定纤维上结式变为对 $s$ 的平移二次 Dirichlet 特征，坏纤维、相撞的特征和短于导子的和都需单独控制。对孪生素数，定理 1.1 的充分条件为 $q>685090p^2$，注 1.2 讨论反射 Goldbach。展开补数的 $\Lambda$ 后，短除数要用超过 $1/2$ 的进展分布，长除数要用带素数权的 Möbius 抵消。裸 Chowla 只给未带素数权的全和。[Sawin–Shusterman，定理 1.1、1.3、1.4、1.9 及 §6][SS]

**[已知定理+出处] [依赖预印本: Gou–Wang–Xu v1] 2026 年 11 月的改进。** Gou、V. Y. Wang、M. W. Xu 的定理 1.5 对**每个固定奇素数幂 $q>10^{200}$**、每个次数 $d\ge3$ 的首一 $H$ 一致给出

$$
\sum_{F\in\mathcal M_{d-1}}\Lambda(F)\Lambda(H-F)
=q^{d-1}\mathfrak S_q(H)+O_q(q^{23d/24}).
$$

这里 $\mathcal M_j$ 是 $j$ 次首一多项式，$\Lambda(P^a)=\deg P$。定理 1.6 给同次 $F,F+h$ 以主项 $q^d\mathfrak S_q(h)$ 和同阶误差，对 $0\ne h,\deg h<d$ 一致。奇异级数在 $P\mid H$ 处因子为 $(1-|P|^{-1})^{-1}$，其余为 $1-(|P|-1)^{-2}$，其中 $|P|=q^{\deg P}$。新范围含充分大的素域，和旧条件应取并集。短除数使用 Sawin 的平方自由进展估计至 $5d/6$ 一带。长除数中两个仿射多项式的 Möbius 权经 Pellet 变成判别式双覆盖上的符号层。命题 7.2 用结式及上同调筛证明消失的上同调次数范围随参数维数线性增长，命题 7.3 还控制 Betti 数。至此才可套迹公式、权界并累加误差。仅知道群是乘积，无法提供这些随 $d$ 一致的常数。[定理 1.5–1.6][GWX] · [证明 §7][GWX7]

同文还给出固定大奇素域上普通两点 Chowla 的一个读法。[依赖预印本: Gou–Wang–Xu 命题 7.3] 在式 (7.19) 取 $f_1=T^d+w,f_2=T^d+h+w$、$\deg w<d$。非零常数 $h$ 给整和，右端为 $10^{5d+1}q^{3d/4+3}$，所以任一固定奇 $q>10^{20}$ 都有幂节省。对固定的非零多项式 $h$，原式先给与 $h$ 互素的部分。按 $(f,h)$ 分组、去掉有限多素因子后仍有同一指数，仅多 $d^{O_h(1)}$ 的因子。这是由仿射族估计推出的二点结论，$k$ 随意时不能照搬。[命题 7.3][GWX7] · [互素截断的推导](../proofs/T8-reflection.md)

**[已知定理+出处] 小固定域的边界。** 任意固定 $q$、固定非零 $h$ 的两点 Chowla，已知跨次数的对数平均式 $d^{-1}\sum_{\deg f\le d}^{\rm monic}|f|^{-1}\mu(f)\mu(f+h)=o(1)$。[依赖预印本: Chatterjee v1] 2026 年 10 月的定理 1.1 对 $q\ne2$、固定首一移位给函数 $\mu_M(f)=\mu^2(f)(-1)^{\#\{P\mid f:\deg P\le M\}}$ 以 $q^{-d}\sum_{\deg f\le d}^{\rm monic}\mu_M(f)\mu_M(f+h)\ll_h1/\log M$，$d,M$ 充分大、$M\le d/(C\log d)$。在 $d$ 和 $d-1$ 均适用时以同一 $M$ 作差，就得单次数版本。$M\to\infty$ 才有 $o(1)$，取到的仍是截断函数。另一种 Goldbach 约定取两个同次首一素多项式加系数，以允许首项消去。Pollack 定理 1.2 给至多 $O(d^3 q^{(d+1)/2})$ 个可容许例外目标。特别是 $q=2$ 有线性素因子的局部障碍，同次形式的可容许目标须被 $T(T+1)$ 整除。所有 $q\ge3$、非零常数移位已有无穷多对首一孪生素多项式，单个次数的渐近仍是更强的要求。查至 12 月 8 日，未查到涵盖**任意小固定域、逐次数、一般移位／每个局部可容许目标**的普通 Chowla／二元 Goldbach 总定理。三元表示、几乎所有目标和固定移位的无穷多对，量词各不相同。[Klurman–Mangerel–Teräväinen 推论 1.6][KMT] · [Chatterjee 定理 1.1][Chatt] · [Pollack 定理 1.2][PollExc] · [常数移位的构造][Burrin]

## 2　把定义拆到足够弱

**[已知定理+出处] 已存在的整数读出。** 设 $A_n=\mathbb Z/n\mathbb Z$。它作为 $\mathbb Z$-模的合成长度为 $\Omega(n)$。幂等元以 $e\oplus f=e+f-2ef$ 作加法，构成维数 $\omega(n)$ 的 $\mathbb F_2$ 向量空间。理由是 CRT 把各素数幂的局部环分开，每个局部环恰有两个幂等元，合成长度则把重数计入。于是

$$
\lambda(n)=(-1)^{\ell_{\mathbb Z}A_n},\qquad
\mu(n)=\mathbf1_{A_n\text{ 约化}}\,(-1)^{\dim_{\mathbb F_2}\operatorname{Idem}(A_n)}.
$$

或取平方自由 $n\ge3$，记 $r_2=\dim_{\mathbb F_2}(\operatorname{Cl}(\mathbb Q(\sqrt{-n}))/2)$，则 $\mu(n)=(-1)^{r_2+\mathbf1_{n\not\equiv1\ (4)}}$。这是还能用类群二次型语言表述的真实精确例子。取 $n=1,2$ 可直接定值，非平方自由数另置零。这些量把分解放入了代数不变量。要使用它们仍得控制不同 $n$ 的环或数域之间的关系。[Gauss 属理论，Fouvry–Koymans 引理 2.3(2.2)][genus]

**[猜想] 一组能受反例检验的公理 A。** $D:\mathbb Z\to S$ 的算术要求只施加在正整数。以下的 $s$ 是一个固定的符号读出，可取群的一维特征并在退化处补零。三条分别指定读出的值、可执行的代数规则、可求和的解析成本。

1. **读出。** $s(D(v))=\mu(v)$。若选择读出 $\lambda$，须另有平方自由指示才能取 $\mu=\mu^2\lambda$。字面上令 $D(v)=\mu(v)$ 就满足第一条。
2. **反射。** 对所需的偶数 $N$，在状态上给出由同一套公式生成的操作 $R_N$，使 $D(N-n)=R_N(D(n))$。有可计算加法、取负的 $D$ 是一种实现。若公式还要用 $n$、$N$ 的坐标，应明列为输入，例如用 $(n,D(n))$ 作状态。这把难点推到了第三条。$D(n)=n$ 加上任意昂贵解码器也能满足前两条。
3. **迹展开。** 只要求某个固定 $1/2<\beta<1$，模数 $q\le N^\beta$ 平方自由且 $(q,N)=1$。设 $v=N-n$，$B(v)=\Lambda(N-v)s(D(v))$。把 $1\le v<N$ 切成长度 $q$ 的相邻块 $I_j=((j-1)q,jq]\cap[1,N-1]$。要求由反射后的对象给出下式的**逐项**展开，原子类型先于样本指定，系数及余项可核算，不能把待估的列和本身登记成原子。

$$
H_q(j)=\mathbf1_{jq<N} B(jq)-\frac{1}{\varphi(q)}\sum_{v\in I_j}B(v)
=\sum_i a_{qi}t_{qi}(j)+e_q(j).
$$

约定 $B$ 在区间外为零，$J_q=\lceil(N-1)/q\rceil$。每个原子在 $[1,J_q]$ 内任一子区间有**已证**和界 $M_{qi}$。参数、秩、次数、导子、完成化损失均计入。要求的是全族预算

$$
\sum_q^{*}\left(\sum_i |a_{qi}| M_{qi}+\|e_q\|_1\right)=o(N/\log N). \tag{A}
$$

两个例子说明哪些已知定理可以直接使用。取非主 Dirichlet 特征 $\psi\bmod m$ 的 $t(j)=\Lambda(j)\psi(j)$，Dirichlet GRH 给 $M\ll\sqrt{J_q}\log^2(2mJ_q)$。这里用整个前缀的显式公式，两端相减，写的是 $\sqrt{J_q}$。另一种取奇素 $r\asymp J_q$、$r\ge J_q$，在 $\mathbb F_r$ 用 $t(j)=\chi_r(P(j))$，$P$ 在代数闭包上非平方且有重数为奇数的根。Weil 对所有加性扭转（包括零频）的完备和给 $O((1+\deg P)\sqrt r)$，区间完成化再花 $O(\log(2r))$。更一般的层需检验每个扭转无常值分量。**缺的是由反射规则产生且满足 (A) 的低成本展开。** 形式展开容易得多。例如取素数 $r>J_q$，把任意 $H_q$ 延拓为 $\mathbb F_r$ 上的零均值函数。模 $r$ 的 Legendre 特征在每个非零傅里叶频率都有非零 Gauss 和，故其所有平移张成整个零均值空间。逐表拟合给不出所需的系数总成本。 若 $M_{qi}=K_{qi}\sqrt{J_q}$、$\sum_i|a_{qi}|K_{qi}\ll N^\epsilon$ 对列一致，$\epsilon<(1-\beta)/2$，且余项总质量合格，(A) 即成立。若长度仍是 $N$，逐模套 GRH 再求和要花 $N^\beta\sqrt N$，跨不过门槛。[区间与导子预算的证明](../proofs/T8-reflection.md) · [GRH 特征和的显式估计](https://arxiv.org/abs/2003.01925) · [Weil 的特征和界](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/)

**[本工程已证，证明在 proofs/] A 推出式 (8)。** 写 $F_N(y)=\sum_{n\le y}\Lambda(n)\mu(N-n)$，$S_q(y)$ 为同一和再加 $n\equiv N\pmod q$，$E_q=\max_{0\le y<N}|S_q(y)-F_N(y)/\varphi(q)|$。前缀在 $v$ 上变成后缀，完整块由 (A) 支付，每模损失至多一个部分块。合计边界 $O(N^\beta\log N)=o(N/\log N)$，即得 $\sum_{q\le N^\beta}^{*} E_q=o(N/\log N)$。特别地 $E_1=0$，无模数终点 $F_N(N-1)=o(N)$ 需另有来源。用工程所引的混合 CK 终点、BV 和 Huang–Li 带严格截断的大除数恒等式，就得到 $\sum_{n<N}\Lambda(n)\Lambda(N-n)\sim\mathfrak S(N)N$，从而有真素数对。只接受题设 RH、GRH 而暂不调用 CK 时，A 自身的结论仍为 (8)。将终点明列为另一前件即可推出 Goldbach。[证明与单侧形式](../proofs/T8-reflection.md) · [notes/08 §3](08-mixed-level.md) · [Huang–Li 原文][HL] · [混合 CK 终点][CK]

**读出的精度还可放宽。** 一旦给出正确的 $H_q$ 展开，推论不再使用自治反射，只需在 $\Lambda(N-v)\ne0$ 的补数 $v$ 上正确读出。若允许近似读出 $\widehat s(v)$，定义 $b_{\rm err}(v)=\Lambda(N-v)(\widehat s(v)-\mu(v))$。设 $C_Q=\sum_{q\le Q}1/\varphi(q)\ll\log(2Q)$，只要 $\sum_{v<N}|b_{\rm err}(v)|(\tau(v)+C_Q)=o(N/\log N)$ 即可。每个错误在原始列最多出现 $\tau(v)$ 次，在中心项至多乘这一个倒数和，所以前缀最大值也能转移。

**[本工程已证，证明在 proofs/] 只求 Goldbach 时，连固定幂次的超半水平也可放宽。** 在题设 Dirichlet GRH 及混合 CK 终点上，(A) 的模数只需到 $Q=\sqrt N(\log N)^{11}$ 就足以推出逐目标的渐近式。取短除数截断 $D_0=N/Q$、平方因子截断 $H_1=(\log N)^7$，逐项套普通素数 GRH 的总误差为 $O(D_0 H_1\sqrt N(\log N)^3)=O(N/\log N)$。这收窄了对 Goldbach 充分的模数区间。证明式 (8) 本身仍须达到某个固定的 $\beta>1/2$。11 是为核算选的可用常数。[截断、端点和其余误差](../proofs/T8-reflection.md)

若只求存在性时，还可保留原来的带符号除数和 $W_N$，直接证 $W_N\ge -(1-\eta)\mathfrak S(N)(N-F_N(N-1))$，其中 $\eta>0$ 固定。这比 (A) 或 (8) 少用绝对值，仅是该恒等式的一侧。把所有代价完全隐入这个不等式，则只剩一个充分条件，仍须另给产生该估计的定义。不同模型间没有指定成本次序，所以无从声称有唯一的「最弱公理」。[精确的 $W_N$ 与误差](../proofs/T8-reflection.md)

**障碍检查。** 奇偶输入在 $\mu(v)$ 的精确符号和第三条的素数权中。若把外权 $\Lambda$ 换成稀释的 $w$，除数恒等式数的是 $(w*\Lambda)(N)$。要数 $(w*w)(N)$，补数一侧已没有给定的 Möbius 除数系数。因此没有从稀释反模型推出错误的素数对结论。二元圆法所亏的对数，在这套条件证明中具体成为大除数 Abel 求和的 $O(\log N)$ 和 (A) 的 $o(N/\log N)$ 预算。孪生素数可仿造平移列，但仅给反射目标族的 (A) 并未给固定平移相应的恒等式及预算。定义的短程序、零熵和概率模型都不支付这笔费用。2026 年 11 月 Gou 等在整数上另给充分条件，Dirichlet GRH 加上原始 Dirichlet 族的定量 $2/2$ 比值猜想得到 Goldbach 带幂节省渐近。族比值仍是独立的联合输入。[R2 稀释权审计](../codex-tasks/R2-report.md) · [Gou–Wang–Xu 定理 1.1][GWXi]

## 3　哪些低复杂度形式已被排除

**[本工程已证，证明在 proofs/] 自治反射迫使单射。** 假定第二节第 1、2 条的强版本。若 $D(a)=D(a+d)$，反射两次可同时把输入平移 $2k$。另用目标 $2(a+d)+2k$ 反射同一碰撞，将得到 $D(a+2k)=D(a+2k+2d)$。于是读出在一条奇偶子列上最终有周期 $2d$。取与该子列同奇偶的 $c\in\{1,2\}$ 及不同大素数 $u,v\equiv1\pmod{2d}$。$cu,cuv$ 在尾部同余又都平方自由，其符号相反。这排除任何碰撞，甚至当 $S$ 为无限集也一样。在 $[1,X]$ 上最坏的定长状态至少用 $\lceil\log_2\lfloor X\rfloor\rceil$ 位。**状态数下界并非计算时间下界**，短公式仍可以参数化一族单射。[完整证明](../proofs/T8-reflection.md)

**[已证伪] 有限个定精度的 $p$-导数或 Jacobi 读出精确给出全体奇偶。** 在 $\mathbb Z$ 取恒等 Frobenius 提升，$\delta_p(x)=(x-x^p)/p$。若 $x\equiv y\pmod{p^a}$，则 $\delta_p(x)\equiv\delta_p(y)\pmod{p^{a-1}}$。所以 $\delta_p^r(x)\bmod p^b$ 只依赖 $x\bmod p^{b+r}$，有限个此类数、有限个固定 Jacobi 符号及其任意固定组合都有公共周期 $M$。取不同大素数 $u,v\equiv1\pmod M$，反例即 $u,uv$。更一般地，从紧群 $\widehat{\mathbb Z}$ 到有限离散集的连续读出也通过某个 $\mathbb Z/M$，因为每个纤维是紧开集，可用有限个剩余类覆盖。固定有界周期观测与 $\mu,\lambda$ 的归一化相关也趋零，可按剩余类用素数定理的 Möbius 形式，再用 $\lambda=\mu*\mathbf1_{\rm squares}$。结论不涵盖随 $X$ 增长的精度、素数个数和迭代深度。[Buium 的整数微分][Buium] · [固定周期亦为自动序列，Müllner][Mullner]

**[已知定理+出处] 有限位电路。** 输入是 $k$ 个二进制位，样本长度 $X=2^k$。Green 证明固定深度、$k^{O(1)}$ 大小、无界扇入 AND/OR 及 NOT 门的非一致 $\mathrm{AC}^0$ 符号电路 $f_k$ 满足 $X^{-1}\sum_{n<X}\mu(n)f_k(n)=o(1)$。若电路在平方自由数上给对符号，左端趋于 $6/\pi^2$，填在零点上的值无关。精确 $\lambda$ 也给同一反证。对三值 $\mu$ 可用常数个输出位做同样判定。限制须施于整个 $s\circ D$。[依赖预印本: Kalai–Kumar–Volk] 2026 年 11 月的定理 1.9进一步处理二进制输入、整数多项式输出的 $(-1)^{P(\mathrm{bits}(n))}$，包括只有 $o(k)$ 个乘法门的算术电路、特定三层模型顶扇入 $o(k)$、一阶偏导张成空间维数 $o(k)$ 的类。换成一般整数输出再取任意特征，定理就不能直接用。上述结果未给一般 $\mathrm{TC}^0$ 或 $\mathrm{P/poly}$ 下界。用 $X$ 个位置存表在数值 $X$ 上是多项式，在输入位数上是指数。[Green 定理 1][Green] · [Kalai–Kumar–Volk 定义 1.8、定理 1.9][KKV]

**[猜想] Sarnak 的一般 Möbius 随机性。** 若 $f(n)=g(T^nx)$ 来自固定零拓扑熵紧系统、$g$ 连续，则预计 $\sum_{n\le X}\mu(n)f(n)=o(X)$。如此实现 $\lambda$ 或精确的平方自由位符号就与 $6/\pi^2$ 矛盾。对固定幂零序列、自动序列，正交性已有定理。若要求连续观测逐项等于整个三值 $\mu$，已有无条件的熵障碍，因为观测平方后的移位闭包是平方自由流，其拓扑熵为 $(6/\pi^2)\log2>0$，与零熵系统的因子仍为零熵相矛盾。短区间均值的几乎处处结果也不能当作对固定反射和每个模数的一致结果。零熵是动力系统的假设，程序短、Leibniz 恒等式或一个容易验证的输出都不能推出零熵。[Sarnak 原讲义][Sarnak] · [平方自由流的拓扑熵](https://arxiv.org/abs/1205.2905) · [Green–Tao][GT] · [Müllner][Mullner] · [Matomäki–Radziwiłł][MR]

**[已知定理+出处] 数域 Stickelberger 的变量。** 固定次数 $d$ 的数域 $K$，未分歧奇素数 $p$ 的 Frobenius 在 $d$ 个嵌入上作用。写 $g_K(p)$ 为 $p$ 上方素理想的个数，轮换长度为剩余次数。于是 $(\operatorname{disc}K/p)=(-1)^{d-g_K(p)}$。用定义多项式的模 $p$ 分解时还须避开指数的坏素数。这里随 $p$ 变的是**同一数域中一个有理素数的分裂**。若以合数 $n$ 代入固定行列式特征，则只是在乘各素数的 Kronecker 符号。完全分裂的素数上取 $+1$，且 $p$ 与 $pr$（$p,r$ 均完全分裂、相异）保持同一行列式值而 $\mu,\lambda$ 反号。在非阿贝尔群里合数也没有天然的单一 Frobenius 共轭类。第二节的属理论实现会**改变数域**，所以能携带 $n$ 的分歧因子，也因此用不上固定域的这一等分布定理。[Carlitz，式 (1.1)–(1.2)][Stick] · [Gauss 属理论][genus]

## 4　千万样本中，哪一种符号确实读到了奇偶

**[数值证据]** 穷举 $1\le n\le10^7$，保留 $\mu=0$、特征为零及非单位样本。七个奇素数取 $3,5,7,11,13,17,19$。Fermat 商和 Jacobi 各测 1、2、3 个不同素数的全部乘积，$\delta_p$ 测 1 至 3 次迭代。另测算术导数的 10 种读出和三个虚二次域的整范数表示。160 个特征分别对 $\lambda,\mu$ 作双侧有符号 Pearson 相关，一次 Holm 校正覆盖 **320 项**。零模型为固定特征、保持目标的符号及零点边际计数、均匀置换目标标签。用条件列联表进行 99,999 次抽样，计入观测本身。该检验描述与这个置换模型的差距，不能把 $10^7$ 个确定整数视作独立重复实验。[方法、逐项结果与复算](../experiments/T8-definition/RESULTS.md)

| 候选族（检验数） | 对 $\lambda$ 的最大绝对相关（带符号） | 对 $\mu$ 的最大绝对相关（带符号） | 全族 Holm 在 5% 拒绝数 |
|---|---:|---:|---:|
| Fermat（126） | $+0.000773$，$7,11,13$ | $-0.000823$，$3,13$ | 0 |
| Jacobi（126） | $+0.001292$，$5$ | $+0.000745$，$3,11,19$ | 1 |
| 迭代 $\delta_p$（42） | $-0.000834$，$p=19$、三次 | $-0.000665$，同一项 | 0 |
| 算术导数（20） | $+0.499597$，$(-1)^{n'}$ | **$+0.519741$**，同一项 | 18 |
| 范数表示（6） | $-0.034690$，Eisenstein 整数 | $-0.022391$，同一项 | 6 |

**[已知定理+出处] 算术导数在奇数上给出精确公式。** 定义 $p'=1$、$(ab)'=a'b+ab'$，则 $n'=\sum_{p\mid n}v_p(n)n/p$。奇 $n$ 的每个 $n/p$ 都是奇数，故 $n'\equiv\Omega(n)\pmod2$。另对 $p\mid n$，若 $p\parallel n$ 则 $n'\equiv n/p\not\equiv0\pmod p$，若 $p^2\mid n$ 则 $p\mid n'$。写 $n=2^a u$、$u$ 奇，即得

$$
\boxed{\lambda(n)=(-1)^{a+u'},\qquad
\mu(n)=\mathbf1_{\gcd(n,n')=1}\,(-1)^{a+u'}.}
$$

这给出了第 1 条可实际写下来的判别式替身。对偶数目标和奇素数加数，补数本身就是奇数，可直接用 $(-1)^{(N-p)'}$。代价在反射中显现。$3'=5'=1$，取 $N=14$ 却有 $11'=1,9'=6$。仅由导数或其符号不能从一端运算到另一端。在奇数上作平移 $u\mapsto u+2$，符号的变化恰是 $\lambda(u)\lambda(u+2)$，把它当作已受控的加法公式就会把两点问题原封放回。[Ufnarovski–Åhlander，定理 1、推论 2][UA]

**最大相关的复验。** $n\equiv2\pmod4$ 时 $n'$ 奇，$4\mid n$ 时 $n'$ 偶。结合奇数上的恒等式、奇数上 $\lambda,\mu$ 的零均值及奇平方自由数密度 $4/\pi^2$，可算出 $\operatorname{corr}((-1)^{n'},\lambda)\to1/2$、$\operatorname{corr}((-1)^{n'},\mu)\to4/(\pi\sqrt6)=0.519798\ldots$。最大观测落在这个极限附近。它的 Monte Carlo–Holm 值为 $0.00320$（已到抽样分辨率），独立于模拟的无放回 Hoeffding 界加 320 项 Bonferroni 给 $p<10^{-178296}$。结果也通过了独立质因子幂筛。另一个对照 $n'=1$ 恰好筛出 664,579 个素数，去掉素数后 $(-1)^{n'}$ 对 $\mu$ 的相关仍为 $0.47313$。[独立复核](../experiments/T8-definition/verify.py)

**另外两个来源。** 范数用 $+1$ 表示可表、$-1$ 表示不可表。三个域均类数一，惯性素数必须以偶指数出现。举例说，Gaussian 范数指示 $R$ 与 $\mu$ 的乘积有 Dirichlet 级数 $(1-2^{-s})\prod_{p\equiv1(4)}(1-p^{-s})$。$s=1$ 附近的 $\zeta$ 指数为 $-1/2$，Selberg–Delange 给总和主项为负的常数乘 $X/(\log X)^{3/2}$。类似计算适用于 $\lambda R$。这解释了有限尺度的负向偏差，且与极限相关趋零相容。三个范数指标均用二元二次型的逐值枚举复算。Jacobi 的唯一拒绝是 $\lambda(n)(n/5)$，其和 $11560$ 也由完全不同的平方除数恒等式复得，Holm $p=0.02072$。其级数为 $L(2s,\chi_5^2)/L(s,\chi_5)$。这个固定周期观测的归一化相关趋零。样本的偏差在置换模型中显著，并未给出新的反射性质。[Selberg–Delange 的乘性函数版本][LSD] · [数值核算和超几何复核](../experiments/T8-definition/RESULTS.md)

## 5　把「分解型独立」变成可以检验的命题

**[已知定理+出处] 整数自身也有一个分解型的对称群。** 取 $n>1$ 的正除数格 $L_n$，只保留整除偏序。若 $m_e=\#\{p:v_p(n)=e\}$，则

$$
L_n\cong\prod_{p^e\parallel n}\{0,1,\ldots,e\},\qquad
\operatorname{Aut}(L_n)\cong\prod_{e\ge1} S_{m_e}.
$$

格中不能写成两个严格较小元素之并的非底元素恰是 $p,p^2,\ldots,p^e$。自同构只能置换相同长度的这些链，每种这样的置换也确实延伸到全格。Hall 的链计数公式给开区间 $(1,n)$ 的序复形以既约 Euler 示性数 $\mu(n)$。平方自由时它是 $\omega(n)$ 元布尔格删去两端，等价于单纯形边界的重心细分。若给原子加上 $\log p$ 标签，便保留了宏观大小，却通常消除了这些置换对称。这个具体群解释了单个 $n$ 的无标签结构。$n$ 与 $N-n$ 的两个格在一个加法族里如何变化，仍须另给定律。[Rota，偏序 Möbius 函数](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/rota1.pdf) · [Wachs，Hall 公式](https://arxiv.org/abs/math/0602226)

**定义。** $\mathrm{PD}(1)$ 可由独立均匀的 $V_i\in(0,1)$ 构造，将 $V_i\prod_{j<i}(1-V_j)$ 重新按降序排列即得。它也是大随机置换的归一化轮换长度极限。现在让 $n$ 在 $1,\ldots,N-1$ 均匀。把各素因子的 $\log p/\log N$ 按降序排成 $\mathbf L_N(n)$，计重数，末尾补零。在所选有限个素数位 $p$ 同时记录局部坐标 $n\in\mathbb Z_p$ 与 $N-n$。给定截断 $z$，令

$$
u_z(n)=n\Big/\prod_{p\le z}p^{v_p(n)},\qquad
\varepsilon_z(n)=(-1)^{\Omega(u_z(n))},\qquad h_z(n)=\mu^2(u_z(n)).
$$

具体对象取两加数这些量的**联合经验测度**，即给每个 $n$ 的记录质量 $1/(N-1)$。若 $y<z$，有 $\varepsilon_y=\varepsilon_z\prod_{y<p\le z}(-1)^{v_p(n)}$，$h_y=h_z\prod_{y<p\le z}\mathbf1_{v_p(n)<2}$，所以各截断的状态有明确的投影。它保留了删去小素数后的一个符号和一个平方自由标志。要对素数加权或测剩余类，就在同一个有限测度上明确插入 $\Lambda(n)$、$\mathbf1_{q\mid N-n}$ 与前缀。Granville 所对照的是随机整数的因子大小和随机置换的轮换大小。把这种概率对照提升成几何 Frobenius 的作用还需新的构造。[Granville 的原文][Granville]

**[已知定理+出处] 有限局部因子可完全求出。** 若 $N_i\to A$ 于 $\widehat{\mathbb Z}$ 且 $N_i\to\infty$ 于实数，对有限个素数幂剩余类，联合极限正是 Haar 随机 $U$ 的 $(U,A-U)$。这是 CRT 和每个可容许余类的计数误差 $O(1)$。不同素位的局部对独立。**同一素位**满足

$$
\Pr(p^a\mid U,\ p^b\mid A-U)
=\frac{\mathbf1_{p^{\min(a,b)}\mid A}}{p^{\max(a,b)}}.
$$

例如 $p\nmid A$ 时两边不可能同被 $p$ 整除。若 $N$ 的局部剩余类振荡，应使用依 $N$ 的局部模型。单个 Haar 整数上 $\Pr(v_p(U)\text{ 为奇数})=1/(p+1)$，各 $p$ 独立。由于这些概率的和发散，Borel–Cantelli 给几乎处处无穷多次翻号。直接累乘局部奇偶不会得到一个普通极限。另加 $\varepsilon_z$ 才能在每次投影时记录尾部。这并不排除以其他方式构造带符号的扩张。[CRT 在移动反射下的计数](../proofs/T8-reflection.md) · [素因子与随机置换][Granville]

**[本工程已证，证明在 proofs/] 一块真正独立的宏观区域。** 若两侧各选固定个数的有序素因子，所有对数坐标 $t_i\ge a>0$ 且**两侧合计** $\sum t_i\le1-\delta$，则对连续测试函数 $f$，联合阶乘矩趋于 $\int f\prod_i dt_i/t_i$。每个元组左右乘积 $P,Q'$ 互素时有 $N/(PQ')+O(1)$ 个解，总积小于 $N^{1-\delta}$，足够支付所有取整误差。跨侧共素来自 $p\mid N$，宏观范围的总质量趋零。这与两个独立 $\mathrm{PD}(1)$ 的相应相关函数完全一致。完整乘积的有限阶相关密度只要求**两侧分别**满足坐标和小于一，例如左右各标一个落在 $(0.60,0.65)$ 的素因子就已超出上述证明。由此可指明哪一块信息尚待检验。[受限相关测度的证明](../proofs/T8-reflection.md) · [PD 相关密度][BR]

**[已知定理+出处] 单侧、固定移位和移动反射的文献边界。**

| 定理实际观察的样本 | 精度与量词 |
|---|---|
| 均匀整数，单侧 | Billingsley 的有序大素因子极限是 $\mathrm{PD}(1)$。Bharadwaj–Rodgers 定理 7、引理 8 在其单序列分布假设下给总支撑 $\sum t_i<\sigma$ 的相关函数。水平一加文中正则条件可得完整 PD。 [Billingsley 与排列对照][Granville] · [Bharadwaj–Rodgers][BR] |
| $n,n+1$，固定移位 $+1$ | Teräväinen 定理 1.11、1.14 先给大因子计数／光滑性的对数密度结果。[依赖预印本: Joint Dickman] 2026-09-24 的《The joint Dickman law for consecutive integers》定理 1.1 给**自然密度**的两最大因子独立 Dickman 律。命题 2.2 和 §11.1 式 (11.1) 后，对每个固定对数网格上两边计数向量的任意一对函数都给出极限因子化。结合单边 PD，在远离零处细化有理网格并利用无固定边界原子，推出两边有序大因子的任意有限维联合极限为 $\mathrm{PD}(1)^{\otimes2}$。最后一句是从正文推出的推论，形式化入口明列的是最大因子陈述。 [Teräväinen][Tera] · [2026 原稿 §11.1][JD] · [固定版本的声明][JDLean] |
| 均匀取素数 $p\le x$，看 $p-1$ | [依赖预印本: Prime predecessors] 同日的定理 1.1 证明 $\log p_i(p-1)/\log(p-1)$ 的任意固定有限维趋向 $\mathrm{PD}(1)$，计重数。这里被随机的是 $p$，记录的是一个因子分拆。 [《The Poisson–Dirichlet law for prime predecessors》][PP] |
| $n,N-n$，逐个移动的 $N$ | [依赖预印本: Howe 等、Pouly] 2026 年 11 月 Howe 等定理 1.1 给每个大 $N$ 存在两个 $N^\epsilon$-光滑加数，$\epsilon>0$ 预先固定。Pouly 定理 1.2 在式 (2.11) 的三项标记估计前件下，给两个光滑指示与两枚 Liouville 符号的联合渐近，误差 $o_\epsilon(N)$。推论 8.7 延及不同阈值。原稿明列条件。检索未见涵盖每个移动目标的完整双 PD 定理，也未见把这些结论带到 (8) 的统一素数权、模数与误差。 [Howe 等][Smooth] · [Pouly 定理 1.2、推论 8.7][Pouly] |

**[已证伪] 「补上一个符号分量就够用」的定性版本。** 在 $[1,N-1]$ 删去 $n$ 或 $N-n$ 为素数的样本，再归一化。经验测度推前后的总变差至多 $2\pi(N)/(N-1)=o(1)$。即使把两个真实符号作为精确标记，一切有界测试的极限相同，删后的素数对质量恒为零。这个反例只用到经验测度的总变差。要数素数对还得在趋零质量的事件上有相对精度，或有能换回该精度的除数恒等式，还要在许多模数上累加误差。每侧符号、大素因子、局部可容许性和稀薄事件的误差是四件可分别检查的事。[弱极限反例](../proofs/T8-reflection.md)

## 6　下一步应在哪一个整数族上造定义

| 纲领或候选 | 已有运算，以及尚缺的接口 |
|---|---|
| Buium 的算术微分几何 | $\delta_p(x+y)=\delta_p(x)+\delta_p(y)+(x^p+y^p-(x+y)^p)/p$，$\delta_p(xy)=x^p\delta_p(y)+y^p\delta_p(x)+p\delta_p(x)\delta_p(y)$。前式给出反射的坐标公式。单位上 $\delta_p(n)=-n q_p(n)$。有限喷射只看有限同余信息，第三节已排除精确读出。 [Buium][Buium] |
| Leibniz 导数、Pasten 的算术导数 | 经典 $n'$ 在奇数上已精确。若要求 $\mathbb Z$ 到通常 $\mathbb Z$-模的普通导子兼有加法与 Leibniz 律，$d(1)=0$ 迫使 $d(n)=0$。Pasten 为指定的互素三元组 $a+b=c$ 寻找在**这一式**上可加的导数格。[依赖预印本: Laniewski–Müller] 2026 年 10 月该文 研究其各素数权和 Wronskian。若每个三元组各选一次导数，还需共用的符号读出、选择规则和总成本。 [Pasten][Pasten] · [Laniewski–Müller][LM] |
| Borger 的 $\Lambda$-环与 $\mathbb F_1$ | 交换的 Frobenius 提升组织所有素位的微分数据。Borger–de Smit 定理 0.1 将有有限平坦整 $\Lambda$-模型的有限 étale $\mathbb Q$-代数嵌入分圆域的乘积。在此有限约化层面，Galois 作用经阿贝尔商，可形成特征，却缺少反射族的等分布。一般无限对象不在这个分类范围。 [Borger][Borger] · [Borger–de Smit][BdS] |
| Connes–Consani 与 Deninger | 算术站点把正实数乘法的 Frobenius 对应放在热带几何点上。Deninger 的算术动力系统把闭点与周期轨道的族联系起来，$\operatorname{Spec}\mathbb Z$ 的素数有尺度 $\log p$。这些构造使单素数和 Euler 乘积有几何意义。还需要实现 $n\mapsto N-n$ 的对应及其带符号迹估计。 [Connes–Consani][CC] · [Deninger][Den] |
| Kedlaya–Medvedovsky 型 mod 2 数据 | 可定位的原文研究素导子的模 2 二面体 Galois 表示、相应权 2 模形式与 $T_2$ 约化。它给的是由素导子、Hecke 算子组织的对象。要在所有合数输入上读 $\Omega(n)\bmod2$ 并形成移动的加法族，还需新的构造。 [Kedlaya–Medvedovsky][KM] |

**[已知定理+出处] 最小模型可以先算到底。** 固定 $q=3$ 且 $3\nmid N$。只存局部 Möbius 因子 $f_3(v)=\mu(3^{v_3(v)})$，它完全由 $v\bmod9$ 决定，有精确的模 9 反射。把 $\mu(v)$ 暂换为 $f_3(v)$，算 $\Delta_3(N-1)$。六个素数单位类中，$3\nmid v$ 占三类，$3\parallel v$ 占两类，$9\mid v$ 占一类。等差素数定理给 $F_N/N\to1/6$、$S_3/N\to-1/3$、$\Delta_3/N\to-5/12$，均对 $N$ 的两个非零模 3 类适用。故一个加法规则完全明确、素数和已能用 GRH 估计的局部模型，甚至在单列都留下了线性主项。恢复真实符号后有逐项恒等式

$$
\Delta_3(y)=-\tfrac12\!\sum_{\substack{1\le n\le y\\9\nmid N-n}}
\Lambda(n)\,\mu\!\left(\frac{N-n}{3^{v_3(N-n)}}\right).
$$

在 $N=10^7$ 的端点逐项复核，局部模型有 $\Delta_3/N=-0.416564153$，实际 $\mu$ 给 $+0.000679385$。全部 9,999,999 个 $v$ 均满足上式的系数恒等式。[复核记录](../experiments/T8-definition/validation.txt)

这给出最低成本的继续目标。先为上式中去掉 3 部分的余因子构造一个能随 $n\mapsto n+9$ 运算的符号对象，给出其在这一个素数权列上的迹恒等式或可反驳的复杂度上界。首个解析验收值可取逐目标 $E_3=o(N/\log N)$，并须优于丢弃尾符号产生的 $5N/12$ 偏差。单列成功后才有理由处理一个随 $N$ 增长的 $q$ 族。这个小模型也说明「GRH 能算一个和」与「它给出所需主项和误差」之间有可量出的距离。[原列的定义及现有逐档精度](08-mixed-level.md) · [算术读出的证明和复核](../experiments/T8-definition/RESULTS.md)

**[猜想] 对缺失定义的表述。** 给整数的分解型加一个能区分尾余因子奇偶的符号，使它在改变截断时按第五节的乘法公式投影，并使加法反射在这族带符号对象间有可计算的对应。所需的新数学内容是该对应与素数权同用时能产生有独立来源、导子和总数可控的迹。函数域的判别式双覆盖是成功的实例。整数上的 $n'$、有限环长度、类群 2-秩都已经给出符号读出，现有局部 Frobenius 提升给出坐标变化。把两者接成符合 (A) 的整数族仍是开放问题。如果要求精确而自治，第三节说明只能压缩运算规则，不能合并整数状态。

**投入判断。** 主观估计，限一次后续研究周期（一个月），沿上述余因子构造得到一条新的、可审查的单模非平凡估计约 $5\%$，在同一周期达到 (8) 或证明大偶数 Goldbach 低于 $1\%$。这些是对这条路线和期限的判断，没有从实验 $p$ 值推导概率。若所有候选的反射都只能通过重新分解 $N-n$ 完成，先止于已证的奇偶读出、局部反例与受限联合分布。

[CR]: https://arxiv.org/pdf/1205.1599#page=2
[Carmon2]: https://arxiv.org/pdf/1409.3694#page=2
[BS]: https://arxiv.org/pdf/1206.3930#page=4
[BP]: https://arxiv.org/pdf/0912.1702#page=2
[Pollack]: https://doi.org/10.1112/plms/pdn013
[SS]: https://arxiv.org/pdf/1808.04001#page=2
[GWX]: https://arxiv.org/html/2611.18825v1#S1.SS3
[GWX7]: https://arxiv.org/html/2611.18825v1#S7
[GWXi]: https://arxiv.org/html/2611.18825v1#S1.SS2
[KMT]: https://arxiv.org/pdf/2009.13497#page=5
[Chatt]: https://arxiv.org/html/2610.06471v1#S1
[Burrin]: https://arxiv.org/abs/2101.08038
[PollExc]: https://www.pollack-math.net/gcremarks-ijnt.pdf#page=3
[genus]: https://www.numdam.org/item/10.5802/jtnb.1220.pdf#page=5
[HL]: https://arxiv.org/pdf/2005.03811#page=11
[CK]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusGoldbachComplement.lean#L17614-L17626
[UA]: https://cs.uwaterloo.ca/journals/JIS/VOL6/Ufnarovski/ufnarovski.pdf#page=4
[Green]: https://arxiv.org/abs/1103.4991
[KKV]: https://arxiv.org/html/2611.21201v1#S1.SS4
[Sarnak]: https://publications.ias.edu/sites/default/files/MobiusFunctionsLectures%282%29_0.pdf
[GT]: https://annals.math.princeton.edu/2012/175-2/p03
[Mullner]: https://arxiv.org/abs/1602.03042
[MR]: https://annals.math.princeton.edu/2016/183-3/p06
[Stick]: https://journals.msp.org/mscand/article/download/2950/2949/2981
[LSD]: https://arxiv.org/abs/1710.01389
[Granville]: https://dms.umontreal.ca/~andrew/MSI/AnatomyForTheBook.pdf
[BR]: https://arxiv.org/abs/2402.11884
[Tera]: https://arxiv.org/pdf/1710.01195#page=5
[JD]: https://raw.githubusercontent.com/openai/math/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/The-joint-Dickman-law-for-consecutive-integers-September-24-2026/paper.pdf#page=78
[JDLean]: https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/lean/OAI/NumberTheory/JointDickman/PaperMain.lean
[PP]: https://raw.githubusercontent.com/openai/math/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/paper.pdf#page=3
[Smooth]: https://hexagonmath.org/pdf/2611.00787v1#page=1
[Pouly]: https://hexagonmath.org/pdf/2611.01210v1#page=3
[Buium]: https://arxiv.org/abs/1308.5194
[Pasten]: https://arxiv.org/abs/2106.16165
[LM]: https://arxiv.org/abs/2610.26490
[Borger]: https://arxiv.org/abs/0906.3146
[BdS]: https://arxiv.org/abs/0801.2352
[CC]: https://arxiv.org/abs/1502.05580
[Den]: https://arxiv.org/abs/1807.06400
[KM]: https://arxiv.org/abs/1806.04653
